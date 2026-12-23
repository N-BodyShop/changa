/*
 * Routines to implement SPH.
 * Main author: James Wadsley, as first implemented in GASOLINE.
 * See Wadsley, J.~W., Stadel, J., Quinn, T.\ 2004.\ Gasoline: a flexible,
 * parallel implementation of TreeSPH.\ New Astronomy 9, 137-158.
 */

#include "ParallelGravity.h"
#include "DataManager.h"
#include "smooth.h"
#include "Sph.h"
#include "SphUtils.h"
#include "SlopeLimiter.h"
#include "MHDVariable.h"
#include "physconst.h"
#include "formatted_string.h"
#include "CkLoopAPI.h"
#include "Reductions.h"
#include <array>

#include <float.h>

#if defined(HYPCOND) && (defined(DIFFUSIONPRICE) || defined(NODIFFUSIONTHERMAL))
#error "HYPCOND conducts through the SUPERBUBBLE conductivity, which DIFFUSIONPRICE and NODIFFUSIONTHERMAL leave out"
#endif

//#define AREABLOBVEXACT
//#define AREABLOBPEXACT

// Prepare one immutable kernel selection for the distributed smoothing pass.
// nSmooth > 0 selects the kernel for that neighbour number (FDM: nSmoothFDM);
// 0 = param.nSmooth.
SmoothParams *Main::prepareSmoothParams(SmoothParams *params, int nSmooth)
{
    if(nSmooth <= 0)
        nSmooth = param.nSmooth;
    CkAssert(nSmooth > 0);
    params->kernel.setup(nSmooth);
    params->bShareWalk = param.bShareSmoothWalk;
    params->bPassRecords = param.bCompactSph;
    return params;
}

/// @brief Ball gather with at least param.nSmoothMin neighbours, as
/// gasoline's smSmoothBallParticle(): the particles whose ball holds fewer
/// are smoothed afterwards over their nSmoothMin nearest (a kNN pass), which
/// also sets their fBall to that distance.  Otherwise the drifted density
/// could shrink a ball to a neighbour or two.  Returns how many there were.
int Main::ballSmoothMin(SmoothParams *params, double dfBall2OverSoft2)
{
    params->nSmoothMinBall = param.nSmoothMin;
    CkReductionMsg *msg;
    treeProxy.startReSmooth(prepareSmoothParams(params),
                            CkCallbackResumeThread((void*&)msg));
    const int nShort = params->nSmoothMinBall > 0 ? *(int *)msg->getData() : 0;
    delete msg;
    params->nSmoothMinBall = 0;  // a later re-smooth of params flags nothing
    if(nShort == 0)
        return 0;
    ckout << " " << nShort << " with fewer than " << param.nSmoothMin
          << " neighbours ...";
    ShortNbrSmoothParams pShort(params);
    treeProxy.startSmooth(prepareSmoothParams(&pShort), 1, param.nSmoothMin,
                          dfBall2OverSoft2, CkCallbackResumeThread());
    return nShort;
}

/// @brief With few active gas particles (-bqmax), the ReSmooth pass params
/// gets the neighbours in other processes by ball queries
/// (TreePiece::ballQueryStart()), if it is one a piece can use them for.
/// CHANGA_BQCHECK in the environment of the first process: each query is
/// checked against the walk.  CHANGA_BQREPLY there: the most particles in
/// one reply, instead of 65536.
void Main::ballQueryGate(SmoothParams *params)
{
    static const int bCheck = getenv("CHANGA_BQCHECK") != NULL;
    static const int nReply = getenv("CHANGA_BQREPLY") != NULL
        ? atoi(getenv("CHANGA_BQREPLY")) : 65536;
    if (param.nBallQueryMax > 0 && nActiveSPH <= param.nBallQueryMax) {
        params->nBallQuery = param.nBallQueryMax;
        params->bBallQueryCheck = bCheck;
        params->nBallQueryReply = nReply;
        }
}

/// CHANGA_PREFORCE_TIME in the environment: doSph() also prints the time
/// of the pre-force pass alone.
static const bool bPreForceTime = getenv("CHANGA_PREFORCE_TIME") != NULL;

/// Generation of the gathered actives of markActivesLocal()
static int iMarkGen = 0;

/// Flag the gas with an active gas particle inside its ball (fBallMax) as
/// TYPE_NbrOfACTIVE, and with bGather also the gas inside an active's ball
/// (fBall).
void Main::markNeighbours(int activeRung, int bGather)
{
    if (nActiveSPH <= param.nMarkGatherMax) {
        // Every piece marks its own particles from the gathered active
        // positions, with no remote fetches.
        CkReductionMsg *msgAct;
        treeProxy.gatherMarkActives(activeRung, 0,
                                    CkCallbackResumeThread((void*&)msgAct));
        treeProxy.markActivesLocal(++iMarkGen, bGather,
                                   msgAct->getSize()/sizeof(double),
                                   (double *)msgAct->getData(),
                                   CkCallbackResumeThread());
        delete msgAct;
        }
    else {
        MarkSmoothParams pMark(TYPE_GAS, activeRung, bGather);
        treeProxy.startMarkSmooth(prepareSmoothParams(&pMark),
                                  CkCallbackResumeThread());
        }
}

#ifdef CORR_NO_DENSITY_PASS
/// After the pre-force pass pPreForce: the gas inside the actives' balls
/// that its nSmoothMin fallback grew, which the marking before it did not
/// reach, is marked now (as the density pass over the actives marked its
/// neighbours in the ball it ended with) and gets its pre-force gradients.
/// Few balls grow, so the actives are gathered whatever their number.
/// Returns how many were marked.
int Main::markGrownBalls(int activeRung, SmoothParams *pPreForce)
{
    CkReductionMsg *msgAct;
    treeProxy.gatherMarkActives(activeRung, param.nSmooth,
                                CkCallbackResumeThread((void*&)msgAct));
    int nNew = 0;
    if (msgAct->getSize() > 0) {
        CkReductionMsg *msgNew;
        treeProxy.markActivesLocal(++iMarkGen, 2,
                                   msgAct->getSize()/sizeof(double),
                                   (double *)msgAct->getData(),
                                   CkCallbackResumeThread((void*&)msgNew));
        nNew = *(int *)msgNew->getData();
        delete msgNew;
        }
    delete msgAct;
    if (nNew == 0)
        return 0;
    ckout << " " << nNew << " more neighbours ...";
    FlagSmoothParams pNew(pPreForce, TYPE_NEWNBR);
    ballSmoothMin(&pNew, 4.0*param.dhMinOverSoft*param.dhMinOverSoft);
    return nNew;
}
#endif

///
/// @brief initialize SPH quantities
///
/// Initial calculation of densities and internal energies, and cooling rates.
///
void
Main::initSph() 
{
    if(param.bDoGas) {
	ckout << "Calculating densities/divv ...";
	// The following smooths all GAS, and also marks neighbors of
	// actives, and those who have actives as neighbors
        // Starting is true
/*	DenDvDxSmoothParams pDen(TYPE_GAS, 0, param.csm, dTime, 0,
				 param.bConstantDiffusion, 1, bHaveAlpha,
                                 param.dConstAlphaMax,param.facQ);
	double startTime = CkWallTimer();
	double dfBall2OverSoft2 = 4.0*param.dhMinOverSoft*param.dhMinOverSoft;
	treeProxy.startSmooth(prepareSmoothParams(&pDen), 1, param.nSmooth, dfBall2OverSoft2,
			      CkCallbackResumeThread());
	ckout << " took " << (CkWallTimer() - startTime) << " seconds."
	      << endl;
*/

	DenDvDxSmoothParams pDen(TYPE_GAS, 0, param.csm, dTime, 0,
                                 param.bConstantDiffusion, 1, bHaveAlpha,
                                 param.dConstAlphaMax, 0.0, param.dFacQf, param.dFacQuplim, param.nSmoothMin);
        pDen.bKernelDensity = 1;
        double startTime = CkWallTimer();
        double dfBall2OverSoft2 = 4.0*param.dhMinOverSoft*param.dhMinOverSoft;
        treeProxy.startSmooth(prepareSmoothParams(&pDen), 1,param.nSmooth, dfBall2OverSoft2,
                              CkCallbackResumeThread());
        ckout << " took " << (CkWallTimer() - startTime) << " seconds."
              << endl;
#ifdef CORRPARTITION
	DenDvDxSmoothParams pDen2(TYPE_GAS, 0, param.csm, dTime, 0,
                                 param.bConstantDiffusion, 1, bHaveAlpha,
                                 param.dConstAlphaMax, param.facQ, param.dFacQf, param.dFacQuplim, param.nSmoothMin);
	pDen2.nSmoothMax = param.nSmoothMax;
	for (int i=0;i<param.nInitCorrIter;i++) {
	    treeProxy.updatefDensityQ(CkCallbackResumeThread());
            ballSmoothMin(&pDen2, dfBall2OverSoft2);
	    treeProxy.updatefBall(param.nSmooth, param.dConstGamma, 1, 0, CkCallbackResumeThread());
#ifdef CORRPARTITION_ENTROPY_CLEANING
	    {
                CkReductionMsg *msg;
                treeProxy.entropyMeanContrib(CkCallbackResumeThread((void*&)msg));
                double *data = (double*)msg->getData();
                double mean = (data[1] > 0.0) ? data[0]/data[1] : 0.0;
                CkFreeMsg(msg);
                treeProxy.applyEntropyMean(mean, CkCallbackResumeThread());
	    }
#endif
            ckout << " CORRPARTITION iter " << i << " took "
                  << (CkWallTimer() - startTime) << " seconds." << endl;
	}
#endif
	if(verbosity > 1 && !param.bConcurrentSph)
            memoryStatsCache();
	double dTuFac = param.dGasConst/(param.dConstGamma-1)
	    /param.dMeanMolWeight;
	double z = 1.0/csmTime2Exp(param.csm, dTime) - 1.0;
	double a = csmTime2Exp(param.csm, dTime);
	if(param.bGasCooling) {
	    // Update cooling on the datamanager
	    coolingSetTime(z, dTime);
	    if(!bIsRestarting)  // Energy is already OK from checkpoint.
		treeProxy.InitEnergy(dTuFac, z, dTime, (param.dConstGamma-1), CkCallbackResumeThread());
	    }
	if(verbosity) CkPrintf("Initializing SPH forces\n");
#if defined(MHD) && (MHD_B_VAR != MHD_B_VAR_B)
	// Files always hold the physical B; convert to the evolved variable now
	// that densities exist.  A checkpoint restart has it already converted.
	if(bBFieldFromFile){
               treeProxy.InitBFieldOverRho(CkCallbackResumeThread());
               bBFieldFromFile = 0;
            }
#endif
	nActiveSPH = nTotalSPH;
	bSphStepZero = 1;
	doSph(0, 0);
	bSphStepZero = 0;
	double duDelta[MAXRUNG+1];
	double dStartTime[MAXRUNG+1];
	for(int iRung = 0; iRung <= MAXRUNG; iRung++) {
	    duDelta[iRung] = 0.5e-7*param.dDelta;
	    dStartTime[iRung] = dTime;
	    }
	// The cooling time is set above
	treeProxy.updateuDot(0, duDelta, dStartTime, 0, z, dTime, param.bGasCooling, 0, 1,
            (param.dConstGamma-1), param.dResolveJeans/a, 0, -1, 0.0,
            CkCallbackResumeThread());
	}
    }

// see below for definition.
bool arrayFileExists(const std::string filename, const int64_t count) ;

#include <sys/stat.h>

///
/// @brief Initialize cooling constants and integration data structures.
///
void Main::initCooling()
{
#ifndef COOLING_NONE
    dMProxy.initCooling(param.dGmPerCcUnit, param.dComovingGmPerCcUnit,
		    param.dErgPerGmUnit, param.dSecUnit, param.dKpcUnit,
		    param.CoolParam, CkCallbackResumeThread());
    
    /* Read in tables from files as necessary */
    int cntTable = 0;
    int nTableRows;
    int nTableColumns;
    char TableFileSuffix[20];
    
    for (;;) {
	CoolTableReadInfo(&param.CoolParam, cntTable, &nTableColumns,
			  TableFileSuffix);
	if (!nTableColumns) break;
    
	cntTable++;
	nTableRows = ReadASCII(TableFileSuffix, nTableColumns, NULL);
	if (nTableRows) {
	    CkAssert(sizeof(double)*nTableRows*nTableColumns <= CL_NMAXBYTETABLE );
	    double *dTableData = (double *)malloc(sizeof(double)*nTableRows*nTableColumns);
	    CkAssert( dTableData != NULL );
	    nTableRows = ReadASCII(TableFileSuffix, nTableColumns, dTableData);
      
	    dMProxy.dmCoolTableRead(dTableData,nTableRows*nTableColumns,
				  CkCallbackResumeThread());
	    free(dTableData);
	    }
	}
    treeProxy.initCoolingData(CkCallbackResumeThread());
    if(!bIsRestarting) {  // meaning not restarting from a checkpoint.
        struct stat s;
        int err = stat(basefilename.c_str(), &s);
        if(err != -1 && S_ISDIR(s.st_mode)) {
            // The file is a directory; assume NChilada
            int64_t nGas = 0;
            nGas = ncGetCount(basefilename + "/gas/coolontime");
            if(nGas == nTotalSPH) {
                CkPrintf("Reading coolontime\n");
                coolontimeOutputParams pCoolOnOut(basefilename, 6, 0.0);
                treeProxy.readFloatBinary(pCoolOnOut, param.bParaRead,
                                          CkCallbackResumeThread());
                }
            }
        else {
            if(arrayFileExists(basefilename + ".coolontime", nTotalParticles)) {
                CkPrintf("Reading coolontime\n");
                coolontimeOutputParams pCoolOnOut(basefilename, 0, 0.0);
                treeProxy.readTipsyArray(pCoolOnOut, CkCallbackResumeThread());
                }
            }
        }
#endif
    }

// read in magnetic field from the beginning of run
void Main::initBField()
{
#ifdef MHD
  //if(verbosity)
  CkPrintf("Loading magnetic field initial conditions with Tipsy array files.\n");
  struct stat s;
  int err = stat(basefilename.c_str(), &s);
  if(arrayFileExists(basefilename + ".BField", nTotalParticles)) {
    BFieldOutputParams pBFieldOut(basefilename, 0, 0.0);
    treeProxy.readTipsyArray(pBFieldOut, CkCallbackResumeThread());
  }
  else
    CkError("WARNING: no magnetic field file, or wrong format to initialize\n");
#endif
}



/**
 * Initialized Cooling Read-only data on the DataManager, which
 * doesn't migrate.
 */
void
DataManager::initCooling(double dGmPerCcUnit, double dComovingGmPerCcUnit,
		       double dErgPerGmUnit, double dSecUnit, double dKpcUnit,
		       COOLPARAM inParam, const CkCallback& cb)
{
#ifndef COOLING_NONE
    clInitConstants(Cool, dGmPerCcUnit, dComovingGmPerCcUnit, dErgPerGmUnit,
		    dSecUnit, dKpcUnit, inParam);
    
    CoolInitRatesTable(Cool,inParam);
#endif
    contribute(cb);
    }

/**
 * Per thread initialization
 */
void
TreePiece::initCoolingData(const CkCallback& cb)
{
#ifndef COOLING_NONE
    bGasCooling = 1;
    dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
    CoolData = CoolDerivsInit(dm->Cool);
#endif
    contribute(cb);
    }

void
DataManager::dmCoolTableRead(double *dTableData, int nData, const CkCallback& cb)
{
#ifndef COOLING_NONE
    CoolTableRead(Cool, nData*sizeof(double), (void *) dTableData);
#endif
    contribute(cb);
    }

///
/// @brief function from PKDGRAV to read an ASCII table
///
/// @param extension Appended to outName to determine file name to
/// read.
/// @param nDataPerLine Number of columns in the table.
/// @param dDataOut pointer to array in which to store the table.
/// Note if dDataOut is NULL it just counts the number of valid input
/// lines.
///
int Main::ReadASCII(char *extension, int nDataPerLine, double *dDataOut)
{
	FILE *fp;
	int i,ret;
	char achIn[160];
	double *dData;

	if (dDataOut == NULL) 
	    dData = (double *)malloc(sizeof(double)*nDataPerLine);
	else
	    dData = dDataOut;
	
	CkAssert(nDataPerLine > 0 && nDataPerLine <= 10);
	auto file_name = make_formatted_string("%s.%s", param.achOutName, extension);
	char const* achFile = file_name.c_str();
	fp = fopen(achFile,"r");
	if (!fp) {
            CkPrintf("WARNING: Could not open .%s input file:%s\n",
                      extension,achFile);
	    return 0;
	    }

	i = 0;
	while (1) {
	    if (!fgets(achIn,160,fp)) goto Done;
	    switch (nDataPerLine) {
	    case 1:
		ret = sscanf(achIn,"%lf",dData); 
		break;
	    case 2:
		ret = sscanf(achIn,"%lf %lf",dData,dData+1); 
		break;
	    case 3:
		ret = sscanf(achIn,"%lf %lf %lf",dData,dData+1,dData+2); 
		break;
	    case 4:
		ret = sscanf(achIn,"%lf %lf %lf %lf",dData,dData+1,dData+2,dData+3); 
		break;
	    case 5:
		ret = sscanf(achIn,"%lf %lf %lf %lf %lf",dData,dData+1,dData+2,dData+3,dData+4); 
		break;
	    case 6:
		ret = sscanf(achIn,"%lf %lf %lf %lf %lf %lf",dData,dData+1,dData+2,dData+3,dData+4,dData+5); 
		break;
	    case 7:
		ret = sscanf(achIn,"%lf %lf %lf %lf %lf %lf %lf",
			     dData,dData+1,dData+2,dData+3,dData+4,dData+5,dData+6); 
		break;
	    case 8:
		ret = sscanf(achIn,"%lf %lf %lf %lf %lf %lf %lf %lf",
			     dData,dData+1,dData+2,dData+3,dData+4,dData+5,dData+6,dData+7); 
		break;
	    case 9:
		ret = sscanf(achIn,"%lf %lf %lf %lf %lf %lf %lf %lf %lf",
			     dData,dData+1,dData+2,dData+3,dData+4,dData+5,dData+6,dData+7,dData+8); 
		break;
	    case 10:
		ret = sscanf(achIn,"%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",
			     dData,dData+1,dData+2,dData+3,dData+4,dData+5,dData+6,dData+7,dData+8,dData+9); 
		break;
	    default:
		ret = EOF;
		CkAssert(0);
		}
	    if (ret != nDataPerLine) goto Done;
	    ++i;
	    if (dDataOut != NULL) dData += nDataPerLine;
	    }
 Done:
	fclose(fp);
	if (dDataOut != NULL && verbosity)
	    printf("Read %i lines from %s\n",i,achFile);
	if (dDataOut == NULL) free(dData);
	return i;
	}

/*
 * Update the cooling functions to the current time.
 * This is on the DataManager to avoid duplication of effort.
 */
void
DataManager::CoolingSetTime(int gen, // generation of this time
			    double z, // redshift
			    double dTime, // Time
			    const CkCallback& cb)
{
    coolingSetTimeGen(gen, z, dTime);
    contribute(cb);
    }

/// @brief Set the time of the cooling tables of this process, once per
/// generation.  Main numbers each new cooling time (Main::coolingTimeGen)
/// and sends it with the entry that cools; the first piece of a process
/// that runs the entry sets it, the others find it set.  A set time is
/// never changed while an entry that reads it runs, since Main sends the
/// next time only after that entry has finished everywhere.  gen 0 leaves
/// the time as it is.
void DataManager::coolingSetTimeGen(int gen, double z, double dTime)
{
#ifndef COOLING_NONE
    if(gen == 0 || iCoolTimeGen.load(std::memory_order_acquire) == gen)
        return;
    CmiLock(lockCoolTime);
    if(iCoolTimeGen.load(std::memory_order_relaxed) != gen) {
        CoolSetTime( Cool, dTime, z  );
        iCoolTimeGen.store(gen, std::memory_order_release);
        }
    CmiUnlock(lockCoolTime);
#endif
    }

/**
 * @brief DataManager::SetStarCM saves the total mass and center of mass of the
 * star(s) to the COOL struct Cool, making them available to the cool particles
 * @param dCenterOfMass Array(length 4) which contains the star(s) center of
 * mass as the first 3 entries and the total star mass as the final entry
 * @param cb    Callback
 */
void DataManager::SetStarCM(double dCenterOfMass[4], const CkCallback& cb) {
#ifndef COOLING_NONE
#ifdef COOLING_PLANET
    CoolSetStarCM(Cool, dCenterOfMass);
#endif
#endif
    contribute(cb);
}

/**
 *  @brief utility for checking array files
 */
bool
arrayFileExists(const std::string filename, const int64_t count) 
{
    FILE *fp = CmiFopen(filename.c_str(), "r");
    if(fp != NULL) {
        // Check if its a binary file
        unsigned int iDum;
        XDR xdrs;
        xdrstdio_create(&xdrs, fp, XDR_DECODE);
        xdr_u_int(&xdrs,&iDum);
        xdr_destroy(&xdrs);
        if(iDum == count) { // Assume a valid binary array file
            fclose(fp);
            return true;
            }
        fseek(fp, 0, SEEK_SET);
        int nread;
        int64_t nIOrd;
        nread = fscanf(fp, "%ld", &nIOrd);
        CkAssert(nread == 1);
        CkAssert(nIOrd == count); // Valid ASCII file.
        fclose(fp);
        return true;
    }
    return false;
}

/// @brief Set total metals based on Ox and Fe mass fractions
void
TreePiece::resetMetals(const CkCallback& cb)
{
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
	GravityParticle *p = &myParticles[i];
        // Use total metals to Fe and O based on Asplund et al 2009
	if (p->isGas())
            p->fMetals() = 1.06*p->fMFracIron() + 2.09*p->fMFracOxygen();
	if (p->isStar())
            p->fStarMetals() = 1.06*p->fStarMFracIron()
                + 2.09*p->fStarMFracOxygen();
        }

    contribute(cb);
}

#include <sys/stat.h>
/**
 *  @brief Read in array files for complete gas information.
 */
void
Main::restartGas() 
{
    if(verbosity)
        CkPrintf("Restarting Gas Simulation with array files.\n");
    
  struct stat s;
  int err = stat(basefilename.c_str(), &s);
  if(err != -1 && S_ISDIR(s.st_mode)) {
      // The file is a directory; assume NChilada
      int64_t nGas = 0;
      int64_t nDark = 0;
      int64_t nStar = 0;
      if(nTotalSPH > 0)
          nGas = ncGetCount(basefilename + "/gas/iord");
      if(nTotalDark > 0)
          nDark = ncGetCount(basefilename + "/dark/iord");
      if(nTotalStar > 0)
          nStar = ncGetCount(basefilename + "/star/iord");
      if(nGas + nDark + nStar == nTotalParticles) {
          IOrderOutputParams pIOrdOut(basefilename, 6, 0.0);
          treeProxy.readFloatBinary(pIOrdOut, param.bParaRead,
                                      CkCallbackResumeThread());
          CkReductionMsg *msg;
          treeProxy.getMaxIOrds(CkCallbackResumeThread((void*&)msg));
          CmiInt8 *maxIOrds = (CmiInt8 *)msg->getData();
          nMaxOrderGas = maxIOrds[0];
          nMaxOrderDark = maxIOrds[1];
          nMaxOrder = maxIOrds[2];
          delete msg;
          }
      else
          CkError("WARNING: no iorder file, or wrong format for restart\n");
      if(nTotalStar > 0)
          nStar = ncGetCount(basefilename + "/star/igasorder");
      if(nStar == nTotalStar) {
          IGasOrderOutputParams pIOrdOut(basefilename, 6, 0.0);
          treeProxy.readFloatBinary(pIOrdOut, param.bParaRead,
                                      CkCallbackResumeThread());
          }
      else
          CkError("WARNING: no igasorder file, or wrong format for restart\n");
      if(param.bFeedback) {
          if(nTotalSPH > 0)
              nGas = ncGetCount(basefilename + "/gas/ESNRate");
          if(nTotalStar > 0)
              nStar = ncGetCount(basefilename + "/star/ESNRate");
          if(nGas + nStar == nTotalSPH + nTotalStar) {
              ESNRateOutputParams pESNROut(basefilename, 6, 0.0);
              treeProxy.readFloatBinary(pESNROut, param.bParaRead,
                                   CkCallbackResumeThread());
              }
          else
              CkError("WARNING: no ESNRate file, or wrong format for restart\n");
          if(nTotalSPH > 0)
              nGas = ncGetCount(basefilename + "/gas/OxMassFrac");
          if(nTotalStar > 0)
              nStar = ncGetCount(basefilename + "/star/OxMassFrac");
          if(nGas + nStar == nTotalSPH + nTotalStar) {
              OxOutputParams pOxOut(basefilename, 6, 0.0);
              treeProxy.readFloatBinary(pOxOut, param.bParaRead,
                                   CkCallbackResumeThread());
              }
          else
              CkError("WARNING: no OxMassFrac file, or wrong format for restart\n");
          if(nTotalSPH > 0)
              nGas = ncGetCount(basefilename + "/gas/FeMassFrac");
          if(nTotalStar > 0)
              nStar = ncGetCount(basefilename + "/star/FeMassFrac");
          if(nGas + nStar == nTotalSPH + nTotalStar) {
              FeOutputParams pFeOut(basefilename, 6, 0.0);
              treeProxy.readFloatBinary(pFeOut, param.bParaRead,
                                   CkCallbackResumeThread());
              }
          else
              CkError("WARNING: no FeMassFrac file, or wrong format for restart\n");
          treeProxy.resetMetals(CkCallbackResumeThread());

          if(nTotalStar > 0)
              nStar = ncGetCount(basefilename + "/star/massform");
          if(nStar == nTotalStar) {
              MFormOutputParams pMFOut(basefilename, 6, 0.0);
              treeProxy.readFloatBinary(pMFOut, param.bParaRead,
                                   CkCallbackResumeThread());
              }
          else
              CkError("WARNING: no massform file, or wrong format for restart\n");
#ifdef SUPERBUBBLE
      // read hot mass
      if(nTotalSPH > 0)
          nGas = ncGetCount(basefilename + "/gas/massHot");
      if(nGas == nTotalSPH) {
          MassHotOutputParams mHOut(basefilename, 6, 0.0);
          treeProxy.readFloatBinary(mHOut, param.bParaRead,
                               CkCallbackResumeThread());
      }
      else
          CkError("WARNING: no masshot file, or wrong format for restart\n");
      // read hot energy
      if(nTotalSPH > 0)
          nGas = ncGetCount(basefilename + "/gas/uHot");
      if(nGas == nTotalSPH) {
          uHotOutputParams uHOut(basefilename, 6, 0.0);
          treeProxy.readFloatBinary(uHOut, param.bParaRead,
                               CkCallbackResumeThread());
      }
      else
          CkError("WARNING: no uHot file, or wrong format for restart\n");
#endif 
      }
#if defined(CULLENALPHA)
      if(nTotalSPH > 0) {
          nGas = ncGetCount(basefilename + "/gas/alpha");
          if(nGas == nTotalSPH) {
              AlphaOutputParams pAlphaOut(basefilename, 6, 0.0);
              treeProxy.readFloatBinary(pAlphaOut, param.bParaRead,
                                        CkCallbackResumeThread());
              bHaveAlpha = 1;
              }
          else
              CkError("WARNING: no alpha file, or wrong format for restart\n");
          }
#endif
#ifdef MHD
      if(nTotalSPH > 0) {
  nGas = ncGetCount(basefilename + "/gas/BField");
  if(nGas == nTotalSPH) {
    BFieldOutputParams pBFieldOut(basefilename, 6, 0.0);
    treeProxy.readFloatBinary(pBFieldOut, param.bParaRead,
            CkCallbackResumeThread());
  }
  else
    CkError("WARNING: no BField file, or wrong format for restart\n");
      }
      if(nTotalSPH > 0) {
    nGas = ncGetCount(basefilename + "/gas/BCleanField");
    if(nGas == nTotalSPH) {
      BCleanFieldOutputParams pBCleanFieldOut(basefilename, 6, 0.0);
      treeProxy.readFloatBinary(pBCleanFieldOut, param.bParaRead,
            CkCallbackResumeThread());
        }
    else
      CkError("WARNING: no BCleanField file, or wrong format for restart\n");
      }
#endif
#ifdef HYPCOND
      if(nTotalSPH > 0) {
          nGas = ncGetCount(basefilename + "/gas/QCond");
          if(nGas == nTotalSPH) {
              QCondOutputParams pQCondOut(basefilename, 6, 0.0);
              treeProxy.readFloatBinary(pQCondOut, param.bParaRead,
                                        CkCallbackResumeThread());
              }
          else
              CkError("WARNING: no QCond file, or wrong format for restart\n");
          }
#endif
#ifndef COOLING_NONE
      if(param.bGasCooling && nTotalSPH > 0) {
          bool bFoundCoolArray = false;
          // read ionization fractions
          nGas = ncGetCount(basefilename + "/gas/" + COOL_ARRAY0_EXT);
          if(nGas == nTotalSPH) {
              Cool0OutputParams pCool0Out(basefilename, 6, 0.0);
              treeProxy.readFloatBinary(pCool0Out, param.bParaRead,
                                   CkCallbackResumeThread());
              bFoundCoolArray = true;
              }
          else
              CkError("WARNING: no CoolArray0 file, or wrong format for restart\n");
          nGas = ncGetCount(basefilename + "/gas/" + COOL_ARRAY1_EXT);
          if(nGas == nTotalSPH) {
              Cool1OutputParams pCool1Out(basefilename, 6, 0.0);
              treeProxy.readFloatBinary(pCool1Out, param.bParaRead,
                                   CkCallbackResumeThread());
              bFoundCoolArray = true;
              }
          else
              CkError("WARNING: no CoolArray1 file, or wrong format for restart\n");
          nGas = ncGetCount(basefilename + "/gas/" + COOL_ARRAY2_EXT);
          if(nGas == nTotalSPH) {
              Cool2OutputParams pCool2Out(basefilename, 6, 0.0);
              treeProxy.readFloatBinary(pCool2Out, param.bParaRead,
                                   CkCallbackResumeThread());
              bFoundCoolArray = true;
              }
          else
              CkError("WARNING: no CoolArray2 file, or wrong format for restart\n");
          nGas = ncGetCount(basefilename + "/gas/" + COOL_ARRAY3_EXT);
          if(nGas == nTotalSPH) {
              Cool3OutputParams pCool3Out(basefilename, 6, 0.0);
              treeProxy.readFloatBinary(pCool3Out, param.bParaRead,
                                   CkCallbackResumeThread());
              bFoundCoolArray = true;
              }
          else
              CkError("WARNING: no CoolArray3 file, or wrong format for restart\n");
#ifdef COOLING_MOLECULARH
          nGas = ncGetCount(basefilename + "/gas/lw");
          if(nGas == nTotalSPH) {
              LWOutputParams pLWOut(basefilename, 6, 0.0);
              treeProxy.readFloatBinary(pLWOut, param.bParaRead,
                                        CkCallbackResumeThread());
              bFoundCoolArray = true;
          }
          else {
            CkError("WARNING: no Lyman Werner file for restart\n");
          }
#endif
        double dTuFac = param.dGasConst/(param.dConstGamma-1)
                /param.dMeanMolWeight;
        if(bFoundCoolArray) {
            // reset thermal energy with ionization fractions
            treeProxy.RestartEnergy(dTuFac, CkCallbackResumeThread());
        }
        else {
            double z = 1.0/csmTime2Exp(param.csm, dTime) - 1.0;
            coolingSetTime(z, dTime);
            treeProxy.InitEnergy(dTuFac, z, dTime, (param.dConstGamma-1), CkCallbackResumeThread());
            }
      }
#endif
  } else {                      
    // Assume TIPSY arrays
    // read iOrder
    if(arrayFileExists(basefilename + ".iord", nTotalParticles)) {
        CkReductionMsg *msg;
        IOrderOutputParams pIOrdOut(basefilename, 0, 0.0);
        treeProxy.readTipsyArray(pIOrdOut, CkCallbackResumeThread());

        treeProxy.getMaxIOrds(CkCallbackResumeThread((void*&)msg));
        CmiInt8 *maxIOrds = (CmiInt8 *)msg->getData();
        nMaxOrderGas = maxIOrds[0];
        nMaxOrderDark = maxIOrds[1];
        nMaxOrder = maxIOrds[2];
        delete msg;
        }
    else
        CkError("WARNING: no iOrder file for restart\n");
    // read iGasOrder
    if(arrayFileExists(basefilename + ".igasorder", nTotalParticles)) {
        IGasOrderOutputParams pIOrdOut(basefilename, 0, 0.0);
        treeProxy.readTipsyArray(pIOrdOut, CkCallbackResumeThread());
        }
    else {
        CkError("WARNING: no igasorder file for restart\n");
        }
    if(param.bFeedback) {
        if(arrayFileExists(basefilename + ".ESNRate", nTotalParticles)) {
            ESNRateOutputParams pESNROut(basefilename, 0, 0.0);
            treeProxy.readTipsyArray(pESNROut, CkCallbackResumeThread());
            }
        if(arrayFileExists(basefilename + ".OxMassFrac", nTotalParticles)) {
            OxOutputParams pOxOut(basefilename, 0, 0.0);
            treeProxy.readTipsyArray(pOxOut, CkCallbackResumeThread());
            }
        if(arrayFileExists(basefilename + ".FeMassFrac", nTotalParticles)) {
            FeOutputParams pFeOut(basefilename, 0, 0.0);
            treeProxy.readTipsyArray(pFeOut, CkCallbackResumeThread());
            }
        treeProxy.resetMetals(CkCallbackResumeThread());
        if(arrayFileExists(basefilename + ".massform", nTotalParticles)) {
            MFormOutputParams pMFOut(basefilename, 0, 0.0);
            treeProxy.readTipsyArray(pMFOut, CkCallbackResumeThread());
            }
#ifdef SUPERBUBBLE
      // read hot mass
      if(arrayFileExists(basefilename + ".massHot", nTotalParticles)) {
          MassHotOutputParams mHOut(basefilename, 6, 0.0);
          treeProxy.readTipsyArray(mHOut, CkCallbackResumeThread());
      }
      else
          CkError("WARNING: no masshot file, or wrong format for restart\n");
      // read hot energy
      if(arrayFileExists(basefilename + ".uHot", nTotalParticles)) {
          uHotOutputParams uHOut(basefilename, 6, 0.0);
          treeProxy.readTipsyArray(uHOut, CkCallbackResumeThread());
      }
      else
          CkError("WARNING: no uHot file, or wrong format for restart\n");
#endif 
        }
#if defined(CULLENALPHA)
        if(arrayFileExists(basefilename + ".alpha", nTotalParticles)) {
            AlphaOutputParams pAlphaOut(basefilename, 0, 0.0);
            treeProxy.readTipsyArray(pAlphaOut, CkCallbackResumeThread());
            bHaveAlpha = 1;
            }
        else
            CkError("WARNING: no alpha file, or wrong format for restart\n");
#endif
#ifdef MHD
        if(arrayFileExists(basefilename + ".BField", nTotalParticles)) {
    BFieldOutputParams pBFieldOut(basefilename, 0, 0.0);
    treeProxy.readTipsyArray(pBFieldOut, CkCallbackResumeThread());
  }
        else
    CkError("WARNING: no BField file, or wrong format for restart\n");

        if(arrayFileExists(basefilename + ".BClean", nTotalParticles)) {
    BCleanFieldOutputParams pBCleanFieldOut(basefilename, 0, 0.0);
    treeProxy.readTipsyArray(pBCleanFieldOut, CkCallbackResumeThread());
  }
        else
     CkError("WARNING: no BClean file, or wrong format for restart\n");
#endif
#ifdef HYPCOND
        if(arrayFileExists(basefilename + ".QCond", nTotalParticles)) {
            QCondOutputParams pQCondOut(basefilename, 0, 0.0);
            treeProxy.readTipsyArray(pQCondOut, CkCallbackResumeThread());
            }
        else
            CkError("WARNING: no QCond file, or wrong format for restart\n");
#endif
#ifndef COOLING_NONE
    if(param.bGasCooling) {
        bool bFoundCoolArray = false;
        // read ionization fractions
        if(arrayFileExists(basefilename + "." + COOL_ARRAY0_EXT, nTotalParticles)) {
            Cool0OutputParams pCool0Out(basefilename, 0, 0.0);
            treeProxy.readTipsyArray(pCool0Out, CkCallbackResumeThread());
            bFoundCoolArray = true;
            }
        else {
            CkError("WARNING: no CoolArray0 file for restart\n");
            }
        if(arrayFileExists(basefilename + "." + COOL_ARRAY1_EXT, nTotalParticles)) {
                
            Cool1OutputParams pCool1Out(basefilename, 0, 0.0);
            treeProxy.readTipsyArray(pCool1Out, CkCallbackResumeThread());
            bFoundCoolArray = true;
            }
        else {
            CkError("WARNING: no CoolArray1 file for restart\n");
            }
        if(arrayFileExists(basefilename + "." + COOL_ARRAY2_EXT, nTotalParticles)) {
            Cool2OutputParams pCool2Out(basefilename, 0, 0.0);
            treeProxy.readTipsyArray(pCool2Out, CkCallbackResumeThread());
            bFoundCoolArray = true;
            }
        else {
            CkError("WARNING: no CoolArray2 file for restart\n");
            }
        if(arrayFileExists(basefilename + "." + COOL_ARRAY3_EXT, nTotalParticles)) {
            Cool3OutputParams pCool3Out(basefilename, 0, 0.0);
            treeProxy.readTipsyArray(pCool3Out, CkCallbackResumeThread());
            bFoundCoolArray = true;
            }
        else {
            CkError("WARNING: no CoolArray3 file for restart\n");
            }
#ifdef COOLING_MOLECULARH
        if(arrayFileExists(basefilename + ".lw", nTotalParticles)) {
            LWOutputParams pLWOut(basefilename, 0, 0.0);
            treeProxy.readTipsyArray(pLWOut, CkCallbackResumeThread());
            bFoundCoolArray = true;
        }
        else {
            CkError("WARNING: no Lyman Werner file for restart\n");
        }
#endif
        double dTuFac = param.dGasConst/(param.dConstGamma-1)
                /param.dMeanMolWeight;
        if(bFoundCoolArray) {
            // reset thermal energy with ionization fractions
            treeProxy.RestartEnergy(dTuFac, CkCallbackResumeThread());
        }
        else {
            double z = 1.0/csmTime2Exp(param.csm, dTime) - 1.0;
            coolingSetTime(z, dTime);
            treeProxy.InitEnergy(dTuFac, z, dTime, (param.dConstGamma-1), CkCallbackResumeThread());
            }
        }
#endif
  }
}

/*
 * Initialize energy on restart
 */
void TreePiece::RestartEnergy(double dTuFac, // T to internal energy
                              const CkCallback& cb)
{
#ifndef COOLING_NONE
    COOL *cl;

    dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
    cl = dm->Cool;
#endif

    for(unsigned int i = 1; i <= myNumParticles; ++i) {
	GravityParticle *p = &myParticles[i];
	if (p->isGas()) {
#ifndef COOLING_NONE
#ifndef COOLING_GRACKLE
	    double T;
	    T = p->u() / dTuFac;
            PERBARYON Y;
#ifdef COOLING_METAL
            CoolPARTICLEtoPERBARYON(cl, &Y, &p->CoolParticle(), p->fMetals());
#elif COOLING_MOLECULARH
            CoolPARTICLEtoPERBARYON(cl, &Y, &p->CoolParticle(), p->fMetals());
#else
            CoolPARTICLEtoPERBARYON(cl, &Y, &p->CoolParticle());
#endif
            
	    p->u() = clThermalEnergy(Y.Total,T)*cl->diErgPerGmUnit;
#endif
#endif
	    p->uPred() = p->u();
#ifdef SUPERBUBBLE
            if(p->uHot() > 0) {
                p->uHotPred() = p->uHot();
            }
#endif
        }
    }
    contribute(cb);
    }

/// fBallMax of all gas has been set by ballMax() (it is FLT_MAX at a start),
/// so the nodes' bndBoxBall bound the smoothing balls.
static bool bBallMaxSet = false;

/**
 *  @brief Perform the SPH force calculation.
 *  @param activeRung Timestep rung (and above) on which to perform
 *  SPH
 *  @param bNeedDensity Does the density calculation need to be done?
 *  Defaults to 1
 *  @param bBallMax Set fBallMax at the end (else the closing uDot does)
 */
void
Main::doSph(int activeRung, int bNeedDensity, int bBallMax) 
{
#ifdef CORR_NO_DENSITY_PASS
  int bPreForceAllGas = 0;
  int bFrozenHalo = 0;
  int bCorrLists = 0;
#endif
  // Gather-only pressure pass when few gas particles are active (with all
  // active it computes each face twice), and only once ballMax() has
  // bounded the balls for the symmetric walk.  When the gather is shared,
  // so is the fcnSmooth of the pre-force gradients.
  int iGather = PRESSURE_SCATTER;
  if (param.iPressureGather != PRESSURE_SCATTER && bBallMaxSet
      && nActiveSPH < param.dFracPressureGather*nTotalSPH)
      iGather = param.iPressureGather;
  if(bNeedDensity) {
    double dfBall2OverSoft2 = 4.0*param.dhMinOverSoft*param.dhMinOverSoft;
    // Only the KNN passes on the actives and their flagged neighbours set
    // fBall (CORRPARTITION's updatefBall() sets it for all gas)
#ifdef CORRPARTITION
    bDensityActivesOnly = false;
#else
    bDensityActivesOnly = param.bFastGas
        && nActiveSPH < nTotalSPH*param.dFracFastGas;
#endif
#ifdef CORR_NO_DENSITY_PASS
    // The density comes from continuity, the partition iterations and
    // div v from the pre-force pass: only the actives' neighbours (gas
    // inside an active's ball, or with an active inside its own) need
    // their flags.
    // With many actives (where the fast-gas switch runs the density pass
    // on all gas) there is no marking walk: the pre-force pass runs on all
    // gas, which then all gets a partition iteration, and flags the gas
    // with an active in its ball.
    (void)dfBall2OverSoft2;
    bPreForceAllGas = nActiveSPH < nTotalSPH
        && !(param.bFastGas && nActiveSPH < nTotalSPH*param.dFracFastGas);
    // With the gather pressure pass (fewer actives than dFracPressureGather)
    // the neighbours stay as they are: no marking, the pre-force (partition
    // iteration, gradients, ISPH matrix, diff) on the actives only, and the
    // faces of a neighbour with an active from its values of the last pass
    // that had it as a centre.
    bFrozenHalo = !bPreForceAllGas && iGather != PRESSURE_SCATTER;
    // Then the actives are the only centres of the passes below, and the
    // per-particle work around them (their set-up, postTreeParticle(),
    // updatefBall(), the closing ballMax) is for the actives' buckets only.
    bCorrLists = bFrozenHalo;
#ifdef SUPERBUBBLE
    // The promotion passes below set fBall of other gas
    if (bPromotePending)
        bCorrLists = 0;
#endif
    bDensityActivesOnly = bCorrLists;
    // The drift of this substep has set fDensityQ and fBall of all gas and
    // cleared the flags.  When a fused close follows (no ballMax() here),
    // the next drift is such a sweep as well and gives the gas outside
    // the actives its fBallMax: then only the actives are left to flag.
    CkMustAssert(!bCorrBallMaxPending,
                 "doSph: no drift set fBallMax after the last SPH step");
    const int bCorrDrifted = bCorrLists && bCorrStartDrifted && !bBallMax;
    bCorrStartDrifted = false;
    bCorrBallMaxPending = bCorrDrifted;
    ckout << "Marking neighbours of actives ...";
    double startTime = CkWallTimer();
    // (bit 1: the drift also set the gas pressure, for the check build)
    int bPressureDrifted = bGasPressureDrifted;
#ifdef SUPERBUBBLE
    if (bPromotePending)
        bPressureDrifted = 0;
#endif
    treeProxy.corrStartSph(param.nSmooth, activeRung, bCorrLists,
                           bCorrLists ? 1.0+param.ddHonHLimit : 0.0,
                           bCorrDrifted | (bPressureDrifted ? 2 : 0),
                           CkCallbackResumeThread());
    if (nActiveSPH < nTotalSPH && !bPreForceAllGas && !bFrozenHalo)
        markNeighbours(activeRung, 1);
    if (bPreForceAllGas)
        ckout << " in the pre-force on all gas ...";
    if (bFrozenHalo)
        ckout << " none (the actives only) ...";
    ckout << " took " << (CkWallTimer() - startTime) << " seconds."
          << endl;
#else
    if (param.bFastGas && nActiveSPH < nTotalSPH*param.dFracFastGas) {
	ckout << "Calculating densities/divv on Actives ...";
	// This also marks neighbors of actives
	DenDvDxSmoothParams pDen(TYPE_GAS, activeRung, param.csm, dTime, 1,
				 param.bConstantDiffusion, 0, 0,
                                 param.dConstAlphaMax, param.facQ, param.dFacQf, param.dFacQuplim, param.nSmoothMin);
	pDen.nSmoothMax = param.nSmoothMax;
	double startTime = CkWallTimer();
#ifdef CORRPARTITION
	treeProxy.updatefDensityQ(CkCallbackResumeThread());
	treeProxy.updatefBall(param.nSmooth, param.dConstGamma, 0, 0, CkCallbackResumeThread());
	ballSmoothMin(&pDen, dfBall2OverSoft2);
#else
	treeProxy.startSmooth(prepareSmoothParams(&pDen), 1, param.nSmooth, dfBall2OverSoft2,
			      CkCallbackResumeThread());
#endif
	ckout << " took " << (CkWallTimer() - startTime) << " seconds."
	      << endl;

	ckout << "Marking Neighbors ...";
	// This marks particles with actives as neighbors
	startTime = CkWallTimer();
	markNeighbours(activeRung, 0);
	ckout << " took " << (CkWallTimer() - startTime) << " seconds."
	      << endl;

	ckout << "Density of Neighbors ...";
	// This does neighbors (but not actives),  It also does no
	// additional marking
	DenDvDxNeighborSmParams pDenN(TYPE_GAS, activeRung, param.csm, dTime,
				      param.bConstantDiffusion,
                                      param.dConstAlphaMax, param.facQ, param.dFacQf, param.dFacQuplim, param.nSmoothMin);
	pDenN.nSmoothMax = param.nSmoothMax;
	startTime = CkWallTimer();
#ifdef CORRPARTITION
	ballSmoothMin(&pDenN, dfBall2OverSoft2);
#else
	treeProxy.startSmooth(prepareSmoothParams(&pDenN), 1, param.nSmooth, dfBall2OverSoft2,
			      CkCallbackResumeThread());
#endif
	ckout << " took " << (CkWallTimer() - startTime) << " seconds."
	      << endl;
	}
    else {
	ckout << "Calculating densities/divv ...";
	// The following smooths all GAS, and also marks neighbors of
	// actives, and those who have actives as neighbors.
	DenDvDxSmoothParams pDen(TYPE_GAS, activeRung, param.csm, dTime, 0,
				 param.bConstantDiffusion, 0, 0,
                                 param.dConstAlphaMax, param.facQ, param.dFacQf, param.dFacQuplim, param.nSmoothMin);
	pDen.nSmoothMax = param.nSmoothMax;
	double startTime = CkWallTimer();
#ifdef CORRPARTITION
	treeProxy.updatefDensityQ(CkCallbackResumeThread());
	treeProxy.updatefBall(param.nSmooth, param.dConstGamma, 0, 0, CkCallbackResumeThread());
	ballSmoothMin(&pDen, dfBall2OverSoft2);
#else
	treeProxy.startSmooth(prepareSmoothParams(&pDen), 1, param.nSmooth, dfBall2OverSoft2,
			      CkCallbackResumeThread());
#endif
	ckout << " took " << (CkWallTimer() - startTime) << " seconds."
	      << endl;

	if(verbosity > 1 && !param.bConcurrentSph)
	    memoryStatsCache();
	}
#endif
      }
#ifdef SUPERBUBBLE
    if(bPromotePending) {
        bPromotePending = false;
        promoteHotGas(activeRung);
        bGasPressureDrifted = false;
        }
#endif
    // Unless the drift of this substep has set it (DriftArgs::bPressure;
    // the check build compares)
#ifndef CORR_LIST_CHECK
    if(!bGasPressureDrifted)
#endif
    getGasPressure();
    bGasPressureDrifted = false;
 
double startTime = CkWallTimer();
#if defined(RECONSTRUCTION) || defined(PHYSVISC) || defined(CORRPARTITION) \
    || defined(CHECKQUALITY) || defined(ISPH) || defined(SUPERBUBBLE)
    ckout << "Getting preforce gradients ...";
    PreForceGradientsParams pPreForceGradients(TYPE_GAS, activeRung, param.csm, dTime, param.facQ, param.dFacQf,
                                               iGather == PRESSURE_GATHER_SHARED,
                                               param.dFacQuplim, param.nSmoothMin,
                                               param.bConstantDiffusion);
#ifdef CORRPARTITION_AV
    pPreForceGradients.bVariableAlpha = param.bVariableAlpha;
    pPreForceGradients.dQRateMin = param.dQRateMin;
    pPreForceGradients.dQRateMax = param.dQRateMax;
    pPreForceGradients.dTauAlpha = param.dTauAlpha;
#endif
#ifdef CORR_NO_DENSITY_PASS
    // The first ball gather of the step: its centres with fewer than
    // nSmoothMin neighbours take that many nearest ones.  On all gas, the
    // gas that a grown active ball adds is a centre already; with the
    // neighbours left as they are, it needs nothing.
    pPreForceGradients.bAllGas = bPreForceAllGas;
    ballQueryGate(&pPreForceGradients);
    if (ballSmoothMin(&pPreForceGradients,
                      4.0*param.dhMinOverSoft*param.dhMinOverSoft) > 0
        && nActiveSPH < nTotalSPH && !bPreForceAllGas && !bFrozenHalo)
        markGrownBalls(activeRung, &pPreForceGradients);
#else
    ballQueryGate(&pPreForceGradients);
    treeProxy.startReSmooth(prepareSmoothParams(&pPreForceGradients), CkCallbackResumeThread());
#endif
    if (bPreForceTime)
        ckout << " pre-force " << (CkWallTimer() - startTime) << " s ...";
#endif
#ifdef MHD
    // before the static cleaning, which removes the divergence a weighted
    // correction adds (and conserves sum V B)
    if (param.bMHDFluxCorrect && (bSphStepZero || activeRung == 0))
        fluxCorrect();
    // bDivBClean: 0 = no static cleaning, 1 = static cleaning in the initial
    // doSph only, 2 = also every iDivBCleanInterval global steps.
    if (param.bDivBClean >= 1 && bSphStepZero) {
        divBClean();
        iDivBCleanStepCount = 0;
        }
    else if (param.bDivBClean >= 2 && activeRung == 0) {
        if (++iDivBCleanStepCount >= param.iDivBCleanInterval) {
            divBClean();
            iDivBCleanStepCount = 0;
            }
        }
#endif
    ckout << "Calculating pressure gradients" << (iGather ? " (gather)" : "") << " ...";
    PressureSmoothParams pPressure(TYPE_GAS, activeRung, param.csm, dTime,
                                   param.dConstAlpha, param.dConstBeta,
                                   param.dThermalDiffusionCoeff, param.dMetalDiffusionCoeff,
                                   param.dEtaCourant, param.dEtaStiff, param.dEtaDiffusion,
                                   param.dMHDCleanFac, param.dMHDPsidecFac,
                                   param.dMagDiffLin, param.dMagDiffTurb, param.dMagDiffShock,
                                   param.iMagDiffSpeed,
#ifdef PHYSVISC
                                   param.dPhysViscEta, param.dPhysViscXi,
#endif
                                   param.facQ, param.dFacQf,
                                   param.dFacQuplim, param.nSmoothMin, iGather);
#ifdef CORR_NO_DENSITY_PASS
    pPressure.bFrozenHalo = bFrozenHalo;
#endif
#ifdef CORRPARTITION_AV
    pPressure.bVariableAlpha = param.bVariableAlpha;
    pPressure.dAlphaMin = param.dAlphaMin;
#ifdef MHD
    pPressure.dMagDiffLinMin = param.dMagDiffLinMin;
#endif
#endif
#ifdef HYPCOND
    pPressure.dThermalCondTau = param.dThermalCondTau;
#endif

    ballQueryGate(&pPressure);
    treeProxy.startReSmooth(prepareSmoothParams(&pPressure), CkCallbackResumeThread());
    ckout << " took " << (CkWallTimer() - startTime) << " seconds."
	  << endl;
#ifdef CORRPARTITION
#ifdef CORR_NO_DENSITY_PASS
    treeProxy.updatefBall(param.nSmooth, param.dConstGamma, 0, bCorrLists, CkCallbackResumeThread());
#else
    treeProxy.updatefBall(param.nSmooth, param.dConstGamma, 0, 0, CkCallbackResumeThread());
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
    {
        CkReductionMsg *msg;
        treeProxy.entropyMeanContrib(CkCallbackResumeThread((void*&)msg));
        double *data = (double*)msg->getData();
        double mean = (data[1] > 0.0) ? data[0]/data[1] : 0.0;
        CkFreeMsg(msg);
        treeProxy.applyEntropyMean(mean, CkCallbackResumeThread());
    }
#endif
#endif
    if(bBallMax)
        treeProxy.ballMax(activeRung, 1.0+param.ddHonHLimit,
                          CkCallbackResumeThread());
    bBallMaxSet = true;
    }

/*
 * Pressure, sound speed and signal speed (with the Alfven speed under MHD) of
 * all gas, from uPred and BPred.
 */
/// @brief The arguments of the gas pressure at time dTimePres.
void Main::gasPressureArgs(double dTimePres, GasPressureArgs &p)
{
    double a = csmTime2Exp(param.csm, dTimePres);
    p.bCooling = param.bGasCooling;
    p.gamma = param.dConstGamma;
    p.gammam1 = param.dConstGamma-1;
    p.dTuFac = param.dGasConst/(param.dConstGamma-1)
	    /param.dMeanMolWeight;
    p.dThermalCondCoeff = param.dThermalCondCoeffCode*a;
    p.dThermalCond2Coeff = param.dThermalCond2CoeffCode*a;
    p.dThermalCondSatCoeff = param.dThermalCondSatCoeff/a;
    p.dThermalCond2SatCoeff = param.dThermalCond2SatCoeff/a;
    p.dEvapMinTemp = param.dEvapMinTemp;
    p.dtFacCourant = param.dEtaCourant*a*2.0/1.6;
    p.dResolveJeans = param.dResolveJeans/a;
}

void Main::getGasPressure()
{
    GasPressureArgs p;
    gasPressureArgs(dTime, p);
    if(param.bGasCooling)
    treeProxy.getCoolingGasPressure(p.gamma, p.gammam1,
            p.dThermalCondCoeff, p.dThermalCond2Coeff,
            p.dThermalCondSatCoeff, p.dThermalCond2SatCoeff,
            p.dEvapMinTemp,	p.dtFacCourant,
            p.dResolveJeans, CkCallbackResumeThread());
    else
	treeProxy.getAdiabaticGasPressure(p.gamma,
					p.gammam1, p.dTuFac, p.dThermalCondCoeff, p.dThermalCond2Coeff,
                    p.dThermalCondSatCoeff, p.dThermalCond2SatCoeff,
                    p.dEvapMinTemp,	p.dtFacCourant, p.dResolveJeans,
                    CkCallbackResumeThread());
    }

#ifdef MHD
/*
 * bMHDFluxCorrect: in a periodic box the net flux sum_a V_a B_a is
 * conserved (comoving: B = a^3/2 B_phys, so the conserved flux is that of
 * B_c = a^2 B_phys = sqrt(a) B and sum V B falls as a^-1/2, the field's
 * -H B/2 term), but the induction's monopole term -sum_a V_a v_a D_a
 * moves it.
 * At each global step (all gas synchronized) add the field dB_a = lambda w_a
 * that restores the flux to its target: its value at the first call (kept
 * in the checkpoint), with the comoving factor.  The weight
 * w_a = |B_a| (iMHDFluxCorrectWeight 0, the default) changes every particle's
 * field by the same small fraction, so nothing reaches the weak-field (low
 * density) gas; w_a = 1 (1) is the uniform, divergence-free field.  The
 * static cleaning after it removes the divergence of the |B| weight.  The
 * magnetic energy this changes goes to the energy debug sum
 * (MHD_ENERGYDEBUG).
 */
void Main::fluxCorrect()
{
    CkReductionMsg *msg;
    treeProxy.fluxSumContrib(CkCallbackResumeThread((void*&)msg));
    const double *d = (const double *)msg->getData();
    const Vector3D<double> phi(d[0], d[1], d[2]);
    // sum V w of the weight: V|B| (0, field strength) or V (1, uniform)
    const int iW = param.iMHDFluxCorrectWeight;
    const double vol = d[iW == 1 ? 3 : 4];
    CkFreeMsg(msg);
    if (!bFluxTargetSet) {
        vFluxTarget0 = phi;
        dFluxTargetTime0 = dTime;
        bFluxTargetSet = 1;
        return;
        }
    Vector3D<double> target = vFluxTarget0;
    if (param.csm->bComove)
        target *= sqrt(csmTime2Exp(param.csm, dFluxTargetTime0)
                       /csmTime2Exp(param.csm, dTime));
    if (vol <= 0.0) return;
    // dB_a = lambda w_a with lambda = (target - Phi)/sum V w
    const Vector3D<double> dB = (target - phi)/vol;
    treeProxy.applyFluxShift(dB.x, dB.y, dB.z, iW, CkCallbackResumeThread());
    if (verbosity)
        CkPrintf("Flux correction: lambda = (%g, %g, %g), flux (%g, %g, %g) -> target (%g, %g, %g)\n",
                 dB.x, dB.y, dB.z, phi.x, phi.y, phi.z, target.x, target.y, target.z);
}

/// The net flux sum V B (from BPred, at the time of the step) and, for the
/// weights, sum V and sum V|B| of the gas
void TreePiece::fluxSumContrib(const CkCallback& cb)
{
    double data[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i];
        if (!TYPETest(p, TYPE_GAS) || !(p->fDensity > 0.0)) continue;
        const double V = p->mass/p->fDensity;
        const Vector3D<double> B = BFromEvolved(p->BPred(), p->fDensity);
        data[0] += V*B.x;
        data[1] += V*B.y;
        data[2] += V*B.z;
        data[3] += V;
        data[4] += V*sqrt(dot(B, B));
        }
    contribute(5*sizeof(double), data, CkReduction::sum_double, cb);
}

/// Every gas particle's field shifted by lambda w_a (B and BPred), w = |B_a|
/// (iWeight 0) or 1 (iWeight 1)
void TreePiece::applyFluxShift(double dBx, double dBy, double dBz, int iWeight, const CkCallback& cb)
{
    const Vector3D<double> lambda(dBx, dBy, dBz);
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i];
        if (!TYPETest(p, TYPE_GAS) || !(p->fDensity > 0.0)) continue;
        const Vector3D<double> bOld = BFromEvolved(p->BPred(), p->fDensity);
        const double w = iWeight == 1 ? 1.0 : sqrt(dot(bOld, bOld));
        const Vector3D<double> dW = evolvedFromB(w*lambda, p->fDensity);
#ifdef MHD_ENERGYDEBUG
        const Vector3D<double> b0 = BFromEvolved(p->BPred(), p->fDensity);
#endif
        p->B() += dW;
        p->BPred() += dW;
#ifdef MHD_ENERGYDEBUG
        const Vector3D<double> b1 = BFromEvolved(p->BPred(), p->fDensity);
        p->eDebug() += 0.5*p->mass*(dot(b0, b0) - dot(b1, b1))/p->fDensity;
#endif
        }
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
}

/*
 * Static (frozen-particle) divergence cleaning, gasoline's msrDivBClean: with
 * the particles held fixed, evolve only psi and B through the cleaning
 * equations (staggered: psi from div B, then B from grad psi) until the mean
 * (iDivBCleanCrit = 1) or max (0) of h|div B|/|B| over the gas falls below
 * dDivBCleanTarget.  Only called with all gas active; needs the ISPH matrix,
 * so it runs after the pre-force passes.
 */
void Main::divBClean()
{
    const int activeRung = 0;
    const bool bCheb = param.iDivBCleanSolver == 1;
    // Chebyshev: a Courant factor that puts every particle at the load cap
    const double dCourant = bCheb ? 4.0 : param.dDivBCleanCourant;
    double dtFacCourant = dCourant*csmTime2Exp(param.csm, dTime)*2.0/1.6;
    double sigmaF = param.dFacQf;
    double maxErr = 0.0, meanErr = 0.0, minDt = 0.0, crit;
    double maxFace = 0.0, nFace2 = 0.0;  // face operator sizes (faceOpFac)
    double nBad = 0.0;  // gas whose field is not finite
    int64_t nGas = 0;
    double nSavedPairs = 0.0, nSavedBytes = 0.0;  // lists saved for the replays
    double nSavedWide = 0.0;  // pieces whose saved indices are 4 bytes
    int iter;
    /* Chebyshev solver (iDivBCleanSolver 1).  With the particles frozen the
     * cleaning is linear: pass A gives s = -c D B (c the boosted speed, D
     * the divergence) and pass B gives dB = (c D)^T d, the adjoint in the
     * energy sum V (B^2 + psi^2).  The damped waves are the iteration
     * B += alpha dB along d = s + beta d with alpha and beta fixed; here
     * they follow the Chebyshev recurrence for eigenvalues in [b/kappa, b],
     * b = dDivBCleanLoadMax^2 (the load cap's bound on the operator times
     * the sub-step squared): as damped waves, a sub-step that grows from
     * sqrt(2/b) towards the stability limit 2/sqrt(b) and a damping that
     * falls from 1, never negative.  B changes only through pass B, so the
     * flux sum V B is kept; a step that would raise the magnetic energy is
     * replaced by the one that lowers it most, and if b was taken below the
     * bound (dDivBCleanChebBound < 1) the bound itself is used from there
     * on.  B moves towards the same divergence-free field as the damped
     * waves, the nearest in magnetic energy. */
    double cgSS = 0.0, cgSD = 0.0;  // (s,s) and (s,d) of the last pass A
    double eMagNow = 0.0, eMagFirst = 0.0;  // magnetic energy (code units)
    double eMagRise = 0.0;  // its largest rise in one iteration
    Vector3D<double> fluxNow = 0.0, fluxFirst = 0.0;  // sum V B
    double fluxAbs = 0.0;  // sum V |B|
    /* Wall-clock split of the cleaning, for the timing line at the end */
    double tStart = CkWallTimer();
    double tSmoothA = 0.0, tSmoothB = 0.0, tStats = 0.0, tPres = 0.0, tStep = 0.0;
    int nSmooth = 0;
    const int nProfPe = std::min(CkMyNodeSize(), SMOOTHPROF_MAXPE);
    for (int ip = 0; ip < nProfPe; ++ip)
        for (int is = 0; is < SP_NSLOT; ++is) smoothProf[ip].t[is] = 0.0;

    /* The dimensionless divergence error and the smallest cleaning sub-step */
    auto stats = [&]() {
        double t0 = CkWallTimer();
        CkReductionMsg *msg;
        treeProxy.divBCleanStats(activeRung, dtFacCourant, 1, 0.0,
                                 CkCallbackResumeThread((void*&)msg));
        double *dMax = (double *)msg->getData();
        maxErr = dMax[0];
        minDt = -dMax[1];
        maxFace = dMax[2];
        CkFreeMsg(msg);
        treeProxy.divBCleanStats(activeRung, dtFacCourant, 0, 0.0,
                                 CkCallbackResumeThread((void*&)msg));
        double *dSum = (double *)msg->getData();
        nGas = (int64_t) dSum[1];
        nFace2 = dSum[5];
        nBad = dSum[6];
        cgSS = dSum[7];
        cgSD = dSum[8];
        eMagNow = dSum[9];
        fluxNow = Vector3D<double>(dSum[10], dSum[11], dSum[12]);
        fluxAbs = dSum[13];
        meanErr = (nGas > 0) ? dSum[0]/nGas : 0.0;
        if (dSum[2] > nSavedPairs) {
            nSavedPairs = dSum[2];
            nSavedBytes = dSum[3];
            nSavedWide = dSum[4];
            }
        CkFreeMsg(msg);
        dDivBCleanDtMin = minDt;
        tStats += CkWallTimer() - t0;
        };
    /* The same from the per-PE sums the last pass A gathered as it
     * completed each particle (bStatsPass): one reduction, no sweep */
    bool bStatsPass = false;
    double dPsiStepPass = 0.0;  // the psi step done by pass B
    double dDirBetaPass = -1.0;  // the Chebyshev direction set by pass B
    auto statsPass = [&]() {
        double t0 = CkWallTimer();
        CkReductionMsg *msg;
        dMProxy.divBCleanStatsCollect(CkCallbackResumeThread((void*&)msg));
        const double *d = (const double *)msg->getData();
        maxErr = d[0];
        minDt = -d[1];
        maxFace = d[2];
        nGas = (int64_t) d[4];
        nFace2 = d[5];
        nBad = d[6];
        cgSS = d[7];
        cgSD = d[8];
        eMagNow = d[9];
        fluxNow = Vector3D<double>(d[10], d[11], d[12]);
        fluxAbs = d[13];
        meanErr = (nGas > 0) ? d[3]/nGas : 0.0;
        CkFreeMsg(msg);
        dDivBCleanDtMin = minDt;
        tStats += CkWallTimer() - t0;
        };
    // The particles do not move, so the first pass saves the neighbour
    // lists and the later passes skip the tree walk.  Neighbours on other
    // processes stay as ghost copies for the whole call: each iteration
    // their owners send them B, and what pass B adds to them goes back.
    int iNbrs = param.bDivBCleanSaveNbr ? 1 : 0;
    const bool bSaveNbrs = iNbrs != 0;
    bool bGhosts = false;  // some process holds ghosts (set-up)
    double tFirstA = 0.0;
    double dLoadMaxPass = 0.0;  // mode 3's cap
    auto smoothClean = [&](int iMode, double &tPass) {
        double t0 = CkWallTimer();
        DivBCleanSmoothParams pClean(TYPE_GAS, activeRung, param.csm, dTime,
                                     sigmaF, dCourant,
                                     dDivBCleanDtMin, param.dDivBCleanOverMax,
                                     bCheb ? 0.0 : param.dDivBCleanSigma, iMode);
        pClean.iNbrs = iNbrs;
        pClean.dLoadMax = dLoadMaxPass;
        pClean.bStats = bStatsPass;
        pClean.dPsiStep = dPsiStepPass;
        pClean.dDirBeta = dDirBetaPass;
        // the replays: one entry per process, not one per piece
        if (iNbrs == 2)
            dMProxy.reSmoothSavedNode(prepareSmoothParams(&pClean),
                                      CkCallbackResumeThread());
        else
            treeProxy.startReSmooth(prepareSmoothParams(&pClean),
                                    CkCallbackResumeThread());
        if (iNbrs == 1)
            iNbrs = 2;
        tPass += CkWallTimer() - t0;
        if (nSmooth == 0)
            tFirstA = CkWallTimer() - t0;
        ++nSmooth;
        };
    double tGhostSetup = 0.0, tGhostRefresh = 0.0, tGhostReturn = 0.0,
        tGhostFree = 0.0;
    std::vector<double> ghostSizes;  // SmoothGhosts::ST_N per process
    auto ghostSetup = [&]() {  // tables of the copies the first pass kept
        if (!bSaveNbrs) return;
        double t0 = CkWallTimer();
        CkReductionMsg *msg;
        dMProxy.divBGhostSetup(CkCallbackResumeThread((void*&)msg));
        const double *d = (const double *)msg->getData();
        ghostSizes.assign(d, d + msg->getSize()/sizeof(double));
        CkFreeMsg(msg);
        for (size_t i = 0; i < ghostSizes.size(); i += SmoothGhosts::ST_N)
            if (ghostSizes[i + SmoothGhosts::ST_OWNERS] > 0)
                bGhosts = true;
        tGhostSetup += CkWallTimer() - t0;
        };
    auto ghostRefresh = [&]() {  // the owners' BPred to their ghosts
        if (!bGhosts) return;
        double t0 = CkWallTimer();
        dMProxy.divBGhostRefresh(CkCallbackResumeThread());
        tGhostRefresh += CkWallTimer() - t0;
        };
    auto ghostReturn = [&]() {  // the ghosts' BDot to their owners
        if (!bGhosts) return;
        double t0 = CkWallTimer();
        dMProxy.divBGhostReturn(CkCallbackResumeThread());
        tGhostReturn += CkWallTimer() - t0;
        };
    auto ghostFree = [&]() {
        if (!bSaveNbrs) return;
        double t0 = CkWallTimer();
        dMProxy.divBGhostFree(CkCallbackResumeThread());
        tGhostFree += CkWallTimer() - t0;
        };
    auto pressure = [&]() {
        double t0 = CkWallTimer();
        getGasPressure();  // vSig follows the cleaned B
        tPres += CkWallTimer() - t0;
        };
    auto step = [&](double dt, int iWhat) {
        double t0 = CkWallTimer();
        treeProxy.divBCleanStep(activeRung, dt, iWhat, CkCallbackResumeThread());
        tStep += CkWallTimer() - t0;
        };
    /* The B step (iWhat 2, or 5 with vSig), in one entry per process over
     * the pieces that saved lists */
    auto stepB = [&](double dt, int iWhat) {
        if (!bSaveNbrs) {
            step(dt, iWhat);
            return;
            }
        double t0 = CkWallTimer();
        dMProxy.divBCleanStepNode(activeRung, dt, iWhat,
                                  CkCallbackResumeThread());
        tStep += CkWallTimer() - t0;
        };

    /* Abort when the field is not finite, or when the smallest cleaning
     * step falls below 1e-6 of the call's first: an unstable cleaning grows
     * |B| and vSig without bound (the step falls by orders of magnitude
     * long before B turns NaN), and a NaN field counts as zero error and
     * would end the iterations as converged.  The offending particles are
     * printed before the abort. */
    double minDtFirst = 0.0;
    auto guard = [&](int it) {
        const bool bCollapse = minDtFirst > 0.0 && minDtFirst < FLT_MAX
            && minDt < 1e-6*minDtFirst;
        if (nBad == 0.0 && !bCollapse) return;
        CkReductionMsg *msg;
        treeProxy.divBCleanStats(activeRung, dtFacCourant, 1,
                                 bCollapse ? 1e-6*minDtFirst : 0.0,
                                 CkCallbackResumeThread((void*&)msg));
        CkFreeMsg(msg);
        CkError("DivBClean failure at iteration %d: %.0f gas with B, div B, psi or vSig not finite;"
                " smallest cleaning step %g against %g at the start; maxErr %g meanErr %g\n",
                it, nBad, minDt, minDtFirst, maxErr, meanErr);
        CkAbort("Static divB cleaning diverged (see the DivBClean failure lines)\n");
        };

    /* The load cap: the sub-step bounds each particle's own coupling
     * through F, but not what it receives from neighbours whose density
     * differs strongly (each coupling carries sqrt(V_p/V_q)).  With every
     * row and column load below dDivBCleanLoadMax the cleaning operator
     * times the sub-step stays below it (Schur bound), and the explicit
     * update is stable below 2.  Particles above the cap are slowed (their
     * boost times phi < 1), the rest keep their speed. */
    double loadRowMax = 0.0, loadColMax = 0.0, nSlowed = 0.0, tLoad = 0.0;
    auto loadCap = [&]() {
        double t0 = CkWallTimer();
        smoothClean(2, tSmoothB);
        ghostReturn();
        CkReductionMsg *msg;
        treeProxy.divBCleanStats(activeRung, dtFacCourant, 2, param.dDivBCleanLoadMax,
                                 CkCallbackResumeThread((void*&)msg));
        loadRowMax = ((double *)msg->getData())[0];
        loadColMax = ((double *)msg->getData())[1];
        CkFreeMsg(msg);
        ghostRefresh();
        dLoadMaxPass = param.dDivBCleanLoadMax;
        smoothClean(3, tSmoothA);
        dLoadMaxPass = 0.0;
        treeProxy.divBCleanStats(activeRung, dtFacCourant, 3, 0.0,
                                 CkCallbackResumeThread((void*&)msg));
        nSlowed = ((double *)msg->getData())[0];
        CkFreeMsg(msg);
        ghostRefresh();
        tLoad += CkWallTimer() - t0;
        };

    step(0.0, 0);
    if (bCheb && !(param.dDivBCleanLoadMax > 0.0))
        CkAbort("iDivBCleanSolver 1 needs the load cap (dDivBCleanLoadMax > 0)\n");
    ghostFree();  // nothing left from an earlier call
    // minDt needs only vSig and h, so the first pass already gets this
    // call's sub-step; the error part of this first stats() is stale
    pressure();
    stats();
    smoothClean(0, tSmoothA);
    stats();
    // div B does not depend on the speeds: only a call that will iterate
    // needs the ghosts, the load cap and psi's slot
    if (((param.iDivBCleanCrit == 1) ? meanErr : maxErr) >= param.dDivBCleanTarget) {
        if (bCheb) step(0.0, 4);  // psi makes way for the search direction
        ghostSetup();
        if (param.dDivBCleanLoadMax > 0.0) {
            loadCap();
            // the slowed particles shorten the sub-step: psi source again
            stats();
            smoothClean(0, tSmoothA);
            stats();
            }
        }
    minDtFirst = minDt;
    eMagFirst = eMagNow;
    fluxFirst = fluxNow;
    const double fluxAbsFirst = fluxAbs;
    double eMagLast = eMagNow;
    auto energyRise = [&]() {
        eMagRise = std::max(eMagRise, eMagNow - eMagLast);
        eMagLast = eMagNow;
        };
    guard(0);
    if (verbosity > 1)
        CkPrintf("  DivBClean iter %d: maxErr %g meanErr %g minDt %g (nGas %ld)\n",
                 0, maxErr, meanErr, minDt, (long) nGas);

    if (bCheb) {
        /* the range, if not given, from the reduction asked for: a narrow
         * range reaches a nearby target soonest, a far one needs the long
         * waves */
        double kappa = param.dDivBCleanChebKappa;
        if (!(kappa > 0.0)) {
            crit = (param.iDivBCleanCrit == 1) ? meanErr : maxErr;
            kappa = std::min(std::max(16.0*crit/param.dDivBCleanTarget, 64.0), 256.0);
            }
        // largest eigenvalue assumed (fraction of the bound); iteration kCyc
        double dBound = std::min(param.dDivBCleanChebBound, 1.0), rho = 0.0;
        int kCyc = 0;
        int nChebShort = 0;  // steps replaced: the energy must not rise
        for (iter = 1; iter <= param.nDivBCleanIterMax; ++iter) {
            crit = (param.iDivBCleanCrit == 1) ? meanErr : maxErr;
            if (crit < param.dDivBCleanTarget) break;
            const double bCheby = dBound*param.dDivBCleanLoadMax
                *param.dDivBCleanLoadMax;
            const double theta = 0.5*bCheby*(1.0 + 1.0/kappa);
            const double delta = 0.5*bCheby*(1.0 - 1.0/kappa);
            double alpha, beta;
            if (kCyc == 0) {
                rho = delta/theta;
                alpha = 1.0/theta;
                beta = 0.0;
                }
            else {
                beta = (kCyc == 1) ? 0.5*rho*rho : rho*rho;
                rho = 1.0/(2.0*theta/delta - rho);
                alpha = 2.0*rho/delta;
                }
            ++kCyc;
            alpha *= minDt*minDt;
            double sd = cgSS + beta*cgSD;  // (s,d) of the new direction
            if (!(sd > 0.0)) {  // not a descent direction: restart from s
                beta = 0.0;
                sd = cgSS;
                }
            // the direction: in the replays pass B sets it as it starts
            if (bSaveNbrs)
                dDirBetaPass = beta;
            else
                step(beta, 3);
            smoothClean(1, tSmoothB);
            dDirBetaPass = -1.0;
            ghostReturn();
            double t0 = CkWallTimer();
            CkReductionMsg *msg;
            treeProxy.divBCleanStats(activeRung, dtFacCourant, 4, 0.0,
                                     CkCallbackResumeThread((void*&)msg));
            const double dBdB = ((double *)msg->getData())[0];
            CkFreeMsg(msg);
            tStats += CkWallTimer() - t0;
            if (!(dBdB > 0.0)) break;  // nothing left to remove
            /* the energy changes by -alpha (s,d) + alpha^2 (dB,dB)/2: lowest
             * at (s,d)/(dB,dB), a rise beyond twice that */
            if (alpha > 2.0*sd/dBdB) {
                alpha = sd/dBdB;
                ++nChebShort;
                if (dBound < 1.0) {  // an eigenvalue above b: the bound itself
                    dBound = 1.0;
                    kCyc = 0;
                    }
                }
            stepB(alpha, 2); // B along the direction
            ghostRefresh();
            bStatsPass = bSaveNbrs;  // a replay: each particle once
            smoothClean(0, tSmoothA);
            if (bStatsPass)
                statsPass();
            else
                stats();
            bStatsPass = false;
            energyRise();
            guard(iter);
            if (verbosity > 1)
                CkPrintf("  DivBClean iter %d: maxErr %g meanErr %g alpha %g beta %g (s,s) %g eMag %.10g\n",
                         iter, maxErr, meanErr, alpha, beta, cgSS, eMagNow);
            }
        if (iter > 1) {
            step(0.0, 4);  // psi is zero after the projection
            pressure();  // vSig follows the cleaned B
            }
        CkPrintf("DivBClean Chebyshev: range %g, largest eigenvalue %g of the bound, %d steps replaced\n",
                 kappa, dBound, nChebShort);
        }
    else for (iter = 1; iter <= param.nDivBCleanIterMax; ++iter) {
        crit = (param.iDivBCleanCrit == 1) ? meanErr : maxErr;
        if (crit < param.dDivBCleanTarget) break;
        // psi from div B: in the replays pass B does it as it starts
        if (bSaveNbrs)
            dPsiStepPass = minDt;
        else
            step(minDt, 1);
        smoothClean(1, tSmoothB);
        dPsiStepPass = 0.0;
        ghostReturn();
        stepB(minDt, 5); // B from grad psi, and vSig: all of the gas
                         // pressure that depends on B
        ghostRefresh();
        bStatsPass = bSaveNbrs;  // a replay: each particle once
        smoothClean(0, tSmoothA);
        if (bStatsPass)
            statsPass();
        else
            stats();
        bStatsPass = false;
        energyRise();
        guard(iter);
        if (verbosity > 1)
            CkPrintf("  DivBClean iter %d: maxErr %g meanErr %g minDt %g (nGas %ld)\n",
                     iter, maxErr, meanErr, minDt, (long) nGas);
        }
    if (!bCheb && iter > 1)
        pressure();  // the time step limit from the cleaned B
    step(minDt, 0);
    ghostFree();
    int nDone = (iter > param.nDivBCleanIterMax) ? param.nDivBCleanIterMax : iter;
    CkPrintf("DivBClean: %d %siters over %ld gas, maxErr %g meanErr %g (%s target %g), face size F max %g, %.0f above 2\n",
             nDone, bCheb ? "Chebyshev " : "", (long) nGas, maxErr, meanErr,
             (param.iDivBCleanCrit == 1 ? "mean" : "max"), param.dDivBCleanTarget, maxFace, nFace2);
    CkPrintf("DivBClean energy: magnetic %.10g -> %.10g, change %g of it, largest rise in one iteration %g of it\n",
             eMagFirst, eMagNow, eMagFirst > 0.0 ? (eMagNow - eMagFirst)/eMagFirst : 0.0,
             eMagFirst > 0.0 ? eMagRise/eMagFirst : 0.0);
    CkPrintf("DivBClean flux: sum V B %.10g %.10g %.10g -> %.10g %.10g %.10g, change %g %g %g of sum V |B|\n",
             fluxFirst.x, fluxFirst.y, fluxFirst.z, fluxNow.x, fluxNow.y, fluxNow.z,
             fluxAbsFirst > 0.0 ? (fluxNow.x - fluxFirst.x)/fluxAbsFirst : 0.0,
             fluxAbsFirst > 0.0 ? (fluxNow.y - fluxFirst.y)/fluxAbsFirst : 0.0,
             fluxAbsFirst > 0.0 ? (fluxNow.z - fluxFirst.z)/fluxAbsFirst : 0.0);
    if (loadRowMax > 0.0)
        CkPrintf("DivBClean loads: max row %g column %g, cap %g: %.0f gas slowed, %g s\n",
                 loadRowMax, loadColMax, param.dDivBCleanLoadMax, nSlowed, tLoad);
    if (nSavedPairs > 0)
        CkPrintf("DivBClean saved neighbour lists: %.0f pairs, %.1f per gas particle, %.1f MB,"
                 " %.0f pieces with 4-byte indices\n",
                 nSavedPairs, nSavedPairs/nGas, nSavedBytes/1048576.0, nSavedWide);
    if (bGhosts) {
        /* min/mean/max over the processes of each ghost size; i = ST_N is
         * the PE copies per bucket */
        const int nS = SmoothGhosts::ST_N;
        const int nProc = ghostSizes.size()/nS;
        auto mmm = [&](int i, const char *fmt) {
            double lo = HUGE_VAL, sum = 0.0, hi = -HUGE_VAL;
            for (int ip = 0; ip < nProc; ++ip) {
                const double *s = &ghostSizes[ip*nS];
                double x = s[i < nS ? i : SmoothGhosts::ST_COPIES];
                if (i == nS)
                    x = (s[SmoothGhosts::ST_BUCKETS] > 0)
                        ? x/s[SmoothGhosts::ST_BUCKETS] : 0.0;
                lo = std::min(lo, x);
                sum += x;
                hi = std::max(hi, x);
                }
            char buf[96];
            snprintf(buf, sizeof(buf), fmt, lo, sum/nProc, hi);
            return std::string(buf);
            };
        const char *fInt = "%.0f/%.0f/%.0f";
        CkPrintf("DivBClean ghosts per process (min/mean/max over %d): buckets %s, "
                 "particles %s, PE copies per bucket %s, owner processes %s, "
                 "holder processes %s, particles sent %s, MB %s\n", nProc,
                 mmm(SmoothGhosts::ST_BUCKETS, fInt).c_str(),
                 mmm(SmoothGhosts::ST_PARTS, fInt).c_str(),
                 mmm(nS, "%.2f/%.2f/%.2f").c_str(),
                 mmm(SmoothGhosts::ST_OWNERS, "%.0f/%.1f/%.0f").c_str(),
                 mmm(SmoothGhosts::ST_HOLDERS, "%.0f/%.1f/%.0f").c_str(),
                 mmm(SmoothGhosts::ST_SENTPARTS, fInt).c_str(),
                 mmm(SmoothGhosts::ST_MB, "%.1f/%.1f/%.1f").c_str());
        }
    /* Per-PE handler times: average over this node's PEs, and the busiest PE */
    double tProf[SP_NSLOT] = {0.0}, tBusyMax = 0.0;
    for (int ip = 0; ip < nProfPe; ++ip) {
        const double *t = smoothProf[ip].t;
        double tBusy = t[SP_WALK] + t[SP_RECV] + t[SP_FILL] + t[SP_UNPACK]
            + t[SP_FLUSH] + t[SP_START];
        if (tBusy > tBusyMax) tBusyMax = tBusy;
        for (int is = 0; is < SP_NSLOT; ++is) tProf[is] += t[is]/nProfPe;
        }
    double tBusyAvg = tProf[SP_WALK] + tProf[SP_RECV] + tProf[SP_FILL]
        + tProf[SP_UNPACK] + tProf[SP_FLUSH] + tProf[SP_START];
    CkPrintf("DivBClean timing: total %g s, %d smooths: pass A %g s, pass B %g s "
             "(fcnSmooth %g s per PE), stats %g s, gas pressure %g s, steps %g s, "
             "first pass A %g s, ghosts %g s (set-up %g s, refresh %g s, return %g s, free %g s)\n",
             CkWallTimer() - tStart, nSmooth, tSmoothA, tSmoothB,
             tProf[SP_FCN], tStats, tPres, tStep, tFirstA,
             tGhostSetup + tGhostRefresh + tGhostReturn + tGhostFree,
             tGhostSetup, tGhostRefresh, tGhostReturn, tGhostFree);
    CkPrintf("DivBClean profile, s per PE (avg of %d): walk %g (of which fcnSmooth %g, "
             "writeback %g), remote recv %g, fill %g, unpack %g, flush %g, start %g; "
             "busy avg %g max %g of smooth wall %g\n",
             nProfPe, tProf[SP_WALK], tProf[SP_FCN], tProf[SP_WRITEBACK],
             tProf[SP_RECV], tProf[SP_FILL], tProf[SP_UNPACK], tProf[SP_FLUSH],
             tProf[SP_START], tBusyAvg, tBusyMax, tSmoothA + tSmoothB);
    }
#endif

/*
 * Initialize energy and ionization state for cooling particles
 */
void TreePiece::InitEnergy(double dTuFac, // T to internal energy
			   double z,	  // redshift
			   double dTime,
               double gammam1,
			   const CkCallback& cb)
{
#ifndef COOLING_NONE
    COOL *cl;

    dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
    cl = dm->Cool;
#endif

    for(unsigned int i = 1; i <= myNumParticles; ++i) {
	GravityParticle *p = &myParticles[i];
	if (TYPETest(p, TYPE_GAS) && p->rung >= activeRung) {
#ifndef COOLING_NONE
	    double T,E;
	    T = p->u() / dTuFac;
	    CoolInitEnergyAndParticleData(cl, &p->CoolParticle(), &E,
					  p->fDensity, T, p->fMetals() );
	    p->u() = E;
#endif
	    p->uPred() = p->u();
#ifdef SUPERBUBBLE
        E = p->uHot();
	if(E > 0) {
		double frac = p->massHot()/p->mass;
		double PoverRho = gammam1*(p->uHot()*frac+p->u()*(1-frac));
		double fDensity = p->fDensity*PoverRho/(gammam1*p->uHot()); /* Density of bubble part of particle */
                T = CoolCodeEnergyToTemperature(dm->Cool, &p->CoolParticle(), p->uHot(),
#ifdef COOLING_GRACKLE
                                                fDensity, /* GRACKLE needs density */
#endif
                                                p->fMetals());
		CoolInitEnergyAndParticleData(dm->Cool, &p->CoolParticleHot(), &E, fDensity, T, p->fMetals());
		p->cpHotInit() = 0;
	}
        p->uHotPred() = p->uHot();
#endif 
	    }
	}
    // Use shadow array to avoid reduction conflict
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
    }



/*
 * Convert the input field to the evolved variable (B/rho, B/sqrt(rho), ...),
 * as the ICs always hold the physical B.
 */
void TreePiece::InitBFieldOverRho(const CkCallback& cb)
{
#if defined(MHD) && (MHD_B_VAR != MHD_B_VAR_B)
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
  GravityParticle *p = &myParticles[i];
  if (TYPETest(p, TYPE_GAS)) {
    assert(p->fDensity > 0.0);
    p->B()=evolvedFromB(p->B(), p->fDensity);
    p->BPred()=p->B();
  }
    }
        // Use shadow array to avoid reduction conflict
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
#endif
}

/// bFlagged: only the gas flagged TYPE_NbrOfACTIVE was a centre of the
/// passes since corrStartSph().  Every other gas particle still has
/// fDensityQ = fDensity and the fBall of that density, so the update would
/// change nothing: only the buckets of the flag record are looked at.
void TreePiece::updatefBall(int nSmooth, double gamma, int bStarting, int bFlagged, const CkCallback& cb)
{
#ifdef CORRPARTITION
    double gammam1 = gamma - 1.0;
    const bool bRecord = bFlagged && bRungBounds && bNbrFlagRecord
        && bucketNbrFlagged.size() == numBuckets;
    auto update = [&](int iFirst, int iLast) {
    for(int i = iFirst; i <= iLast; ++i) {
        GravityParticle *p = &myParticles[i];
        if(TYPETest(p, TYPE_GAS)){
            double fDensityOld = p->fDensity;
	    //p->fDensityQ() = fDensityOld; //disable correction drhodt basically
            double Qeff = (fDensityOld > 0.0 ? p->fDensityQ()/fDensityOld : 1.0);
            p->fDensity = p->fDensityQ();
            p->fDensity0() = p->fDensity0()*Qeff;
            p->fBall = corrPartitionBall(p->mass, p->fDensity, nSmooth);
if (!bStarting) {
            // the evolved B is left alone: B/sqrt(rho) keeps the magnetic
            // energy through the reset, B/rho the flux V B
#ifdef CORRPARTITION_ENTROPY_CLEANING
                p->dsErr()     -= gammam1*log(Qeff);
                p->sErrPred()  -= gammam1*log(Qeff);
                p->sErr()      -= gammam1*log(Qeff);
            
#endif
}
        }
    }
    };
    if(!bRecord) {
        if(myNumParticles > 0)
            update(1, myNumParticles);
        }
    else
        for(unsigned int j = 0; j < numBuckets; ++j) {
            GenericTreeNode *node = bucketList[j];
            if(bucketNbrFlagged[j]) {
                update(node->firstParticle, node->lastParticle);
                continue;
                }
#ifdef CORR_LIST_CHECK
            for(int i = node->firstParticle; i <= node->lastParticle; ++i) {
                GravityParticle *p = &myParticles[i];
                if(TYPETest(p, TYPE_GAS)
                   && (TYPETest(p, TYPE_NbrOfACTIVE)
                       || p->fDensityQ() != p->fDensity
                       || p->fBall != corrPartitionBall(p->mass, p->fDensity,
                                                        nSmooth)))
                    CkAbort("CORR_LIST_CHECK: updatefBall() would change gas outside the flag record");
                }
#endif
            }
#endif
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
}

void TreePiece::updatefDensityQ(const CkCallback& cb)
{
#ifdef CORRPARTITION
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i];
        if(TYPETest(p, TYPE_GAS)) {
            p->fDensityQ() = p->fDensity;
        }
    }
#endif
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
}

/// After the total densities of an output: put back the gas fDensity and
/// fBall they overwrote, the values the closing kick before the output
/// left: fDensity = fDensity0 and fBall from it.
void TreePiece::restoreCorrDensity(int nSmooth, const CkCallback& cb)
{
#ifdef CORRPARTITION
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i];
        if(TYPETest(p, TYPE_GAS)) {
            p->fDensity = p->fDensity0();
            p->fBall = corrPartitionBall(p->mass, p->fDensity, nSmooth);
        }
    }
#endif
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
}

/// Start of the SPH step without a density pass (CORR_NO_DENSITY_PASS): the
/// partition iterations start from fDensity (fDensityQ), fBall follows it
/// (as updatefDensityQ() and updatefBall() leave them), and the flags of the
/// last step's neighbours go: the actives are flagged here, their
/// neighbours by the marking.
///
/// bActivesOnly: no marking follows, so the flags stand for the whole SPH
/// step and the buckets that hold one are recorded here (bucketNbrFlagged):
/// the passes on the flagged, updatefBall() and the closing ballMax then
/// look at those buckets only.
/// dBallMaxFac > 0 (with bActivesOnly): the gas below activeRung is a
/// centre of no pass, its fBall is final here, and nothing reads its
/// fBallMax before the next tree build: it gets the fBallMax that the
/// closing ballMax would give it, which is then left to the actives
/// (ballMaxChanged()).
/// bDrifted bit 0 (with bActivesOnly): the drift of this substep has done
/// all of this for the gas below activeRung (driftRange(),
/// DriftArgs::nSmoothCorr) and the next drift sets its fBallMax: only the
/// actives get their flag.  Bit 1: the drift has set the gas pressure, for
/// the comparison of the check build.
void TreePiece::corrStartSph(int nSmooth, int activeRung, int bActivesOnly, double dBallMaxFac, int bDrifted, const CkCallback& cb)
{
#ifdef CORRPARTITION
#ifdef CORR_LIST_CHECK
    bPressureDriftCheck = (bDrifted & 2) != 0;
#endif
    bDrifted &= 1;
#ifdef CORR_LIST_CHECK
    // The check build runs the loop over all gas after it has compared
    if(bDrifted) {
        for(unsigned int i = 1; i <= myNumParticles; ++i) {
            GravityParticle *p = &myParticles[i];
            if(!TYPETest(p, TYPE_GAS))
                continue;
            if(TYPETest(p, TYPE_NbrOfACTIVE))
                CkAbort("CORR_LIST_CHECK: gas flagged after the drift");
            if(p->fDensityQ() != p->fDensity
               || p->fBall != corrPartitionBall(p->mass, p->fDensity, nSmooth))
                CkAbort("CORR_LIST_CHECK: fDensityQ or fBall changed after the drift");
            }
        bDrifted = 0;
        }
#endif
    // Returns whether the range holds a flagged particle.
    auto start = [&](int iFirst, int iLast) {
    bool bAny = false;
    for(int i = iFirst; i <= iLast; ++i) {
        GravityParticle *p = &myParticles[i];
        if(TYPETest(p, TYPE_GAS)) {
            p->fDensityQ() = p->fDensity;
            p->fBall = corrPartitionBall(p->mass, p->fDensity, nSmooth);
            if(p->rung >= activeRung) {
                TYPESet(p, TYPE_NbrOfACTIVE);
                bAny = true;
                }
            else {
                TYPEReset(p, TYPE_NbrOfACTIVE);
                if(dBallMaxFac > 0.0)
                    p->fBallMax() = p->fBall*dBallMaxFac;
                }
        }
    }
    return bAny;
    };
    // The flags changed outside a smooth: the buckets' types from the tree
    // build no longer bound them.
    bBucketTypes = false;
    if(bActivesOnly && bDrifted && bRungBounds) {
        bucketNbrFlagged.assign(numBuckets, 0);
        for(unsigned int j = 0; j < numBuckets; ++j) {
            GenericTreeNode *node = bucketList[j];
            if(node->nSPH == 0 || node->rungs < activeRung)
                continue;
            for(int i = node->firstParticle; i <= node->lastParticle; ++i) {
                GravityParticle *p = &myParticles[i];
                if(TYPETest(p, TYPE_GAS) && p->rung >= activeRung) {
                    TYPESet(p, TYPE_NbrOfACTIVE);
                    bucketNbrFlagged[j] = 1;
                    }
                }
            }
        bNbrFlagRecord = true;
        }
    else if(bActivesOnly && bRungBounds) {
        bucketNbrFlagged.assign(numBuckets, 0);
        for(unsigned int j = 0; j < numBuckets; ++j) {
            GenericTreeNode *node = bucketList[j];
            if(node->nSPH > 0
               && start(node->firstParticle, node->lastParticle))
                bucketNbrFlagged[j] = 1;
            }
        bNbrFlagRecord = true;
        }
    else {
        if(myNumParticles > 0)
            start(1, myNumParticles);
        bNbrFlagRecord = false;  // no record of the flags
        }
#endif
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
}

#ifdef CORRPARTITION_ENTROPY_CLEANING
// Contribute local sum of sErrPred and gas count for global mean (Gasoline pkd.c:7478-7490).
void TreePiece::entropyMeanContrib(const CkCallback& cb)
{
    double data[2] = {0.0, 0.0}; // [sum_sErrPred, count]
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i];
        if(TYPETest(p, TYPE_GAS)) {
            data[0] += p->sErrPred();
            data[1] += 1.0;
        }
    }
    contribute(2*sizeof(double), data, CkReduction::sum_double, cb);
}

// Subtract global entropy mean and clamp |sErr| <= log(1.5) (Gasoline pkd.c:7478-7490).
void TreePiece::applyEntropyMean(double mean, const CkCallback& cb)
{
    const double sErrMax = log(1.5);
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i];
        if(TYPETest(p, TYPE_GAS)) {
            p->sErrPred() -= mean;
            p->sErr()     -= mean;
            if(p->sErrPred() >  sErrMax) p->sErrPred() =  sErrMax;
            if(p->sErrPred() < -sErrMax) p->sErrPred() = -sErrMax;
            if(p->sErr()     >  sErrMax) p->sErr()     =  sErrMax;
            if(p->sErr()     < -sErrMax) p->sErr()     = -sErrMax;
        }
    }
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
}
#endif // CORRPARTITION_ENTROPY_CLEANING

#ifdef CORR_MARK_CHECK
#include <atomic>
/// Debug check of the marking without a density pass, in the gather
/// pressure pass: prints the first unmarked gas particles that an active's
/// ball holds (iDir 0) or whose fBallMax holds an active (iDir 1).
static void corrMarkMiss(int iDir, GravityParticle *p, GravityParticle *q,
                         double r2)
{
    static std::atomic<int> nMiss[2];
    if (nMiss[iDir]++ < 20)
        CkPrintf("CORR_MARK_CHECK %s: active %ld (rung %d, fBall %g) q %ld (rung %d, fBall %g, fBallMax %g) r %g\n",
                 iDir ? "inverse" : "gather", (long)p->iOrder, p->rung,
                 p->fBall, (long)q->iOrder, q->rung, q->fBall, q->fBallMax(),
                 sqrt(r2));
}
#endif

/*
 * Which smoothed particles build their own ISPH matrix and pre-force gradients.
 * With the one-sided (gather) kernel every sum is local to the centre, so every
 * centre of the smooth (TYPE_NbrOfACTIVE: the actives and their neighbours;
 * all gas with bAllGas) refreshes its own.  Inactive neighbours then enter the pressure pass (their
 * matrix in the force on an active q, their gradients in the reconstruction)
 * with current values rather than those of their last active step, as in
 * gasoline (ISPH && ONESIDED).
 */
#ifdef CORRPARTITION
/* K = h int |grad W| d^3r for a uniform distribution, with grad W =
 * DKERNEL(q^2) dx/(pi h^5) and support q = r/h <= 2: 4 int_0^2 q^3
 * |DKERNEL(q^2)| dq, the size h sum_b V_b |grad W_ab| of a consistent
 * particle's face operator (Simpson, once per kernel). */
static double faceKernelNorm(const SmoothKernel &kernel)
{
    const int n = 4000;
    const double dq = 2.0/n;
    double s = 0.0;
    for (int i = 0; i <= n; ++i) {
        const double q = i*dq;
        const double f = q*q*q*fabs(DKERNEL(q*q, kernel));
        s += f*((i == 0 || i == n) ? 1.0 : (i % 2 ? 4.0 : 2.0));
        }
    return 4.0*s*dq/3.0;
}
#endif

/* The size of a particle's face operator against uniform gas, F = f_a N~_a,
 * at least 1 (1 without CORRPARTITION), N~_a = h_a sum_b V^sigma_ba |G_ab|/K:
 * the faces A_ab = f_a V_a V^sigma_ba G_ab of a particle much denser than its
 * neighbours (ISPH matrix fallen back) are that much stronger, so its
 * explicit steps divide by it: the static cleaning's sub-step, and the
 * Courant length h_a/F. */
static inline double faceOpFac(GravityParticle *p)
{
#ifdef CORRPARTITION
    const double x = p->fDivvCGradH()*p->faceNorm();
    return (x > 1.0 && std::isfinite(x)) ? x : 1.0;
#else
    return 1.0;
#endif
}

static inline int ownsGradients(GravityParticle *p, int activeRung,
                                int bAllGas)
{
    return bAllGas ? TYPETest(p, TYPE_GAS) : TYPETest(p, TYPE_NbrOfACTIVE);
}

#ifdef ISPH
/*
 * Invert the second positional moment matrix (rxr dW) used to correct for linear gradients. Updates p->IgrD and p->IgrOD to host the inverted matrix components.
 * Falls back to the identity (uncorrected gradients) as gasoline's PreForceTerms does.
 */
static void invertISPHMatrix(GravityParticle *p)
{
    Vector3D<double> iD=0.0, iOD=0.0;
    Vector3D<double> B;

    double frobCond=0.0;
    double boundterm0  = 1.5;
    double boundterm_isph;
    InvertSymMatrix3x3( p->IgrD(),p->IgrOD(), iD, iOD, frobCond);
    B.x = p->IgD().x*iD.x+p->IgD().y*iOD.x+p->IgD().z*iOD.z;
    B.y = p->IgD().x*iOD.x+p->IgD().y*iD.y+p->IgD().z*iOD.y;
    B.z = p->IgD().x*iOD.z+p->IgD().y*iOD.y+p->IgD().z*iD.z;
    boundterm_isph = sqrt(dot(B,B)/invH2(p));
// If matrix is ill conditioned (3x3 matrix so minimum condition nr goes to = 3), we return to original gradients.
if(frobCond > 6.0 || frobCond < 0.0 || boundterm_isph > boundterm0){
        p->IgrD()=1.0;
        p->IgrOD()=0.0;
        }
else{
        p->IgrD()=iD;
        p->IgrOD()=iOD;
        }
}
#endif


/**
 * @brief Update the cooling rate (uDot)
 *
 * @param activeRung (minimum) rung being updated
 * @param duDelta    array of timesteps of length MAXRUNG+1
 * @param dStartTime array of start times of length MAXRUNG+1
 * @param bCool      Whether cooling is on
 * @param bUpdateState Whether the ionization factions need updating
 * @param bAll	     Do all rungs below activeRung
 * @param gammam1    Isentropic expansion factor/adiabatic index - 1.
 * @param dResolveJeans Fraction of Pressure to resolve Jeans mass (comoving)
 * @param cb	     Callback.
 */
#ifndef COOLING_NONE
/// @brief The end of coolParticle() after the integration of the (cold
/// phase) energy to E with the cooling state cp: uDot over the timestep
/// duDelta, and the cooling state when bUpdateState.
static inline void coolParticleEnd(GravityParticle *p, COOL *Cool,
                                   const COOLPARTICLE &cp, double E,
                                   double ExternalHeating, double dtUse,
                                   double duDelta, int bUpdateState)
{
		CkAssert(E > 0.0);
		if(dtUse > 0 || ExternalHeating*duDelta + p->u() < 0)
		    // linear interpolation over interval
		    p->uDot() = (E - p->u())/duDelta;
#ifdef SUPERBUBBLE
                // For a two phase particle, we can't let the cold
                // phase go to zero thermal energy since that will
                // drive the density to infinity to maintain pressure
                // equilibrium with the hot phase.
                if(p->massHot() > 0) {          // We have a two-phase particle
                    if(E < U_FLOOR(Cool))
                        // linear interpolation over interval
                        p->uDot() = (E - p->u())/duDelta;
                }
#endif
		if (bUpdateState) p->CoolParticle() = cp;
            CkAssert(isfinite(p->uDot()));
}

/// @brief Heating and cooling of one gas particle over its timestep: sets
/// uDot, and the cooling state when bUpdateState.  It uses only the
/// particle and the cooling tables, so any PE can compute it (CoolingMgr).
/// With gpu (bCool only) it stops before the integration of the (cold
/// phase) energy and stores its arguments in gpu: the GPU integrates them
/// and coolParticleEnd() finishes (CoolGpu).
static void coolParticle(GravityParticle *p, COOL *Cool, clDerivsData *CoolData,
                         const double *duDelta, const double *dStartTime,
                         int bCool, int bUpdateState, double gammam1,
                         double dResolveJeans
#ifdef CUDACOOL
                         , CoolGpuPart *gpu = NULL
#endif
                         )
{
    double dt; // time in seconds
    double fDensity;
    double E;
    double PoverRho;
    double PoverRhoGas;
    double PoverRhoJeans;
    double cGas;
    double ExternalHeating;

	    dt = CoolCodeTimeToSeconds(Cool, duDelta[p->rung] );
        fDensity = p->fDensity;
        if (bCool) {
             CoolCodePressureOnDensitySoundSpeed(Cool, &p->CoolParticle(),
                     p->uPred(), fDensity,
                     gammam1+1, gammam1, &PoverRhoGas,
                     &cGas);
        }
        else {
            PoverRhoGas = gammam1*p->uPred();
        }
#ifdef SUPERBUBBLE
        double frac = p->massHot()/p->mass;
        PoverRhoGas = gammam1*(p->uHotPred()*frac+p->uPred()*(1-frac));
#endif
        PoverRhoJeans = PoverRhoFloorJeans(dResolveJeans, p);
        PoverRho = PoverRhoGas;
        if(PoverRho < PoverRhoJeans) PoverRho = PoverRhoJeans;
        double duDotPdV = p->uDotPdV();
        if(PoverRho != 0.0)
            duDotPdV *= (PoverRhoGas/PoverRho);  // scale out Jeans
                                                 // Pressure Floor
        ExternalHeating = duDotPdV + p->uDotAV() + p->uDotDiff() + p->fESNrate();
	    if ( bCool ) {
		COOLPARTICLE cp = p->CoolParticle();
		double r[3];  // For conversion to C
		p->position.array_form(r);
        CkAssert(p->u() < LIGHTSPEED*LIGHTSPEED/Cool->dErgPerGmUnit);
        CkAssert(p->uPred() < LIGHTSPEED*LIGHTSPEED/Cool->dErgPerGmUnit);
        /* The gas needs a minimum energy to prevent the
         * inferred density to become very large */
        if(p->u() < U_FLOOR(Cool))
            p->u() = U_FLOOR(Cool);
#ifdef SUPERBUBBLE
#ifdef COOLING_MOLECULARH
        double columnLHot = 0;
#endif
        double fDensityHot;
        double uMean = frac*p->uHot()+(1-frac)*p->u();
        CkAssert(uMean > 0.0);
        CkAssert(p->uHotPred() < LIGHTSPEED*LIGHTSPEED/Cool->dErgPerGmUnit);
        CkAssert(p->uHot() < LIGHTSPEED*LIGHTSPEED/Cool->dErgPerGmUnit);
        /*
         * If we have mass in the hot phase, we need to cool it appropriately.
         */
        if (p->massHot() > 0) {
            ExternalHeating = (duDotPdV + p->uDotAV() + p->uDotDiff())*p->uHot()/uMean + p->fESNrate();
            if (p->uHot() > 0) {
                /* The hot phase needs a minimum energy to prevent the
                 * inferred density to become very large */
                if(p->uHot() < U_FLOOR(Cool))
                    p->uHot() = U_FLOOR(Cool);
                E = p->uHot();
                fDensityHot = p->fDensity*(p->uHot()*frac+p->u()*(1-frac))/p->uHot();
                cp = p->CoolParticleHot();
#ifdef COOLING_MOLECULARH
                // Assume the cold phase is a shell surrounding the hot phase,
                // which is a sphere
                columnLHot =  pow((p->massHot()/fDensityHot)*(p->fDensity/p->mass), 1./3.)*(0.5*p->fBall);
#ifdef COOLDEBUG
                Cool->iOrder = p->iOrder; /*For debugging purposes */
#endif
                if (isnan(fDensityHot)) 
                    CkPrintf("fDensityHot is NaN in updateuDot! iOrder: %lld uHot: %g u: %g mass: %g hotmass: %g fdensity: %g fdensityHot: %g\n",
                             p->iOrder, p->uHot(), p->u(), p->mass, p->massHot(), p->fDensity, fDensityHot);
                CkAssert(fDensityHot < 1e100);
                CoolIntegrateEnergyCode(Cool, CoolData, &cp, &E,
                            ExternalHeating, fDensityHot,
                            p->fMetals(), r, dt, columnLHot);
#else /*COOLING_MOLECULARH*/
                CoolIntegrateEnergyCode(Cool, CoolData, &cp, &E, ExternalHeating, fDensityHot,
                        p->fMetals(), r, dt);
#endif
                assert(E > 0.0);
                p->uHotDot() = (E- p->uHot())/duDelta[p->rung];
                if(bUpdateState) p->CoolParticleHot() = cp;
            }
            else if(p->cpHotInit() == 0) {
                /* If we just got feedback, only set up the uDot */
                /* If cpHotInit is still 1 at this point, we have recently
                 * gotten feedback, but the particle (presumably on a long
                 * timestep has yet to do a updateuDot() with it.  Leave
                 * uDotHot() at its current value in that case. */
                p->uHotDot() = ExternalHeating;
                p->cpHotInit() = 1;
                CkAssert(ExternalHeating >= 0.0);
            }
            ExternalHeating = (duDotPdV + p->uDotAV() + p->uDotDiff())*p->u()/uMean;
        }
        else { /* We have a single phase particle, treat it normally*/
            p->uHotDot() = 0;
            ExternalHeating =  duDotPdV + p->uDotAV() + p->uDotDiff() + p->fESNrate();
        }
        CkAssert(p->u() > 0.0);
        // Thermal pressure only: the Jeans floor is not a compression of the gas
        fDensity = p->fDensity*PoverRhoGas/(gammam1*p->uPred());
#ifdef DENSITYU
        // the energy-weighted density where it is lower (gasoline's DENSITYU)
        if (p->fDensityU() < p->fDensity) fDensity = p->fDensityU()*PoverRhoGas/(gammam1*p->uPred());
#endif
        if(fDensity == 0.0) fDensity = p->fDensity;
        CkAssert(fDensity > 0);
        cp = p->CoolParticle();
#endif
		E = p->u();
#ifdef COOLING_BOLEY
		cp.mrho = pow(p->mass/p->fDensity, 1./3.);
#endif
		double dtUse = dt;
		
		if(dStartTime[p->rung] + 0.5*duDelta[p->rung]
		   < p->fTimeCoolIsOffUntil()) {
		    /* This flags cooling shutoff (e.g., from SNe) to
		       the cooling functions. */
		    dtUse = -dt;
		    p->uDot() = ExternalHeating;
		    }

#ifdef COOLING_MOLECULARH
		/*		cp.dLymanWerner = 52.0; for testing CC */
		double columnL = sqrt(0.25)*p->fBall;

#ifdef SHIELDSF 
      /*Jeans Approx used for column length */
        
        // column length is much easier calculated in code units.
        // Calculated with equation 3 of Byrne et al. 2019
        // doi:10.3847/1538-4357/aaf9aa
        columnL = sqrt(15*PoverRhoGas/(4*M_PI*p->fDensity));
        double temp = CoolCodeEnergyToTemperature(Cool, &cp, E, p->fMetals());
        if (temp > Cool->dMaxTShield) columnL *= sqrt(Cool->dMaxTShield/temp); // scale PoverRho2 to temp ceiling.
#elif defined(SUPERBUBBLE)
        // Assume the cold phase is a shell surrounding the hot phase,
        // which is a sphere
        assert(columnL >= columnLHot);
        columnL = columnL - columnLHot;
#endif

#ifdef COOLDEBUG
		Cool->iOrder = p->iOrder; /*For debugging purposes */
#endif
                if (isnan(fDensity))
                    CkPrintf("fDensity is NaN in updateuDot! iOrder: %lld u: %g mass: %g fdensity: %g\n",
                             p->iOrder, p->u(), p->mass, p->fDensity);
                CkAssert(fDensity < 1e100);
#endif /*COOLING_MOLECULARH*/
#ifdef CUDACOOL
		if(gpu != NULL) {
		    gpu->cp = cp;
		    gpu->E = E;
		    gpu->ExternalHeating = ExternalHeating;
		    gpu->rho = fDensity;
		    gpu->ZMetal = p->fMetals();
		    gpu->dt = dtUse;
#ifdef COOLING_MOLECULARH
		    gpu->columnL = columnL;
#endif
		    return;
		    }
#endif
#ifdef COOLING_MOLECULARH
		CoolIntegrateEnergyCode(Cool, CoolData, &cp, &E,
					ExternalHeating, fDensity,
					p->fMetals(), r, dtUse, columnL);
#else /*COOLING_MOLECULARH*/
		CoolIntegrateEnergyCode(Cool, CoolData, &cp, &E,
					ExternalHeating, fDensity,
					p->fMetals(), r, dtUse);
#endif /*COOLING_MOLECULARH*/
		coolParticleEnd(p, Cool, cp, E, ExternalHeating, dtUse,
				duDelta[p->rung], bUpdateState);
		}
	    else { 
		p->uDot() = ExternalHeating;
            CkAssert(isfinite(p->uDot()));
		}
}

/// A piece's cooling shared among the PEs of its process (CkLoop)
struct CoolLoopData {
    GravityParticle *particles;
    const int *iPart;           ///< particles to update
    COOL *Cool;
    const double *duDelta;
    const double *dStartTime;
    int bCool;
    int bUpdateState;
    double gammam1;
    double dResolveJeans;
};

/// CkLoop chunk: particles iPart[start..end], with the integrator of the PE
/// that runs the chunk.  The result is the chunk's wall time.
static void coolCkLoopChunk(int start, int end, void *result, int pnum,
                            void *param)
{
    CoolLoopData *d = (CoolLoopData *)param;
    double tStart = CkWallTimer();
    clDerivsData *CoolData = coolMgrProxy.ckLocalBranch()->coolData(d->Cool);
    for(int i = start; i <= end; i++)
        coolParticle(&d->particles[d->iPart[i]], d->Cool, CoolData,
                     d->duDelta, d->dStartTime, d->bCool, d->bUpdateState,
                     d->gammam1, d->dResolveJeans);
    *(double *)result = CkWallTimer() - tStart;
}

#ifdef CUDACOOL
/// @brief This PE has set the particles in s up: launch the batch when it
/// is full, else once this PE has no other work.  done then finishes them.
void CoolingMgr::gpuFilled(const CoolGpu::Slots &s, std::function<void()> &&done)
{
    DataManager *dm = dMProxy.ckLocalBranch();
    dm->coolGpu.filled(s, CkMyPe(), std::move(done));
    dm->coolGpu.launch(false, dm->Cool, coolData(dm->Cool)->IntegratorContext,
                       CkMyPe(), CkCallback(CkIndex_CoolingMgr::gpuDone(),
                                            thisProxy[CkMyPe()]));
    if(!bGpuLaunch) {
        bGpuLaunch = true;
        CkEntryOptions opts;
        opts.setPriority(INT_MAX);
        thisProxy[CkMyPe()].gpuLaunch(&opts);
        }
}

/// @brief This PE has no other work: launch the particles that wait, if the
/// GPU is free
void CoolingMgr::gpuLaunch()
{
    bGpuLaunch = false;
    DataManager *dm = dMProxy.ckLocalBranch();
    dm->coolGpu.launch(true, dm->Cool, coolData(dm->Cool)->IntegratorContext,
                       CkMyPe(), CkCallback(CkIndex_CoolingMgr::gpuDone(),
                                            thisProxy[CkMyPe()]));
}

/// @brief A batch that this PE has launched is done: the PEs with particles
/// in it finish them, and the particles that came since can go
void CoolingMgr::gpuDone()
{
    DataManager *dm = dMProxy.ckLocalBranch();
    std::vector<int> pes;
    const int iBatch = dm->coolGpu.completed(CkMyPe(), pes);
    if(iBatch < 0) {  // called before the stream reports its end: ask again
        thisProxy[CkMyPe()].gpuDone();
        return;
        }
    gpuLaunch();
    for(int iPe : pes)
        thisProxy[iPe].gpuFinish(iBatch);
}

/// @brief Finish this PE's particles of a batch
void CoolingMgr::gpuFinish(int iBatch)
{
    dMProxy.ckLocalBranch()->coolGpu.finish(iBatch, CkMyPe());
}
#endif
#endif

void TreePiece::updateuDot(int activeRung,
			   double duDelta[MAXRUNG+1], // timesteps
			   double dStartTime[MAXRUNG+1],
			   int iCoolGen, // generation of the cooling time
			   double dCoolZ, // redshift of the cooling time
			   double dCoolTime, // cooling time
			   int bCool, // select equation of state
			   int bUpdateState, // update ionization fractions
			   int bAll, // update all rungs below activeRung
                           double gammam1, // adiabatic index gamma - 1.
                           double dResolveJeans, // Jeans Pressure floor constant
			   int bCkLoop, // share among the PEs of the process
			   int iListRung, // >= 0: list the gas on rungs >= iListRung
			   double dBallMaxFac, // > 0: first do ballMax(); < 0:
						// only for the gas whose fBall
						// changed (ballMaxChanged())
			   const CkCallback& cb)
{
    if(dBallMaxFac > 0.0)
        ballMaxParticles(dBallMaxFac);
    else if(dBallMaxFac < 0.0)
        ballMaxChanged(-dBallMaxFac, activeRung);
    if(iListRung < 0)
        uDotCandRung = -1;
#ifndef COOLING_NONE
    dm->coolingSetTimeGen(iCoolGen, dCoolZ, dCoolTime);
#endif
    auto rest = [this, cb]() {
        // Use shadow array to avoid reduction conflict
        smoothProxy[thisIndex].ckLocal()->contribute(cb);
        };
    if(updateuDotParticles(activeRung, duDelta, dStartTime, bCool, bUpdateState,
                           bAll, gammam1, dResolveJeans, bCkLoop, iListRung,
                           rest))
        rest();
    }

/// @brief The particle loop of updateuDot(), on the PEs of the process
/// (bCkLoop) or on this PE.  The caller has set the cooling time.
/// iListRung >= 0: first list the gas on rungs >= iListRung (uDotCand),
/// from the ranges that may hold it.  The loop runs over that list when
/// it holds all the gas on activeRung and above, else over all particles.
/// Returns true when done; false when the GPU integrates the cooling
/// (CUDACOOL): rest then runs when it is done.
bool TreePiece::updateuDotParticles(int activeRung,
                                    const double duDelta[MAXRUNG+1],
                                    const double dStartTime[MAXRUNG+1],
                                    int bCool, int bUpdateState, int bAll,
                                    double gammam1, double dResolveJeans,
                                    int bCkLoop, int iListRung,
                                    const std::function<void()> &rest)
{
#ifndef COOLING_NONE
    if(iListRung >= 0) {
        uDotCand.clear();
        forRungRanges(iListRung, [&](int iFirst, int iLast, GenericTreeNode *) {
            for(int i = iFirst; i <= iLast; ++i) {
                GravityParticle *p = &myParticles[i];
                if(TYPETest(p, TYPE_GAS) && p->rung >= iListRung)
                    uDotCand.push_back(i);
                }
            });
        uDotCandRung = iListRung;
        }
    const bool bList = (uDotCandRung >= 0 && uDotCandRung <= activeRung);
    // Calls f(i) for the particles that may be updated: the listed gas,
    // else the ranges that may hold particles on activeRung or above.
    auto forCandidates = [&](auto f) {
        if(bList) {
            for(size_t j = 0; j < uDotCand.size(); ++j)
                f(uDotCand[j]);
            return;
            }
        forRungRanges(activeRung, [&](int iFirst, int iLast, GenericTreeNode *) {
            for(int i = iFirst; i <= iLast; ++i)
                f(i);
            });
        };
    // Lists the particles to update in iPart
    auto listGas = [&](std::vector<int> &iPart) {
        forCandidates([&](int i) {
            GravityParticle *p = &myParticles[i];
            if (TYPETest(p, TYPE_GAS)
                && (p->rung == activeRung || (bAll && p->rung >= activeRung)))
                iPart.push_back(i);
            });
        };
#ifdef CUDACOOL
    // The particles to cool of a piece with at least nGpuGasMinParts of
    // them go into the GPU batches of the process, as far as there is room.
    // When the batches are done, they are finished and rest runs.
    if(bCool) {
        std::vector<int> iPart;
        listGas(iPart);
        if((int)iPart.size() >= nGpuGasMinParts) {
            CoolingMgr *mgr = coolMgrProxy.ckLocalBranch();
            clDerivsData *cd = mgr->coolData(dm->Cool);
            std::array<double, MAXRUNG+1> dtRung;
            std::copy(duDelta, duDelta + MAXRUNG + 1, dtRung.begin());
            auto nLeft = std::make_shared<int>(0);  // batches to finish
            size_t iNext = 0;
            while(iNext < iPart.size()) {
                const CoolGpu::Slots s
                    = dm->coolGpu.reserve(iPart.size() - iNext);
                if(s.iBatch < 0)
                    break;
                std::vector<int> iSeg(iPart.begin() + iNext,
                                      iPart.begin() + iNext + s.n);
                iNext += s.n;
                for(int i = 0; i < s.n; i++)
                    coolParticle(&myParticles[iSeg[i]], dm->Cool, cd, duDelta,
                                 dStartTime, bCool, bUpdateState, gammam1,
                                 dResolveJeans, &s.parts[i]);
                ++*nLeft;
                // The load balancer gets the CPU time of the finish and rest
                mgr->gpuFilled(s, [this, s, iSeg = std::move(iSeg), dtRung,
                                   bUpdateState, nLeft, rest]() {
                    double tStart = CkWallTimer();
                    clDerivsData *cd
                        = coolMgrProxy.ckLocalBranch()->coolData(dm->Cool);
                    for(int i = 0; i < s.n; i++) {
                        GravityParticle *p = &myParticles[iSeg[i]];
                        CoolGpuPart &c = s.parts[i];
                        if(c.rho < 0.0) {       // too many steps for the GPU
                            double r[3];
                            p->position.array_form(r);
                            CoolIntegrateEnergyCode(dm->Cool, cd, &c.cp, &c.E,
                                                    c.ExternalHeating, -c.rho,
                                                    c.ZMetal, r, c.dt
#ifdef COOLING_MOLECULARH
                                                    , c.columnL
#endif
                                                    );
                            }
                        coolParticleEnd(p, dm->Cool, c.cp, c.E,
                                        c.ExternalHeating, c.dt,
                                        dtRung[p->rung], bUpdateState);
                        }
                    if(--*nLeft == 0)
                        rest();
                    setObjTime(getObjTime() + CkWallTimer() - tStart);
                    });
                }
            for(; iNext < iPart.size(); iNext++)
                coolParticle(&myParticles[iPart[iNext]], dm->Cool, cd, duDelta,
                             dStartTime, bCool, bUpdateState, gammam1,
                             dResolveJeans);
            return *nLeft == 0;
            }
        }
#endif
    // When few pieces cool, their PEs work while the others wait at the
    // barrier: share the piece's particles among the idle PEs of the
    // process.  Each particle is independent, so the result is the same.
    if(bCkLoop && bUseCkLoopPar && otherIdlePesAvail()) {
        std::vector<int> iPart;
        listGas(iPart);
        // Two chunks per PE (the CkLoop library takes at most 64), at
        // least two particles each
        const int nChunk = std::min(std::min(2*CkMyNodeSize(), 64),
                                    (int)iPart.size()/2);
        if(nChunk >= 2) {
            CoolLoopData d = {myParticles, iPart.data(), dm->Cool, duDelta,
                              dStartTime, bCool, bUpdateState, gammam1,
                              dResolveJeans};
            // The load balancer gets the CPU time of all chunks
            double timeBefore = getObjTime();
            double timeLoop;
            LBTurnInstrumentOff();
            CkLoop_Parallelize(coolCkLoopChunk, 1, &d, nChunk, 0,
                               (int)iPart.size() - 1, 1, &timeLoop,
                               CKLOOP_DOUBLE_SUM);
            setObjTime(timeBefore + timeLoop);
            LBTurnInstrumentOn();
            return true;
            }
        }
    forCandidates([&](int i) {
	GravityParticle *p = &myParticles[i];
	if (TYPETest(p, TYPE_GAS)
	    && (p->rung == activeRung || (bAll && p->rung >= activeRung))) {
            coolParticle(p, dm->Cool, CoolData, duDelta, dStartTime, bCool,
                         bUpdateState, gammam1, dResolveJeans);
	    }
        });
#endif
    return true;
    }

/* Set a maximum ball for inverse Nearest Neighbor searching */
void TreePiece::ballMax(int activeRung, double dhFac, const CkCallback& cb)
{
    ballMaxParticles(dhFac);
    // Use shadow array to avoid reduction conflict
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
    }

/// @brief ballMaxParticles() after density passes on the actives only
/// (Main::doSph() fast gas): those passes set fBall of the active gas and
/// of the flagged inactive neighbours (TYPE_NbrOfACTIVE), and every other
/// gas particle keeps fBallMax = fBall*dhFac from before.  The buckets
/// that may hold them are those that reach iActiveRung and those of the
/// flag record (bucketNbrFlagged, made by the neighbour density pass);
/// without valid rung bounds and record, all gas.
void TreePiece::ballMaxChanged(double dhFac, int iActiveRung)
{
    if(!(bRungBounds && bNbrFlagRecord) || myNumParticles == 0) {
        ballMaxParticles(dhFac);
        return;
        }
    for(unsigned int j = 0; j < numBuckets; ++j) {
        GenericTreeNode *node = bucketList[j];
#if defined(CORR_LIST_CHECK) && defined(CORR_NO_DENSITY_PASS)
        for(int i = node->firstParticle; i <= node->lastParticle; ++i) {
            GravityParticle *p = &myParticles[i];
            if(TYPETest(p, TYPE_GAS) && p->rung < iActiveRung
               && !TYPETest(p, TYPE_NbrOfACTIVE)
               && p->fBallMax() != p->fBall*dhFac)
                CkAbort("CORR_LIST_CHECK: fBallMax of gas outside the actives is not fBall*dhFac");
            }
#endif
        if(node->nSPH == 0
           || (!bucketNbrFlagged[j] && node->rungs < iActiveRung))
            continue;
        for(int i = node->firstParticle; i <= node->lastParticle; ++i) {
            GravityParticle *p = &myParticles[i];
            if(TYPETest(p, TYPE_GAS) && (p->rung >= iActiveRung
                                         || TYPETest(p, TYPE_NbrOfACTIVE)))
                p->fBallMax() = p->fBall*dhFac;
            }
        }
    }

void TreePiece::ballMaxParticles(double dhFac)
{
    forGasRanges([&](int iFirst, int iLast, GenericTreeNode *) {
    for(int i = iFirst; i <= iLast; ++i) {
	if (TYPETest(&myParticles[i], TYPE_GAS)) {
	    myParticles[i].fBallMax() = myParticles[i].fBall*dhFac;
	    }
	}
    });
    }
    
int DenDvDxSmoothParams::isSmoothActive(GravityParticle *p) 
{
    if(bActiveOnly && p->rung < activeRung)
	return 0;		// not active

    return (TYPETest(p, iType));
    }

// Non-active neighbors of Actives
int DenDvDxNeighborSmParams::isSmoothActive(GravityParticle *p) 
{
    if(p->rung < activeRung && TYPETest(p, iType)
       && TYPETest(p, TYPE_NbrOfACTIVE))
	return 1;

    return 0;
    }

// Only do actives

int MarkSmoothParams::isSmoothActive(GravityParticle *p) 
{
    if(p->rung < activeRung)
	return 0;		// not active

    return (TYPETest(p, iType));
    }

/// A remote neighbor particle is active.  Shared walks of other ranks may
/// flag p1 in place at the same time, so the flags are set atomically.
void MarkSmoothParams::combSmoothCache(GravityParticle *p1,
                                       ExternalSmoothParticle *p2)
{
    TYPESetAtomic(p1, p2->iType);
}

#ifdef DTADJUST
int DtLimitSmoothParams::isSmoothActive(GravityParticle *p)
{
    if(p->rung < activeRung)
	return 0;		// not active

    return (TYPETest(p, iType));
    }

void DtLimitSmoothParams::initSmoothParticle(GravityParticle *p)
{
    p->dtNew() = FLT_MAX;
    }

void DtLimitSmoothParams::initSmoothCache(GravityParticle *p)
{
    p->dtNew() = FLT_MAX;
    }

void DtLimitSmoothParams::combSmoothCache(GravityParticle *p1,
                                          ExternalSmoothParticle *p2)
{
    if(p2->dtNew < p1->dtNew()) p1->dtNew() = p2->dtNew;
    }

/// The pressure loop's limiter, against the neighbours' steps from before
/// this sweep, so each sweep moves the limit one neighbour shell out.
void DtLimitSmoothParams::fcnSmooth(GravityParticle *p, int nSmooth,
                                    pqSmoothNode *nList)
{
    for(int i = 0; i < nSmooth; ++i) {
        GravityParticle *q = nList[i].p;
        if(4*q->dt < p->dtNew()) p->dtNew() = 4*q->dt;
        if(4*p->dt < q->dtNew()) q->dtNew() = 4*p->dt;
        }
    }

void DtLimitSmoothParams::postTreeParticle(GravityParticle *p)
{
    if(!TYPETest(p, iType))
        return;
    if(p->dtNew() < p->dt) {
        p->dt = p->dtNew();
        int iNewRung = DtToRung(dDelta, p->dt);
        if(iNewRung > p->rung) p->rung = iNewRung;
        }
    p->dtNew() = FLT_MAX;
    }
#endif

void DenDvDxSmoothParams::initSmoothParticle(GravityParticle *p)
{
    TYPEReset(p, TYPE_NbrOfACTIVE);
#ifdef CORRPARTITION
    initQterm(p);
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
    if (p->rung >= activeRung) p->uErrC() = 0.0;
#endif
    }

void DenDvDxSmoothParams::initTreeParticle(GravityParticle *p)
{
    TYPEReset(p, TYPE_NbrOfACTIVE);
    }


void DenDvDxSmoothParams::postTreeParticle(GravityParticle *p)
{
#ifdef CORRPARTITION
    if (isSmoothActive(p)) applyQterm(p);
#endif
#ifdef CULLENALPHA
    if(p->isGas())
	p->dvds_old() = p->dvdsOnSFull();
#endif
}

/// Also for DenDvDxNeighborSmParams::postTreeParticle(), which has the same
/// parts.
int DenDvDxSmoothParams::bPostTreeNoop()
{
#if defined(CORRPARTITION) || defined(CULLENALPHA)
    return 0;
#else
    return 1;
#endif
}


void DenDvDxSmoothParams::initSmoothCache(GravityParticle *p)
{
#ifdef CORRPARTITION_ENTROPY_CLEANING
	if (p->rung >= activeRung) p->uErrC() = 0.0;
#endif
	}

void DenDvDxSmoothParams::combSmoothCache(GravityParticle *p1,
					  ExternalSmoothParticle *p2)
{
	TYPESetAtomic(p1, p2->iType);  // shared walks may flag p1 meanwhile
#ifdef CORRPARTITION_ENTROPY_CLEANING
	if (p1->rung >= activeRung) atomicAdd(p1->uErrC(), p2->uErrC);
#endif
	}

/* Gather only version */
/// f(nn[l]) in lane l of T; the lanes from n on repeat nn[n - 1].
template <class T, class F>
static inline __attribute__((always_inline)) T
nnLanes(const pqSmoothNode *nn, int n, F f)
{
    return laneGen<T>([&](int l) { return f(nn[l < n ? l : n - 1]); });
}
/// The same for a vector f.
template <class T, class F>
static inline __attribute__((always_inline)) Vector3D<T>
nnLanes3(const pqSmoothNode *nn, int n, F f)
{
    return Vector3D<T>(laneGen<T>([&](int l) { return f(nn[l < n ? l : n - 1]).x; }),
                       laneGen<T>([&](int l) { return f(nn[l < n ? l : n - 1]).y; }),
                       laneGen<T>([&](int l) { return f(nn[l < n ? l : n - 1]).z; }));
}
/// The masses of nn[0..n-1] in the lanes of T, 0 in the lanes from n on.
template <class T>
static inline __attribute__((always_inline)) T
nnMassLanes(const pqSmoothNode *nn, int n)
{
    return laneGen<T>([&](int l) { return l < n ? double(nn[l].p->mass) : 0.0; });
}

/// Flattened for the SIMD lanes (see pressureOwnFaces).
__attribute__((flatten)) void
DenDvDxSmoothParams::fcnSmooth(GravityParticle *p, int nSmooth,
				    pqSmoothNode *nnList)
{
  double ih2,ih,fDensity,fNorm,fNorm1,vFac;
	double dvxdx, dvxdy, dvxdz, dvydx, dvydy, dvydz, dvzdx, dvzdy, dvzdz;
	double trace,grx,gry,grz,drs;
#ifdef CORRPARTITION
CorrPartition cpa;
#endif
#ifdef CULLENALPHA
	double R_CD, R_CDN;     ///< R in CD limiter, and
                                ///  normalization for R.
	double maxVSignal;      ///< Maximum signal velocity
        R_CD = 0.0; R_CDN = 0;  maxVSignal = 0.0;
#endif
        double divvnorm = 0.0;
	GravityParticle *q;
	int i;
	unsigned int qiActive;
	int nSmoothNew;
        ih2 = invH2(p);
        ih = sqrt(ih2);
	vFac = 1./(a*a); /* converts v to xdot */
	fNorm = M_1_PI*ih2*ih;
	fDensity = 0.0;
	dvxdx = 0; dvxdy = 0; dvxdz= 0;
	dvydx = 0; dvydy = 0; dvydz= 0;
	dvzdx = 0; dvzdy = 0; dvzdz= 0;
	grx = 0; gry = 0; grz= 0;

	qiActive = 0;
	{
	const bool bPActive = p->rung >= activeRung;
	for (i=0;i<nSmooth;++i) {
		if(nnList[i].fKey*ih2>=(2.0*2.0)){continue;}
		q = nnList[i].p;
                CkMustAssert(!(q == NULL), "NULL neighbor in DenDvDxSmooth");
		if (bPActive)
		    TYPESetAtomic(q,TYPE_NbrOfACTIVE); /* important for SPH */
		if(q->rung >= activeRung)
		    qiActive = 1;
#ifdef CORRPARTITION_ENTROPY_CLEANING
		// Accumulate uErrC cap for entropy annihiliation algorithm
		// (gasoline DenDVDX); used by PreForceGradientsParams.  Atomic:
		// shared walks of other ranks may add to p and q as well.
		if (bPActive && q->rung >= activeRung) {
		    double uErrPredq = q->uPred() * (exp(-q->dsErr()) - 1.0);
		    double uErrPredp = p->uPred() * (exp(-p->dsErr()) - 1.0);
		    int worse_p = fabs(p->sErrPred()) > fabs(p->sErrPred()-p->dsErr()); //If the Qcorrection acted to improve the aggregated entropy error do not correct the change
		    int worse_q = fabs(q->sErrPred()) > fabs(q->sErrPred()-q->dsErr());
		    if(uErrPredp*uErrPredq < 0 && worse_p && worse_q){
			atomicAdd(p->uErrC(), fabs(uErrPredq));
			atomicAdd(q->uErrC(), fabs(uErrPredp));
		    }
		}
#endif
		}
	/* The sums on SIMD lanes; a neighbour beyond 2h has zero weight. */
	SimdDouble sDensity = 0.0, sDivvNorm = 0.0;
	Vector3D<SimdDouble> sdvx, sdvy, sdvz;  // sums of dvx dx rs1 etc.
#ifdef CORRPARTITION
	CorrPartitionLanes<SimdDouble> scpa;
#endif
#ifdef CULLENALPHA
	SimdDouble sR_CD = 0.0, sR_CDN = 0.0, sVSignal = 0.0;
	Vector3D<SimdDouble> sgr;  // grx, gry, grz
#ifdef MHD
	const Vector3D<double> pB = p->BPred();
	const double pB2 = dot(pB, pB);
#endif
#endif
	const Vector3D<SimdDouble> vP(p->vPred());
	for (int j = 0; j < nSmooth; j += simdDoubleWidth) {
		const pqSmoothNode *nn = nnList + j;
		const int n = nSmooth - j;
		const SimdDouble r2v = nnLanes<SimdDouble>(nn, n,
		    [](const pqSmoothNode &m) { return m.fKey; })*ih2;
		const SimdDouble mass = select(r2v < 2.0*2.0,
		    nnMassLanes<SimdDouble>(nn, n), SimdDouble(0.0));
		const SimdDouble rsv = KERNEL(r2v, kernel);
		SimdDouble rs1v = DKERNEL(r2v, kernel);
		sDensity += rsv*mass;
		const Vector3D<SimdDouble> d = nnLanes3<SimdDouble>(nn, n,
		    [](const pqSmoothNode &m) { return m.dx; }); /* NB: dx = px - qx */
#ifdef CORRPARTITION
		scpa.accum(mass, nnLanes<SimdDouble>(nn, n,
		    [](const pqSmoothNode &m) { return m.p->fDensityQ(); }),
		    p->fDensityQ(), rsv*fNorm, d.x*ih, d.y*ih, d.z*ih, sigma, sigmaLim);
#endif
		rs1v *= mass;
		const Vector3D<SimdDouble> dv = (nnLanes3<SimdDouble>(nn, n,
		    [](const pqSmoothNode &m) { return m.p->vPred(); }) - vP)*SimdDouble(vFac);
		sdvx += Vector3D<SimdDouble>(dv.x*d.x*rs1v, dv.x*d.y*rs1v, dv.x*d.z*rs1v);
		sdvy += Vector3D<SimdDouble>(dv.y*d.x*rs1v, dv.y*d.y*rs1v, dv.y*d.z*rs1v);
		sdvz += Vector3D<SimdDouble>(dv.z*d.x*rs1v, dv.z*d.y*rs1v, dv.z*d.z*rs1v);
		sDivvNorm += (d.x*d.x+d.y*d.y+d.z*d.z)*rs1v;
#ifdef CULLENALPHA
#ifdef MHD
		{
		const Vector3D<SimdDouble> qB = nnLanes3<SimdDouble>(nn, n,
		    [](const pqSmoothNode &m) { return m.p->BPred(); });
		const SimdDouble rhoq = nnLanes<SimdDouble>(nn, n,
		    [](const pqSmoothNode &m) { return m.p->fDensity; });
		const SimdDouble qB2 = dot(qB, qB);
		const SimdDouble Bdotdrp = pB.x*d.x + pB.y*d.y + pB.z*d.z;
		const Vector3D<SimdDouble> dB = qB - Vector3D<SimdDouble>(pB);
		/* magnetic pressure estimate (Pmag) using old fdens */
		sgr.x += (qB2-pB2)*0.5*d.x*rs1v/rhoq;
		sgr.y += (qB2-pB2)*0.5*d.y*rs1v/rhoq;
		sgr.z += (qB2-pB2)*0.5*d.z*rs1v/rhoq;
		/* magnetic tension estimate (Ften) old fdens  */
		sgr.x += -dB.x*Bdotdrp*rs1v/rhoq;
		sgr.y += -dB.y*Bdotdrp*rs1v/rhoq;
		sgr.z += -dB.z*Bdotdrp*rs1v/rhoq;
		}
#endif
		/* Grad P estimate */
		{
		const SimdDouble uq = nnLanes<SimdDouble>(nn, n,
		    [](const pqSmoothNode &m) { return m.p->uPred(); });
		sgr.x += uq*d.x*rs1v;
		sgr.y += uq*d.y*rs1v;
		sgr.z += uq*d.z*rs1v;
		}
		// Special weighting function to reduce noise in R
		// calculation.  See discussion after eq. 29 in
		// Wadsley et al 2017.
		const SimdDouble R_wt = (1.0 - r2v*r2v*0.0625)*mass;
		sR_CD += nnLanes<SimdDouble>(nn, n,
		    [](const pqSmoothNode &m) { return m.p->dvds_old(); })*R_wt;
		sR_CDN += R_wt;
		// Convention here dv = vq - vp, dx = xp - xq so
		// dvdotdr = -dv.dx (vFac already in there)
		const SimdDouble fDist2 = nnLanes<SimdDouble>(nn, n,
		    [](const pqSmoothNode &m) { return m.fKey; });
		const SimdDouble dvdotdr = -(dv.x*d.x + dv.y*d.y + dv.z*d.z) + fDist2*H;
		const SimdDouble cavg = (p->c() + nnLanes<SimdDouble>(nn, n,
		    [](const pqSmoothNode &m) { return m.p->c(); }))*0.5;
		const auto bConv = dvdotdr < 0.0;
		const SimdDouble vSig = cavg - select(bConv,
		    SimdDouble(dvdotdr/sqrt(select(bConv, fDist2, SimdDouble(1.0)))),
		    SimdDouble(0.0));
		sVSignal = select(r2v < 2.0*2.0 && vSig > sVSignal, vSig, sVSignal);
#endif
		}
	fDensity = laneSum(sDensity);
	dvxdx = laneSum(sdvx.x); dvxdy = laneSum(sdvx.y); dvxdz = laneSum(sdvx.z);
	dvydx = laneSum(sdvy.x); dvydy = laneSum(sdvy.y); dvydz = laneSum(sdvy.z);
	dvzdx = laneSum(sdvz.x); dvzdy = laneSum(sdvz.y); dvzdz = laneSum(sdvz.z);
	divvnorm = laneSum(sDivvNorm);
#ifdef CORRPARTITION
	scpa.addTo(cpa);
#endif
#ifdef CULLENALPHA
	R_CD = laneSum(sR_CD);
	R_CDN = laneSum(sR_CDN);
	for (int l = 0; l < simdDoubleWidth; ++l)
	    if (laneAt(sVSignal, l) > maxVSignal) maxVSignal = laneAt(sVSignal, l);
	grx = laneSum(sgr.x); gry = laneSum(sgr.y); grz = laneSum(sgr.z);
#endif
	}

        if (qiActive)
          TYPESetAtomic(p,TYPE_NbrOfACTIVE);  // others may flag p as well

#ifdef CORRPARTITION
if (bKernelDensity) {
    // The first pass of a start from a file: the partition only corrects an
    // existing density, and an initial condition may have none, so every
    // start takes the kNN kernel estimate, as gasoline does
    // (bInitGasDensity); the start-up partition iterations refine it.
    p->fDensity = fNorm*fDensity;
    p->fDensityQ() = p->fDensity;
    p->fDensity0() = p->fDensity;
}
else
    cpa.setQterm(p, nSmooth, nSmoothMin, sigma);
#else //if not corrpartition use trad density estimate
p->fDensity = fNorm*fDensity;
#endif


        trace = dvxdx+dvydy+dvzdz;
        // keep Norm positive consistent w/ std 1/rho norm
        fNorm1 = (divvnorm != 0 ? 3.0/fabs(divvnorm) : 0.0); 

#if defined(DIFFUSION) || defined(CULLENALPHA)
      double onethirdtrace = (1./3.)*trace;
      /* Build Traceless Strain Tensor (not yet normalized) */
      double sxx = dvxdx - onethirdtrace; /* pure compression/expansion doesn't diffuse */
      double syy = dvydy - onethirdtrace;
      double szz = dvzdz - onethirdtrace;
      double sxy = 0.5*(dvxdy + dvydx); /* pure rotation doesn't diffuse */
      double sxz = 0.5*(dvxdz + dvzdx);
      double syz = 0.5*(dvydz + dvzdy);
#endif
#ifdef DIFFUSION
      /* diff coeff., nu ~ C L^2 S (add C via dMetalDiffusionConstant, assume L ~ h) */
      if (bConstantDiffusion) p->diff() = 1;
      else p->diff() = fNorm1*0.25*p->fBall*p->fBall*sqrt(2*(sxx*sxx + syy*syy + szz*szz + 2*(sxy*sxy + sxz*sxz + syz*syz)));
#endif
	p->divv() =  fNorm1*trace + 3.0*H; /* physical */
	p->curlv().x = fNorm1*(dvzdy - dvydz); 
	p->curlv().y = fNorm1*(dvxdz - dvzdx);
	p->curlv().z = fNorm1*(dvydx - dvxdy);

#ifdef CULLENALPHA 
        double alphaLoc, tau; 
        double l = 0.1;
        double Hcorr = (fNorm1 != 0 ? H/fNorm1 : 0);
        double gnorm = (grx*grx+gry*gry+grz*grz);
        if (gnorm > 0) gnorm=1/sqrt(gnorm);
        grx *= gnorm;
        gry *= gnorm;
        grz *= gnorm;
        double dvdr = (((dvxdx+Hcorr)*grx+dvxdy*gry+dvxdz*grz)*grx
        +  (dvydx*grx+(dvydy+Hcorr)*gry+dvydz*grz)*gry
        +  (dvzdx*grx+dvzdy*gry+(dvzdz+Hcorr)*grz)*grz)*fNorm1;

        double pdvds_old = p->dvds();
        double dvds = (p->divv() < 0 ? 1.5*(dvdr -(1./3.)*p->divv()) : dvdr );
        double sxxf = dvxdx+Hcorr, syyf = dvydy+Hcorr, szzf = dvzdz+Hcorr;
        double SFull = sqrt(fNorm1*fNorm1*(sxxf*sxxf+syyf*syyf+szzf*szzf 
                                           + 2*(sxy*sxy + sxz*sxz + syz*syz)));
       
        p->dvdsOnSFull() = SFull > 0 ? dvds/SFull : 0; 
#ifdef CD_SFULL
        p->dvds() = p->dvdsOnSFull();
#else
        p->dvds() = dvds;
#endif

        // time interval = current time - last time divv was calculated
        double deltaT = dTime - p->TimeDivV();
        double divVDot = (p->dvds() - pdvds_old)/deltaT;
        p->TimeDivV() = dTime;
        // If we are initializing the simulation, the current time step is zero and we can't compute the time
        // derivative of the velocity divergence in the Cullen & Dehnen formulation
        if (bStarting && !bHaveAlpha){
          // If the divergence of the velocity of the particle is negative and the speed of sound is nonzero
          // we set p->CullenAlpha() using the M&M prescription. Otherwise p->CullenAlpha() is zero
          if ((p->divv() < 0) && (p->c() > 0)){
            tau = p->fBall / (2.0*l*maxVSignal);
            alphaLoc = -dAlphaMax*p->divv()*tau / (1.0 - p->divv()*tau);
          }
          else alphaLoc = 0.0; 
          p->CullenAlpha() = alphaLoc;
        }
        // If the current time step > 0
        else if(!bHaveAlpha) {
          if (p->dvds() < 0 && divVDot < 0){ // Flow is converging and
                                             // convergence is increasing
            double OneMinusR_CD = (R_CDN > 0 ? 1-(R_CD/R_CDN) : 0);

            double xi = (OneMinusR_CD < -1 ? 0 :
                (OneMinusR_CD > 2 ? 1 : 0.0625*OneMinusR_CD*OneMinusR_CD*OneMinusR_CD*OneMinusR_CD));
            // Multiplier for ATerm in CD viscosity.
            const double dAFac = 2.0;
            double Aterm = xi * p->fBall * p->fBall * fabs(divVDot)*dAFac;

            // The local alpha value
            alphaLoc = dAlphaMax* Aterm / (maxVSignal*maxVSignal + Aterm);
            
          }
          else alphaLoc = 0; 
          // Decay parameter
          tau = 1. / (l*maxVSignal*ih);
          // If alphaLoc is larger then the current p->CullenAlpha(), we set p->CullenAlhpa() to be equal to alphaLoc.
          // Otherwise, we decay p->CullenAlpha() to the alphaLoc value

          if ( alphaLoc > p->CullenAlpha() ) p->CullenAlpha() = alphaLoc;
          else{
            double oldCullenAlpha = p->CullenAlpha();
            p->CullenAlpha() = alphaLoc - (alphaLoc - oldCullenAlpha)*exp(-deltaT/tau);
           }
        }
#endif /* CULLENALPHA */
}
	
void DenDvDxNeighborSmParams::initSmoothParticle(GravityParticle *p)
{
#ifdef CORRPARTITION
    initQterm(p);
#endif
}

void DenDvDxNeighborSmParams::postTreeParticle(GravityParticle *p)
{
#ifdef CORRPARTITION
    if (isSmoothActive(p)) applyQterm(p);
#endif
#ifdef CULLENALPHA
    if(p->isGas())
	p->dvds_old() = p->dvdsOnSFull();
#endif
}

#ifdef CORR_LIST_CHECK
/// The drift has set the gas pressure (DriftArgs::bPressure): abort unless
/// pressure(i), the call for particle i, leaves it as it is.
template <typename F>
static void checkDriftPressure(GravityParticle *parts, int nPart, F pressure)
{
    for(int i = 1; i <= nPart; ++i) {
        GravityParticle *p = &parts[i];
        if(!TYPETest(p, TYPE_GAS))
            continue;
        const double PoverRho2 = p->PoverRho2(), c = p->c(), vSig = p->vSig();
        pressure(i);
        if(PoverRho2 != p->PoverRho2() || c != p->c() || vSig != p->vSig())
            CkAbort("CORR_LIST_CHECK: the gas pressure changed after the drift");
        }
}
#endif

/// The particles iFirst to iLast of getAdiabaticGasPressure().
/* Note: Uses uPred */
void TreePiece::adiabaticGasPressureRange(int iFirst, int iLast, double gamma, double gammam1, double dTuFac, double dThermalCondCoeff,
        double dThermalCond2Coeff, double dThermalCondSatCoeff, double dThermalCond2SatCoeff,
        double dEvapMinTemp, double dtFacCourant, double dResolveJeans)
{
    GravityParticle *p;
    double PoverRho;
    double PoverRhoGas;
    double PoverRhoJeans;
    int i;

    for(i=iFirst; i<= iLast; ++i) {
	p = &myParticles[i];
	if (TYPETest(p, TYPE_GAS)) {
	    PoverRho = gammam1*p->uPred();
        PoverRhoGas = PoverRho;
        PoverRhoJeans = PoverRhoFloorJeans(dResolveJeans, p);
        if(PoverRho < PoverRhoJeans) PoverRho = PoverRhoJeans;
	    p->PoverRho2() = PoverRho/p->fDensity;
        p->c() = sqrt(gamma*PoverRhoGas + gammaJeans(p)*(PoverRhoGas < PoverRhoJeans ? PoverRhoJeans - PoverRhoGas : 0));
#ifdef BAROTROPIC
    // NOTE! dThermalCondCoeff=rho_c  dThermalCond2Coeff=cs_0
    //CkPrintf("nSmooth %f ,iOrder %f ",dThermalCondCoeff,dThermalCond2Coeff);
    double dbarorat = 3.0*dThermalCondCoeff+5.0*p->fDensity*pow(p->fDensity/dThermalCondCoeff,1.0/3.0);
    double barorat = sqrt(1.0+pow(p->fDensity/dThermalCondCoeff,4.0/3.0));
    p->PoverRho2() = pow(dThermalCond2Coeff,2.0)*barorat/p->fDensity;
    p->c() =  dThermalCond2Coeff*sqrt(dbarorat/(3.0*dThermalCondCoeff*barorat));
#endif
#ifdef ISOR
    double epsilon = 0.001;  // as gasoline and SPH-EXA (and the accdisk IC target)
    double rrel = sqrt(p->position.x*p->position.x+p->position.y*p->position.y)+epsilon;
    //double q = 3.0/4.0;
    double q = dDiskq;
    p->c() =  dDiskHr*pow(rrel,-q);
    p->PoverRho2() = p->c()*p->c()/p->fDensity;
    p->u() = (p->c()*p->c())/(gammam1);
    p->uPred() = p->u();
#endif
#ifdef SUPERBUBBLE
        // Include the hot phase of two phase particles
        double frac = p->massHot()/p->mass;
        PoverRho = gammam1*(p->uHotPred()*frac+p->uPred()*(1-frac));
        p->c() = sqrt(gamma*PoverRho);
        p->PoverRho2() = PoverRho/p->fDensity;
        double Tp = p->uPred() / dTuFac;
        double fThermalCond = dThermalCondCoeff*pow(p->uPred(),2.5);
        double fThermalCond2 = dThermalCond2Coeff*pow(p->uPred(),0.5);
        if (Tp < dEvapMinTemp)
        {
            fThermalCond = 0;
            fThermalCond2 = 0;
        }
        // conductivity is limited by propagation of electrons
        double fSat = p->fDensity*p->c()*0.5*p->fBall;
        double fThermalCondSat = fSat*dThermalCondSatCoeff;
        double fThermalCond2Sat = fSat*dThermalCond2SatCoeff;
        p->fThermalCond() = (fThermalCond < fThermalCondSat ? fThermalCond : fThermalCondSat) +
            (fThermalCond2 < fThermalCond2Sat ? fThermalCond2 : fThermalCond2Sat);
        if (bThermalCondLinear) p->fThermalCond() = dThermalCondCoeff;
        assert(isfinite(p->fThermalCond()));
#endif
#ifdef MHD
double vA2 = alfvenSpeed2(p->BPred(), p->fDensity);
    p->vSig() = sqrt(p->c()*p->c()+vA2);
#else
    p->vSig() = p->c();
#endif
#ifdef DTADJUST
            {
                double uDot = p->PdV();
                double dt;
#ifdef SUPERBUBBLE
                uDot = p->uHotDot()*frac + p->PdV()*(1-frac);
#endif
                if(uDot > 0.0)
                    dt = dtFacCourant*0.5*p->fBall
                        /sqrt(4.0*(p->c()*p->c() + GAMMA_NONCOOL*uDot*p->dt));
                else
                    dt = dtFacCourant*0.5*p->fBall /(2.0*p->c());
                // Update to scare the neighbors.
                if(dt < p->dtNew()) p->dtNew() = dt;
                }
#endif
	    }
	}
    }

void TreePiece::getAdiabaticGasPressure(double gamma, double gammam1, double dTuFac, double dThermalCondCoeff,
        double dThermalCond2Coeff, double dThermalCondSatCoeff, double dThermalCond2SatCoeff,
        double dEvapMinTemp, double dtFacCourant, double dResolveJeans,
        const CkCallback &cb)
{
#ifdef CORR_LIST_CHECK
    if(bPressureDriftCheck) {
        bPressureDriftCheck = false;
        checkDriftPressure(myParticles, myNumParticles, [&](int i) {
            adiabaticGasPressureRange(i, i, gamma, gammam1, dTuFac,
                dThermalCondCoeff, dThermalCond2Coeff, dThermalCondSatCoeff,
                dThermalCond2SatCoeff, dEvapMinTemp, dtFacCourant,
                dResolveJeans);
            });
        }
#endif
    adiabaticGasPressureRange(1, myNumParticles, gamma, gammam1, dTuFac,
        dThermalCondCoeff, dThermalCond2Coeff, dThermalCondSatCoeff,
        dThermalCond2SatCoeff, dEvapMinTemp, dtFacCourant, dResolveJeans);
    // Use shadow array to avoid reduction conflict
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
    }

#ifndef COOLING_NONE
/// Arguments of coolingGasPressure().
struct GasPressureData {
    GravityParticle *particles;
    const std::vector<std::pair<int, int> > *ranges; // CkLoop: particle ranges
    COOL *cl;
    double gamma, gammam1, dThermalCondCoeff, dThermalCond2Coeff,
        dThermalCondSatCoeff, dThermalCond2SatCoeff, dEvapMinTemp,
        dtFacCourant, dResolveJeans;
};

/// Pressure, sound and signal speed (and with SUPERBUBBLE the conduction
/// coefficient) of gas particle p from the cooling equation of state.
static void coolingGasPressure(GravityParticle *p, const GasPressureData &d)
{
    COOL *cl = d.cl;
    double PoverRho;
    double PoverRhoJeans;
    CkAssert(p->uPred() < LIGHTSPEED*LIGHTSPEED/cl->dErgPerGmUnit);
    PoverRhoJeans = PoverRhoFloorJeans(d.dResolveJeans, p);
#ifndef SUPERBUBBLE
    double PoverRhoGas;
    double cGas;
    CoolCodePressureOnDensitySoundSpeed(cl, &p->CoolParticle(),
                                        p->uPred(), p->fDensity,
                                        d.gamma, d.gammam1, &PoverRho,
                                        &cGas);

    PoverRhoGas = PoverRho;
    if(PoverRho < PoverRhoJeans) PoverRho = PoverRhoJeans;
    p->PoverRho2() = PoverRho/p->fDensity;
    p->c() = sqrt(cGas*cGas + gammaJeans(p)*(PoverRhoGas < PoverRhoJeans ? PoverRhoJeans - PoverRhoGas : 0));
#else
    // The two-phase pressure and sound speed replace those of the cooling
    // equation of state
    double frac = p->massHot()/p->mass;
    PoverRho = d.gammam1*(p->uHotPred()*frac+p->uPred()*(1-frac));
    p->c() = sqrt(d.gamma*PoverRho + gammaJeans(p)*PoverRhoJeans);
    if(PoverRho < PoverRhoJeans) PoverRho = PoverRhoJeans;
    p->PoverRho2() = PoverRho/p->fDensity;
    // Only allow conduction & evaporation for particles that are hot (the
    // temperature is needed only when there is conduction)
    double fThermalCond = 0;
    double fThermalCond2 = 0;
    if(d.dThermalCondCoeff != 0 || d.dThermalCond2Coeff != 0) {
        double Tp = CoolCodeEnergyToTemperature(cl, &p->CoolParticle(),
                                                p->uPred(),
#ifdef COOLING_GRACKLE
                                                p->fDensity, /* GRACKLE needs density */
#endif
                                                p->fMetals());
        if (!(Tp < d.dEvapMinTemp)) {
            fThermalCond = d.dThermalCondCoeff*pow(p->uPred(),2.5);
            fThermalCond2 = d.dThermalCond2Coeff*pow(p->uPred(),0.5);
        }
    }
    // conductivity is limitied by propagation of electrons
    double fSat = p->fDensity*p->c()*0.5*p->fBall;
    double fThermalCondSat = fSat*d.dThermalCondSatCoeff;
    double fThermalCond2Sat = fSat*d.dThermalCond2SatCoeff;
    p->fThermalCond() = (fThermalCond < fThermalCondSat ? fThermalCond : fThermalCondSat) +
        (fThermalCond2 < fThermalCond2Sat ? fThermalCond2 : fThermalCond2Sat);
    if (bThermalCondLinear) p->fThermalCond() = d.dThermalCondCoeff;
    assert(isfinite(p->fThermalCond()));
#endif
#ifdef MHD
double vA2 = alfvenSpeed2(p->BPred(), p->fDensity);
p->vSig() = sqrt(p->c()*p->c()+vA2);
#else
  p->vSig() = p->c();
#endif
#ifdef DTADJUST
    {
        double uDot = p->uDot();
        double dt;
#ifdef SUPERBUBBLE
        uDot = p->uHotDot()*frac + p->uDot()*(1.0-frac);
#endif
        if(uDot > 0.0)
            dt = d.dtFacCourant*0.5*p->fBall
                /sqrt(4.0*(p->vSig()*p->vSig() + GAMMA_NONCOOL*uDot*p->dt));
        else
            dt = d.dtFacCourant*0.5*p->fBall /(2.0*p->vSig());
        // Update to scare the neighbors.
        if(dt < p->dtNew()) p->dtNew() = dt;
        }
#endif
}

/// CkLoop chunk: the gas in ranges[start..end].  The result is the chunk's
/// wall time.
static void gasPressureCkLoopChunk(int start, int end, void *result, int pnum,
                                   void *param)
{
    GasPressureData *d = (GasPressureData *)param;
    double tStart = CkWallTimer();
    for(int k = start; k <= end; k++)
        for(int i = (*d->ranges)[k].first; i <= (*d->ranges)[k].second; i++)
            if(TYPETest(&d->particles[i], TYPE_GAS))
                coolingGasPressure(&d->particles[i], *d);
    *(double *)result = CkWallTimer() - tStart;
}
#endif

/// @brief The gas pressure of the particles iFirst to iLast, as
/// getAdiabaticGasPressure() or getCoolingGasPressure() sets it: for the
/// sweep of the drift (DriftArgs::bPressure).
void TreePiece::gasPressureRange(int iFirst, int iLast,
                                 const GasPressureArgs &a)
{
#ifndef COOLING_NONE
    if(a.bCooling) {
        GasPressureData d = {myParticles, NULL, dm->Cool, a.gamma, a.gammam1,
                             a.dThermalCondCoeff, a.dThermalCond2Coeff,
                             a.dThermalCondSatCoeff, a.dThermalCond2SatCoeff,
                             a.dEvapMinTemp, a.dtFacCourant, a.dResolveJeans};
        for(int i = iFirst; i <= iLast; ++i)
            if(TYPETest(&myParticles[i], TYPE_GAS))
                coolingGasPressure(&myParticles[i], d);
        return;
        }
#endif
    adiabaticGasPressureRange(iFirst, iLast, a.gamma, a.gammam1, a.dTuFac,
        a.dThermalCondCoeff, a.dThermalCond2Coeff, a.dThermalCondSatCoeff,
        a.dThermalCond2SatCoeff, a.dEvapMinTemp, a.dtFacCourant,
        a.dResolveJeans);
}

/* Note: Uses uPred */
void TreePiece::getCoolingGasPressure(double gamma, double gammam1, double dThermalCondCoeff,
        double dThermalCond2Coeff, double dThermalCondSatCoeff, double dThermalCond2SatCoeff,
        double dEvapMinTemp, double dtFacCourant, double dResolveJeans,
        const CkCallback &cb)
{
#ifndef COOLING_NONE
    GasPressureData d = {myParticles, NULL, dm->Cool, gamma, gammam1,
                         dThermalCondCoeff, dThermalCond2Coeff,
                         dThermalCondSatCoeff, dThermalCond2SatCoeff,
                         dEvapMinTemp, dtFacCourant, dResolveJeans};
#ifdef CORR_LIST_CHECK
    if(bPressureDriftCheck) {
        bPressureDriftCheck = false;
        checkDriftPressure(myParticles, myNumParticles, [&](int i) {
            coolingGasPressure(&myParticles[i], d);
            });
        }
#endif
    sweepBegin();
#ifndef COOLING_GRACKLE
    // When other PEs of the process have finished the sweep of their
    // pieces, share the gas with them: one chunk per helper and this PE.
    // Each particle is independent, so the result is the same.  (Grackle's
    // temperature call is not safe to run on several PEs at once.)
    const int nIdle = bUseCkLoopPar ? nOtherIdlePes() : 0;
    if(nIdle > 0) {
        std::vector<std::pair<int, int> > ranges;
        int nGas = 0;
        forGasRanges([&](int iFirst, int iLast, GenericTreeNode *node) {
            ranges.emplace_back(iFirst, iLast);
            nGas += (node != NULL ? node->nSPH : iLast - iFirst + 1);
            });
        // At least 256 gas particles per chunk: below that the chunk costs
        // less than handing it out (the CkLoop library takes at most 64)
        const int nChunk = std::min(std::min(nIdle + 1, 64),
                                    std::min(nGas/256, (int)ranges.size()));
        if(nChunk >= 2) {
            d.ranges = &ranges;
            // The load balancer gets the CPU time of all chunks
            double timeBefore = getObjTime();
            double timeLoop;
            LBTurnInstrumentOff();
            CkLoop_Parallelize(gasPressureCkLoopChunk, 1, &d, nChunk, 0,
                               (int)ranges.size() - 1, 1, &timeLoop,
                               CKLOOP_DOUBLE_SUM);
            setObjTime(timeBefore + timeLoop);
            LBTurnInstrumentOn();
            sweepDone();
            smoothProxy[thisIndex].ckLocal()->contribute(cb);
            return;
            }
        }
#endif
    // Only the buckets that hold gas (all particles without a tree)
    forGasRanges([&](int iFirst, int iLast, GenericTreeNode *) {
        for(int i = iFirst; i <= iLast; ++i)
            if (TYPETest(&myParticles[i], TYPE_GAS))
                coolingGasPressure(&myParticles[i], d);
        });
    sweepDone();
#endif
    // Use shadow array to avoid reduction conflict
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
    }



#if defined(SUPERBUBBLE) && defined(DENSITYU)
/// @brief The energy-weighted density the cooling compares with fDensity:
/// p's density times the neighbours' kernel-mean u over p's u, so that it
/// equals p->fDensity when u is uniform.  Here, not in the density pass, so
/// that the density pass reads no internal energy and the hot gas promotion
/// and sharing, which change it, can run between the two.  p's own term is
/// left out rather than subtracted afterwards: next to a much hotter p the
/// neighbours' part is below the round-off of p's term.
static void setDensityU(GravityParticle *p, int nSmooth, pqSmoothNode *nnList,
                        const SmoothKernel &kernel)
{
    const double ih2 = invH2(p);
    const double fNorm = M_1_PI*ih2*sqrt(ih2);
    SimdDouble sDensityU = 0.0, sDensityNbr = 0.0;
    for (int j = 0; j < nSmooth; j += simdDoubleWidth) {
        const pqSmoothNode *nn = nnList + j;
        const int n = nSmooth - j;
        const SimdDouble r2v = nnLanes<SimdDouble>(nn, n,
            [](const pqSmoothNode &m) { return m.fKey; })*ih2;
        const SimdDouble mass = select(r2v < 2.0*2.0,
            nnMassLanes<SimdDouble>(nn, n), SimdDouble(0.0));
        const SimdDouble notSelf = laneGen<SimdDouble>(
            [&](int l) { return nn[l < n ? l : n - 1].p != p ? 1.0 : 0.0; });
        const SimdDouble rsmNbr = KERNEL(r2v, kernel)*mass*notSelf;
        sDensityU += rsmNbr*nnLanes<SimdDouble>(nn, n,
            [](const pqSmoothNode &m) { return m.p->uPred(); });
        sDensityNbr += rsmNbr;
    }
    const double fDensityU = laneSum(sDensityU)*fNorm;
    const double fDensityNbr = laneSum(sDensityNbr);
    if (nSmooth > 1 && fDensityNbr > 0.0) {
        p->fDensityU() = p->fDensity*fDensityU/(fNorm*fDensityNbr*p->uPred());
        CkAssert(p->fDensityU() > 0);
    }
    else
        p->fDensityU() = fDensityU + KERNEL(0.0, kernel)*p->mass*p->uPred()*fNorm;
}
#endif

int PreForceGradientsParams::isSmoothActive(GravityParticle *p)
{
    if (bAllGas)
        return TYPETest(p, TYPE_GAS);
    return (TYPETest(p, TYPE_NbrOfACTIVE));
    }

/* Original Particle */
void PreForceGradientsParams::initSmoothParticle(GravityParticle *p)
{
#ifdef CORRPARTITION
  initQterm(p);
#endif
  if (ownsGradients(p, activeRung, bAllGas)) {
#if defined(PHYSVISC) || defined(RECONSTRUCTION)
      p->dvdxD() = 0.0;
      p->dvdxOD() = 0.0;
#ifdef RECONSTRUCTION
      p->dudxD() = 0.0;
#ifdef MHD
      p->dBdxD() = 0.0;
      p->dBdxUOD() = 0.0;
      p->dBdxLOD() = 0.0;
#endif
#endif
#endif
#ifdef CORRPARTITION
      p->divr() = 0.0;
#endif
  }
#ifdef CORRPARTITION_ENTROPY_CLEANING
  if (p->rung >= activeRung) p->duErrDot() = 0.0;
#endif
#ifdef CHECKQUALITY
  if (p->rung >= activeRung) {
      p->Q0() = 0.0;
      p->E1() = 0.0;
  }
#endif
  }

/* Cached copies of particle */
void PreForceGradientsParams::initSmoothCache(GravityParticle *p)
{
  if (p->rung >= activeRung) {
#if defined(PHYSVISC) || defined(RECONSTRUCTION)
      p->dvdxD() = 0.0;
      p->dvdxOD() = 0.0;
#ifdef RECONSTRUCTION
      p->dudxD() = 0.0;
#ifdef MHD
      p->dBdxD() = 0.0;
      p->dBdxUOD() = 0.0;
      p->dBdxLOD() = 0.0;
#endif
#endif
#endif
#ifdef CORRPARTITION
      p->divr() = 0.0;
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
      p->duErrDot() = 0.0;
#endif
  }
  }

void PreForceGradientsParams::combSmoothCache(GravityParticle *p1,
            ExternalSmoothParticle *p2)
{
  if (p1->rung >= activeRung) {
#if defined(PHYSVISC) || defined(RECONSTRUCTION)
      p1->dvdxD() += p2->dvdxD;
      p1->dvdxOD() += p2->dvdxOD;
#ifdef RECONSTRUCTION
      p1->dudxD() += p2->dudxD;
#ifdef MHD
      p1->dBdxD() += p2->dBdxD;
      p1->dBdxUOD() += p2->dBdxUOD;
      p1->dBdxLOD() += p2->dBdxLOD;
#endif
#endif
#endif
#ifdef CORRPARTITION
      p1->divr() += p2->divr;
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
      p1->duErrDot() += p2->duErrDot;
#endif
  }
      }

void PreForceGradientsParams::postTreeParticle(GravityParticle *p)
{
#ifdef CORRPARTITION
    if (isSmoothActive(p)) applyQterm(p);
    // div v correction: dQ/dt = 0 for a linear velocity field has the
    // closed-form solution f = D / (div r)_a (D = 3), with div r from the
    // same gradient operator as div v; 1 for linear-corrected gradients.
    // f normalises the faces' first moment, so a particle whose faces are
    // inflated (much denser than its neighbours, ISPH fallen back) gets
    // f ~ 1/N~ in every face term; (div r)_a <= 0 keeps the old value.
    // Bounded by the face size F = f N~ (faceOpFac()): neighbours almost on
    // top of the particle make div r tiny, and F, which divides its Courant
    // step, would grow without limit.
    if (TYPETest(p, TYPE_GAS) && ownsGradients(p, activeRung, bAllGas)) {
        const double faceSizeMax = 2.0;
        if (p->divr() > 0.0) p->fDivvCGradH() = 3.0/p->divr();
        if (p->fDivvCGradH()*p->faceNorm() > faceSizeMax)
            p->fDivvCGradH() = faceSizeMax/p->faceNorm();
    }
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
    if (TYPETest(p, TYPE_GAS) && p->rung >= activeRung) {
       double serrold = p->sErrPred();
        p->sErrPred() += log(1.0 + p->duErrDot()/p->uPred());
        p->sErr() += log(1.0 + p->duErrDot()/p->u());
     	p->u() += p->duErrDot();
        p->uPred() += p->duErrDot();
        p->dsErr() = 0.0;
    }
#endif
}

int PreForceGradientsParams::bPostTreeNoop()
{
#if defined(CORRPARTITION) || defined(CORRPARTITION_ENTROPY_CLEANING)
    return 0;
#else
    return 1;
#endif
}


/// Flattened for the SIMD lanes (see pressureOwnFaces).
__attribute__((flatten)) void
PreForceGradientsParams::fcnSmooth(GravityParticle *p, int nSmooth,
                    pqSmoothNode *nnList)
{
#ifdef CORR_NO_DENSITY_PASS
    // All gas as centres (no marking walk): p is a neighbour of an active
    // for the pressure pass if one lies in its ball.  The gas only inside an
    // active's ball stays unflagged: its faces hold no active.
    if (bAllGas && p->rung < activeRung)
        for (int i = 0; i < nSmooth; ++i)
            if (nnList[i].p->rung >= activeRung) {
                TYPESetAtomic(p, TYPE_NbrOfACTIVE);
                break;
                }
#endif
#if defined(SUPERBUBBLE) && defined(DENSITYU)
    if (TYPETest(p, TYPE_GAS))
        setDensityU(p, nSmooth, nnList, kernel);
#endif
#ifdef ISPH
    // Linear correction matrix from p's own kernel only, so it is complete
    // here and is built and inverted before the gradients below use it
    // (gasoline's PreForceTerms).
    if (ownsGradients(p, activeRung, bAllGas)) {
        double ph = 0.5 * p->fBall;
        double ih2 = invH2(p);
        double fNorm1 = M_1_PI*ih2*ih2/ph;
        Vector3D<SimdDouble> sD, sOD, sG;
        for (int j = 0; j < nSmooth; j += simdDoubleWidth) {
            const pqSmoothNode *nn = nnList + j;
            const int n = nSmooth - j;
            const Vector3D<SimdDouble> dx = nnLanes3<SimdDouble>(nn, n,
                [](const pqSmoothNode &m) { return m.dx; });
            SimdDouble rs1 = DKERNEL(nnLanes<SimdDouble>(nn, n,
                [](const pqSmoothNode &m) { return m.fKey; })*ih2, kernel);
            rs1 *= -fNorm1;
            const SimdDouble rq = rs1*volumeSigma(nnMassLanes<SimdDouble>(nn, n),
                p->fDensity, nnLanes<SimdDouble>(nn, n,
                    [](const pqSmoothNode &m) { return m.p->fDensity; }), sigmaF);
            sD += dx*dx*rq; //Vector3D operation (x*x,y*y,z*z)
            sOD += Vector3D<SimdDouble>(dx.x*dx.y*rq, dx.y*dx.z*rq, dx.z*dx.x*rq);
            sG -= dx*rq; // Needed to generate boundary/shutoffterm
        }
        p->IgrD() = laneSum(sD);
        p->IgrOD() = laneSum(sOD);
        p->IgD() = laneSum(sG);
        if (nSmooth < 10) {  // too few neighbours: uncorrected gradients, as in gasoline
            p->IgrD() = 1.0;
            p->IgrOD() = 0.0;
            }
        else
            invertISPHMatrix(p);
    }
#endif
// The v gradients are for the reconstruction and the physical viscosity, the
// u and B gradients for the reconstruction only; divr and the entropy cleaning
// flux are needed by CORRPARTITION without it, and the CHECKQUALITY
// diagnostics by the log.
#if defined(RECONSTRUCTION) || defined(PHYSVISC) || defined(CORRPARTITION) \
    || defined(CHECKQUALITY)
    double ih2,ph;
    double fNorm1;
#if defined(PHYSVISC) || defined(RECONSTRUCTION) || defined(CORR_NO_DENSITY_PASS)
    double vFac;
#endif
    if(nSmooth < 2) {
        CkPrintf("nSmooth %d ,iOrder %d fball %f ",nSmooth,p->iOrder,p->fBall);
        CkError("WARNING: lonely SPH particle\n");
        return;
    }
    ph = 0.5 * p->fBall;
    ih2 = invH2(p);
    fNorm1 = M_1_PI*ih2*ih2/ph;
#if defined(PHYSVISC) || defined(RECONSTRUCTION) || defined(CORR_NO_DENSITY_PASS)
    vFac = 1./(a*a); /* converts v to xdot, as in gasoline's PreForceTerms */
#endif
    const int pOwns = ownsGradients(p, activeRung, bAllGas);
#ifdef CORRPARTITION
    CorrPartition cpa;
    const double fNorm = M_1_PI*ih2/ph;
#ifdef CORR_NO_DENSITY_PASS
    // Without a density pass this is the first partition iteration of the
    // step, for the actives and their neighbours alike.
    const bool bQIter = true;
#else
    const bool bQIter = p->rung >= activeRung;
#endif
#endif
    {
    /* The sums on SIMD lanes, over all p's neighbours if p owns its
     * gradients, else over the active ones (mass 0 in the other lanes). */
#ifdef CHECKQUALITY
    const bool bPActive = p->rung >= activeRung;
#endif
#if defined(PHYSVISC) || defined(RECONSTRUCTION) || defined(CORR_NO_DENSITY_PASS)
    Vector3D<SimdDouble> sdvD, sdvOD;
    const Vector3D<SimdDouble> vP(p->vPred());
#endif
#ifdef CORR_NO_DENSITY_PASS
    Vector3D<SimdDouble> sdvCurl;  // the antisymmetric part, for curl v
#endif
#ifdef RECONSTRUCTION
    Vector3D<SimdDouble> sduD;
#ifdef MHD
    Vector3D<SimdDouble> sdBD, sdBUOD, sdBLOD;
    const Vector3D<SimdDouble> BP(BFromEvolved(p->BPred(), p->fDensity));
#endif
    const double uP = p->uPred();
#endif
#ifdef CORRPARTITION
    SimdDouble sdivr = 0.0;
    SimdDouble sfn = 0.0;  // sum_b V^sigma_ba |G_ab|, the face operator's size
    CorrPartitionLanes<SimdDouble> scpa;
#endif
#ifdef CHECKQUALITY
    SimdDouble sQ0 = 0.0, sE1 = 0.0;
#endif
#ifdef ISPH
    const Vector3D<double> IgrD = p->IgrD(), IgrOD = p->IgrOD();
#endif
    for (int j = 0; j < nSmooth; j += simdDoubleWidth) {
        const pqSmoothNode *nn = nnList + j;
        const int n = nSmooth - j;
        const SimdDouble mass = laneGen<SimdDouble>([&](int l) {
            return l < n && (pOwns || nn[l].p->rung >= activeRung)
                ? double(nn[l].p->mass) : 0.0; });
        const Vector3D<SimdDouble> d = nnLanes3<SimdDouble>(nn, n,
            [](const pqSmoothNode &m) { return m.dx; });
        const SimdDouble r2v = nnLanes<SimdDouble>(nn, n,
            [](const pqSmoothNode &m) { return m.fKey; })*ih2;
#ifdef CORRPARTITION
        // One more partition iteration (applied after the pass)
        if (bQIter)
            scpa.accum(mass, nnLanes<SimdDouble>(nn, n,
                [](const pqSmoothNode &m) { return m.p->fDensityQ(); }),
                p->fDensityQ(), KERNEL(r2v, kernel)*fNorm, d.x/ph, d.y/ph,
                d.z/ph, sigma, sigmaLim);
#endif
        const SimdDouble dkv = DKERNEL(r2v, kernel);
        const SimdDouble rs1v = dkv*fNorm1;
#ifdef ISPH
        const Vector3D<SimdDouble> dxt(d.x*IgrD.x+d.y*IgrOD.x+d.z*IgrOD.z,
                                       d.x*IgrOD.x+d.y*IgrD.y+d.z*IgrOD.y,
                                       d.x*IgrOD.z+d.y*IgrOD.y+d.z*IgrD.z);
#else
        const Vector3D<SimdDouble> &dxt = d;
#endif
        const SimdDouble rhoQ = nnLanes<SimdDouble>(nn, n,
            [](const pqSmoothNode &m) { return m.p->fDensity; });
        const SimdDouble Vsf = volumeSigma(mass, p->fDensity, rhoQ, sigmaF);
        const SimdDouble rqv = rs1v*Vsf;
#ifdef CHECKQUALITY
        // Gasoline's PreForceTerms diagnostics Q0 and E1, with p's own
        // kernel and gasoline's volumes so the log columns match its
        // values.  E0 is summed in the pressure pass (pressureFaceV).
        if (bPActive) {
            const SimdDouble rsQ = KERNEL(r2v, kernel)*M_1_PI*ih2*sqrt(ih2);
            const SimdDouble drsQ = dkv*M_1_PI*ih2*ih2/ph;
            sQ0 += volumeSigma(mass, p->fDensity, rhoQ, 1.0)*rsQ;
            sE1 += Vsf*dot(d, dxt)*drsQ;
        }
#endif
#if defined(PHYSVISC) || defined(RECONSTRUCTION) || defined(CORR_NO_DENSITY_PASS)
        const Vector3D<SimdDouble> dvv = SimdDouble(vFac)*(vP - nnLanes3<SimdDouble>(nn, n,
            [](const pqSmoothNode &m) { return m.p->vPred(); }));
        sdvD += dvv*dxt*rqv;
        sdvOD.x += 0.5*dvv.x*dxt.y*rqv + 0.5*dvv.y*dxt.x*rqv; // strain tensor
        sdvOD.y += 0.5*dvv.y*dxt.z*rqv + 0.5*dvv.z*dxt.y*rqv;
        sdvOD.z += 0.5*dvv.z*dxt.x*rqv + 0.5*dvv.x*dxt.z*rqv;
#endif
#ifdef CORR_NO_DENSITY_PASS
        sdvCurl.x += (dvv.y*dxt.z - dvv.z*dxt.y)*rqv;
        sdvCurl.y += (dvv.z*dxt.x - dvv.x*dxt.z)*rqv;
        sdvCurl.z += (dvv.x*dxt.y - dvv.y*dxt.x)*rqv;
#endif
#ifdef RECONSTRUCTION
        const SimdDouble duv = uP - nnLanes<SimdDouble>(nn, n,
            [](const pqSmoothNode &m) { return m.p->uPred(); });
#ifdef MHD
        const Vector3D<SimdDouble> dBv = BP - BFromEvolved(
            nnLanes3<SimdDouble>(nn, n, [](const pqSmoothNode &m) { return m.p->BPred(); }),
            nnLanes<SimdDouble>(nn, n, [](const pqSmoothNode &m) { return m.p->fDensity; }));
        sdBD += dBv*dxt*rqv;
        sdBUOD += Vector3D<SimdDouble>(dBv.x*dxt.y*rqv, dBv.y*dxt.x*rqv, dBv.z*dxt.x*rqv);
        sdBLOD += Vector3D<SimdDouble>(dBv.x*dxt.z*rqv, dBv.y*dxt.z*rqv, dBv.z*dxt.y*rqv);
#endif
        sduD += duv*dxt*rqv;
#endif
#ifdef CORRPARTITION
        sdivr += dot(d, dxt)*rqv;
        sfn += sqrt(dot(dxt, dxt))*vmax(SimdDouble(0.0), SimdDouble(0.0) - rqv);
#endif
    }
    if (pOwns) {
#if defined(PHYSVISC) || defined(RECONSTRUCTION)
        p->dvdxD() -= laneSum(sdvD);
        p->dvdxOD() -= laneSum(sdvOD);
#endif
#ifdef RECONSTRUCTION
#ifdef MHD
        p->dBdxD() -= laneSum(sdBD);
        p->dBdxUOD() -= laneSum(sdBUOD);
        p->dBdxLOD() -= laneSum(sdBLOD);
#endif
        p->dudxD() -= laneSum(sduD);
#endif
#ifdef CORRPARTITION
        p->divr() -= laneSum(sdivr);
        static const double Kface = faceKernelNorm(kernel);
        p->faceNorm() = ph*laneSum(sfn)/Kface;
#endif
#ifdef CORR_NO_DENSITY_PASS
        // div v, curl v and the diffusion coefficient, which the density
        // pass gave, from the gradients of this pass (gasoline's
        // PreForceTerms with RECONSTRUCTION)
        const Vector3D<double> dvD = -laneSum(sdvD);
        const Vector3D<double> dvOD = -laneSum(sdvOD);
        const double onethirdtrace = (1./3.)*(dvD.x + dvD.y + dvD.z);
        p->divv() = 3.0*(onethirdtrace + H); /* include H, physical */
        // dv/dx_ij = -sum dvv_i dxt_j rqv, so curl v = sum (dvv x dxt) rqv
        p->curlv() = laneSum(sdvCurl);
#ifdef DIFFUSION
        if (bConstantDiffusion) p->diff() = 1;
        else {
            const double sxx = dvD.x - onethirdtrace; /* pure compression/expansion doesn't diffuse */
            const double syy = dvD.y - onethirdtrace;
            const double szz = dvD.z - onethirdtrace;
            const double sxy = dvOD.x; /* pure rotation doesn't diffuse */
            const double sxz = dvOD.z;
            const double syz = dvOD.y;
            const double S2 = sxx*sxx + syy*syy + szz*szz
                + 2*(sxy*sxy + sxz*sxz + syz*syz);
            p->diff() = ph*ph*sqrt(2*S2);
            }
#endif
#endif
    }
#ifdef CORRPARTITION
    if (bQIter) scpa.addTo(cpa);
#endif
#ifdef CHECKQUALITY
    if (bPActive) {
        p->Q0() += laneSum(sQ0);
        p->E1() -= laneSum(sE1);
    }
#endif
    }
#ifdef CORRPARTITION_ENTROPY_CLEANING
    // Entropy error diffusion flux (Gasoline smoothfcn.c:3319-3336)
    if (p->rung >= activeRung)
        for (int i = 0; i < nSmooth; ++i) {
            GravityParticle *q = nnList[i].p;
            if (q->rung < activeRung) continue;
            double uErrPredp = p->uPred() * (exp(-p->dsErr()) - 1.0);
            double uErrPredq = q->uPred() * (exp(-q->dsErr()) - 1.0);
            int worse_p = fabs(p->sErrPred()) > fabs(p->sErrPred() - p->dsErr());
            int worse_q = fabs(q->sErrPred()) > fabs(q->sErrPred() - q->dsErr());
            double flux = 0.0;
	    if (uErrPredp * uErrPredq < 0.0 && worse_p && worse_q) {
                double signp = (uErrPredp > 0.0) ? 1.0 : -1.0;
                double Tp = (p->uErrC() > 0.0 ? fmin(fabs(uErrPredp), p->uErrC()) / p->uErrC() : 0.0);
                double Tq = (q->uErrC() > 0.0 ? fmin(fabs(uErrPredq), q->uErrC()) / q->uErrC() : 0.0);
                double fluxp = fmin(Tp * fabs(uErrPredq), fabs(uErrPredq));
                double fluxq = fmin(Tq * fabs(uErrPredp), fabs(uErrPredp));
                flux  = fmin(fluxp, fluxq);
                p->duErrDot() += flux * signp;
                q->duErrDot() -= flux * signp;
            }
        }
#endif
#ifdef CORRPARTITION
    if (bQIter) cpa.setQterm(p, nSmooth, nSmoothMin, sigma);
#ifdef CORRPARTITION_AV
    // The AV and resistivity switch S (CullenAlpha) from the rate
    // of change of the partition Q, the step's first, before its correction,
    // per signal-crossing time tau = 2h/vSig: a log ramp from dQRateMin to
    // dQRateMax, smoothed by 6x^5-15x^4+10x^3.  Rises at once, decays on
    // h/(dTauAlpha vSig).  As gasoline's PreForceTerms.
    if (bVariableAlpha && bQIter && p->rung >= activeRung) {
        const double deltaT = dTime - p->TimeDivV();
        if (deltaT > 0.0 && p->vSig() > 0.0) {
            const double tau = a*p->fBall/p->vSig();
            const double rate = fabs(cpa.Q0 - p->QPrev())*tau/deltaT;
            double xS = (rate > dQRateMin ?
                         log(rate/dQRateMin)/log(dQRateMax/dQRateMin) : 0.0);
            if (xS > 1.0) xS = 1.0;
            const double S = xS*xS*xS*(10.0 - 15.0*xS + 6.0*xS*xS);
            if (S > p->CullenAlpha()) p->CullenAlpha() = S;
            else p->CullenAlpha() = S - (S - p->CullenAlpha())
                     *exp(-deltaT*dTauAlpha*p->vSig()*2.0/(a*p->fBall));
            }
        p->QPrev() = cpa.Q0;
        p->TimeDivV() = dTime;
        }
#endif
#endif

//Uses the more accurate dv grad terms
#if defined(DIFFUSION) && defined(RECONSTRUCTION) && !defined(CORR_NO_DENSITY_PASS)
if (pOwns) {
    double onethirdtrace = (1./3.)*(p->dvdxD().x+p->dvdxD().y+p->dvdxD().z);
    p->divv() =  3.0*(onethirdtrace+H); /* include H, physical */
    //p->curlv[0] = (dvzdy - dvydz); /* same in all coordinates */
    //p->curlv[1] = (dvxdz - dvzdx);
    //p->curlv[2] = (dvydx - dvxdy);
    double sxx = p->dvdxD().x - onethirdtrace; /* pure compression/expansion doesn't diffuse */
    double syy = p->dvdxD().y - onethirdtrace;
    double szz = p->dvdxD().z - onethirdtrace;
    double sxy = p->dvdxOD().x; /* pure rotation doesn't diffuse */
    double sxz = p->dvdxOD().z;
    double syz = p->dvdxOD().y;
    double S2 = (sxx*sxx + syy*syy + szz*szz + 2*(sxy*sxy + sxz*sxz + syz*syz));
    // S2 Frobenius Norm^2 = trace(S ST) = Simpler as just sum_ij Sij^2 (used here)  Note: Sxy = Syx
    p->diff() = ph*ph*sqrt(2*S2);
}
#endif
#endif // RECONSTRUCTION || PHYSVISC || CORRPARTITION || CHECKQUALITY
}


int PressureSmoothParams::isSmoothActive(GravityParticle *p) 
{
    if (iGather != PRESSURE_SCATTER)
        return TYPETest(p, TYPE_NbrOfACTIVE) && p->rung >= activeRung;
    return (TYPETest(p, TYPE_NbrOfACTIVE));
    }

void PressureSmoothParams::postTreeParticle(GravityParticle *p)
{
#ifdef CORRPARTITION
    if (isSmoothActive(p)) applyQterm(p);
#endif
}

int PressureSmoothParams::bPostTreeNoop()
{
#ifdef CORRPARTITION
    return 0;
#else
    return 1;
#endif
}

/* Original Particle */
void PressureSmoothParams::initSmoothParticle(GravityParticle *p)
{
#ifdef CORRPARTITION
    initQterm(p);
#endif
    if (p->rung >= activeRung) {
        p->mumax() = 0.0;
#ifdef DTADJUST
        p->dtNew() = FLT_MAX;
#endif
        p->PdV() = 0.0;
        p->uDotPdV() = 0.0;
        p->uDotDiff() = 0.0;
        p->uDotAV() = 0.0;
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
        p->fDivv_PdV() = 0.0;
#endif
#ifdef CORRPARTITION
#ifdef CORRPARTITION_ENTROPY_CLEANING
        p->duErrDot() = 0.0;
#endif
#endif
#ifdef HYPCOND
        p->QCondTarget() = 0.0;
#endif
#ifdef SPIN
        p->LerrDot() = 0.0;
#endif
#ifdef DIFFUSION
        p->fMetalsDot() = 0.0;
        p->fMFracOxygenDot() = 0.0;
        p->fMFracIronDot() = 0.0;
#endif /* DIFFUSION */
#ifdef MHD
        p->BDot() = 0.0;
        p->divB() = 0.0;
        p->curlB() = 0.0;
        p->BCleanDot() = 0.0;
#endif
#ifdef CHECKQUALITY
        p->E0() = 0.0;
#endif
	    }
	}

/* Cached copies of particle */
void PressureSmoothParams::initSmoothCache(GravityParticle *p)
{

	if (p->rung >= activeRung) {
	    p->mumax() = 0.0;
#ifdef DTADJUST
            p->dtNew() = FLT_MAX;
#endif
            p->PdV() = 0.0;
            p->uDotPdV() = 0.0;
            p->uDotDiff() = 0.0;
            p->uDotAV() = 0.0;
	    p->treeAcceleration = 0.0;
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
	p->fDivv_PdV() = 0.0;
#endif
#ifdef CORRPARTITION
#ifdef CORRPARTITION_ENTROPY_CLEANING
	p->duErrDot() = 0.0;
#endif
#endif
#ifdef SPIN
        p->LerrDot() = 0.0;
#endif
#ifdef DIFFUSION
	    p->fMetalsDot() = 0.0;
	    p->fMFracOxygenDot() = 0.0;
	    p->fMFracIronDot() = 0.0;
#endif /* DIFFUSION */
#ifdef MHD
      p->BDot() = 0.0;
      p->divB() = 0.0;
      p->curlB() = 0.0;
      p->BCleanDot() = 0.0;
#endif
#ifdef CHECKQUALITY
            p->E0() = 0.0;
#endif
	    }
	}

void PressureSmoothParams::combSmoothCache(GravityParticle *p1,
					  ExternalSmoothParticle *p2)
{
	if (p1->rung >= activeRung) {
            p1->PdV() += p2->PdV;
            p1->uDotPdV() += p2->uDotPdV;
            p1->uDotDiff() += p2->uDotDiff;
            p1->uDotAV() += p2->uDotAV;
	    if (p2->mumax > p1->mumax())
		p1->mumax() = p2->mumax;
	    p1->treeAcceleration += p2->treeAcceleration;
#ifdef DIFFUSION
	    p1->fMetalsDot() += p2->fMetalsDot;
	    p1->fMFracOxygenDot() += p2->fMFracOxygenDot;
	    p1->fMFracIronDot() += p2->fMFracIronDot;
#endif /* DIFFUSION */
#ifdef SPIN
	p1->LerrDot() += p2->LerrDot;
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
	p1->fDivv_PdV() += p2->fDivv_PdV;
#endif
#ifdef CORRPARTITION
#ifdef CORRPARTITION_ENTROPY_CLEANING
	p1->duErrDot() += p2->duErrDot;
#endif
#endif
#ifdef MHD
      p1->BDot() += p2->BDot;
      p1->divB() += p2->divB;
      p1->curlB() += p2->curlB;
      p1->BCleanDot() += p2->BCleanDot;
#endif
#ifdef CHECKQUALITY
            p1->E0() += p2->E0;
#endif
	    }
#ifdef DTADJUST
        // All neighbors get their rungs adjusted.
        if (p2->dtNew < p1->dtNew())
            p1->dtNew() = p2->dtNew;
#endif
	}

/// The loop invariants of the faces with centre p (see PressFaceCentre).
void PressureSmoothParams::pressureCentre(GravityParticle *p, PressFaceCentre &c)
{
    c.p = p;
    c.P = p->PoverRho2()*p->fDensity*p->fDensity;
#ifdef MHD
    /* Recover the physical B from whichever variable is being evolved */
    c.BField = BFromEvolved(p->BPred(), p->fDensity);
    c.B2 = dot(c.BField,c.BField);
    /* Physical cleaning speed / a, as gasoline's chp */
    c.ch = fch*cleanWaveSpeed(p->vSig(), p->fDensity)/a;
#endif
    c.ph = 0.5 * p->fBall;
    c.phCour = c.ph/faceOpFac(p);  /* Courant length (faceOpFac) */
    c.ih2 = invH2(p);
    c.fNorm = M_1_PI*c.ih2/c.ph;
    c.fNorm1 = M_1_PI*c.ih2*c.ih2/c.ph;	/* converts to physical u */
    c.vFac = 1./(a*a); /* converts v to xdot */
#ifdef CORRPARTITION
    c.fDivvC = p->fDivvCGradH();
    c.cpa = NULL;
#else
    c.fDivvC = 1.0;
#endif
    c.S = NULL;
#ifdef PHYSVISC
    {
    /* Navier-Stokes stress tau = rho f [eta S + (xi - 2/3 eta) div v I],
     * with S = 2 e from the strain rate e of the pre-force pass.  f = 1:
     * eta and xi are kinematic viscosities.  PHYSALPHA: f = c^2/Omega with
     * the Kepler Omega = R_cyl^(-3/2) (GM = 1 at the origin), so that eta
     * is the alpha of nu = alpha c H. */
#ifdef PHYSALPHA
    const double R = sqrt(p->position.x*p->position.x
                          + p->position.y*p->position.y);
    const double f = p->c()*p->c()*R*sqrt(R);
#else
    const double f = 1.0;
#endif
    const Vector3D<double> &e = p->dvdxD();
    const double divv = e.x + e.y + e.z;
    const double rhof = p->fDensity*f;
    const double bulk = rhof*(dPhysViscXi - 2.0/3.0*dPhysViscEta)*divv;
    c.tauD = (2.0*rhof*dPhysViscEta)*e + Vector3D<double>(bulk, bulk, bulk);
    c.tauOD = (2.0*rhof*dPhysViscEta)*p->dvdxOD();
    const double nu = f*dPhysViscEta;
    c.dtPhysVisc = nu > 0.0 ? dtFacDiffusion*0.5*c.ph*c.ph/nu : HUGE_VAL;
    }
#endif
#ifdef MHD
    c.vMag = (iMagDiffSpeed == 1) ? sqrt(alfvenSpeed2(p->BPred(), p->fDensity))
                                  : p->vSig();
    const double Bcrit = p->PoverRho2()*p->fDensity*p->fDensity/(0.5*c.B2);
    c.Bfac = Bcrit < 1.0 ? 1.0 : (Bcrit < 2.0 ? 2.0 - Bcrit : 0.0);
    c.dtClean = c.ch > 0.0
        ? dtFacCourant*c.phCour/(a*2.0*c.ch*sqrt(psiRhoFac(p->fDensity)))
        : HUGE_VAL;
#endif
}

/// Terms of an active p that are not pair sums: the Hubble sinks and the
/// cleaning decay.
void PressureSmoothParams::pressureOwnTerms(GravityParticle *p,
                                            const PressFaceCentre &c)
{
    /* Hubble cooling as a per-particle sink, du/dt = -3H P/rho, rather than
     * pairwise through dv.dr: the pairwise form relies on
     * -sum_b m_b/rho_b r_ab.grad W = 3 and so inherits the particle disorder,
     * whereas the comoving density already assumes drho/dt = -3H rho.  As
     * gasoline, and as the B and psi Hubble terms below. */
    if (p->rung >= activeRung) {
        double duHubble = 3.0*H*p->PoverRho2()*p->fDensity;
        p->PdV() -= duHubble;
        p->uDotPdV() -= duHubble;
#ifdef HYPCOND
        /* kappa/(rho c^2) of the part of kappa that Q carries; a^2 from the
         * comoving kappa, rho and lengths */
        p->fTauCond() = a*a*dThermalCondTau
            *(p->fThermalCond() - p->fThermalCondDir(a))
            /(p->fDensity*p->c()*p->c());
#endif
    }
#ifdef MHD
      if (p->rung >= activeRung) {
        p->BCleanDot() -= p->BCleanPred()*psidecfac*c.ch*sqrt(psiRhoFac(p->fDensity))/c.ph+0.5*H*p->BCleanPred();
#ifdef MHD_ENERGYDEBUG
        // the damping takes psi's energy m psi^2/(2 rho) at the rate 2 kappa;
        // the kicks integrate this power into eDebug
        const double kappa = psidecfac*c.ch*sqrt(psiRhoFac(p->fDensity))/c.ph;
        const double psi = cleanFromEvolved(p->BCleanPred(), p->fDensity);
        p->eDebugRate() = kappa*p->mass*psi*psi/p->fDensity;
#endif
      }
      if (p->rung >= activeRung) {
        p->BDot() -= 0.5*H*p->BPred();
      }
#endif
}


/// Loads the neighbour side of the faces with nn[idx[l]] into lane l of T;
/// the lanes from n on repeat the last neighbour with zero mass.
template <class T>
static inline __attribute__((always_inline)) void
loadPressFaceQ(PressFaceQ<T> &q, const pqSmoothNode *nn, const int *idx,
               int n)
{
    auto node = [&](int l) -> const pqSmoothNode & {
        return nn[idx[l < n ? l : n - 1]];
    };
    auto sca = [&](auto f) {
        return laneGen<T>([&](int l) { return f(node(l)); });
    };
    auto vec = [&](auto f) {
        return Vector3D<T>(laneGen<T>([&](int l) { return f(node(l)).x; }),
                           laneGen<T>([&](int l) { return f(node(l)).y; }),
                           laneGen<T>([&](int l) { return f(node(l)).z; }));
    };
    q.fDist2 = sca([](const pqSmoothNode &m) { return m.fKey; });
    q.dx = vec([](const pqSmoothNode &m) { return m.dx; });
    q.mass = laneGen<T>([&](int l) {
        return l < n ? double(node(l).p->mass) : 0.0;
    });
    q.fDensity = sca([](const pqSmoothNode &m) { return m.p->fDensity; });
    q.vSig = sca([](const pqSmoothNode &m) { return m.p->vSig(); });
#if defined(CHECKQUALITY) || defined(SPIN) || defined(DIFFUSIONPRICE) \
    || defined(HYPCOND)
    q.fBall = sca([](const pqSmoothNode &m) { return m.p->fBall; });
#endif
#ifdef HYPCOND
    q.c = sca([](const pqSmoothNode &m) { return m.p->c(); });
#endif
#ifdef FEEDBACKDIFFLIMIT
    q.fTimeCoolIsOffUntil = sca([](const pqSmoothNode &m) {
        return m.p->fTimeCoolIsOffUntil(); });
#endif
#ifdef SPIN
    q.LerrPred = vec([](const pqSmoothNode &m) { return m.p->LerrPred(); });
#ifdef ISPH
    q.IgrD = vec([](const pqSmoothNode &m) { return m.p->IgrD(); });
    q.IgrOD = vec([](const pqSmoothNode &m) { return m.p->IgrOD(); });
#endif
#endif
#if (defined(DIFFUSION) && !defined(NODIFFUSIONTHERMAL)) \
    || defined(CORRPARTITION_ENTROPY_CLEANING)
    q.uPred = sca([](const pqSmoothNode &m) { return m.p->uPred(); });
#endif
#ifdef CORRPARTITION
    q.fDensityQ = sca([](const pqSmoothNode &m) { return m.p->fDensityQ(); });
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
    q.sErrPred = sca([](const pqSmoothNode &m) { return m.p->sErrPred(); });
#endif
    q.vPred = vec([](const pqSmoothNode &m) { return m.p->vPred(); });
#ifdef RECONSTRUCTION
    q.dvdxD = vec([](const pqSmoothNode &m) { return m.p->dvdxD(); });
    q.dvdxOD = vec([](const pqSmoothNode &m) { return m.p->dvdxOD(); });
#ifdef DIFFUSIONPRICE
    q.dudxD = vec([](const pqSmoothNode &m) { return m.p->dudxD(); });
#endif
#ifdef MHD
    q.dBdxD = vec([](const pqSmoothNode &m) { return m.p->dBdxD(); });
    q.dBdxUOD = vec([](const pqSmoothNode &m) { return m.p->dBdxUOD(); });
    q.dBdxLOD = vec([](const pqSmoothNode &m) { return m.p->dBdxLOD(); });
#endif
#endif
#ifdef DIFFUSION
    q.diff = sca([](const pqSmoothNode &m) { return m.p->diff(); });
    q.fMetals = sca([](const pqSmoothNode &m) { return m.p->fMetals(); });
    q.fMFracOxygen = sca([](const pqSmoothNode &m) { return m.p->fMFracOxygen(); });
    q.fMFracIron = sca([](const pqSmoothNode &m) { return m.p->fMFracIron(); });
#ifdef SUPERBUBBLE
    q.fThermalCond = sca([](const pqSmoothNode &m) { return m.p->fThermalCond(); });
#endif
#endif
#ifdef MHD
    q.BPred = vec([](const pqSmoothNode &m) { return m.p->BPred(); });
#endif
#if defined(MHD) || defined(DIFFUSIONPRICE)
    q.PoverRho2 = sca([](const pqSmoothNode &m) { return m.p->PoverRho2(); });
#endif
#ifdef CORRPARTITION_AV
    q.S = sca([](const pqSmoothNode &m) { return m.p->CullenAlpha(); });
#endif
}

/**
 * @brief The pressure face of centre p (c) with the neighbour q, or with one
 * neighbour per SIMD lane (T = SimdDouble): what the face adds to p (tp) and
 * to q (tq), the pair time step dt and absmu (0 where there is no
 * viscosity).  The caller applies them according to p's and q's activity.
 * With the one-sided kernel the pressure, viscous and magnetic terms of
 * both particles are those of p's face (p's h, matrix and pressure
 * weighting), so q's PdV, AV heating, induction and cleaning terms are
 * zero and not computed.
 */
template <class T>
inline __attribute__((always_inline)) void
PressureSmoothParams::pressureFaceV(const PressFaceCentre &c,
                                    const PressFaceQ<T> &q,
                                    PressTermsP<T> &tp, PressTermsQ<T> &tq,
                                    T &dt, T &absmu)
{
    GravityParticle *p = c.p;
    const double ph = c.ph, ih2 = c.ih2, fNorm1 = c.fNorm1, vFac = c.vFac;
    const Vector3D<T> &dx = q.dx;
    const T r2 = q.fDist2*ih2;
    T rs1 = DKERNEL(r2, kernel);
    rs1 *= fNorm1;
#ifdef CORRPARTITION
    const double fDivvC = c.fDivvC;
    // We calculate volume partition here to avoid additional resmooth.
    if (c.cpa && p->rung >= activeRung)
        tp.cpa.accum(q.mass, q.fDensityQ, p->fDensityQ(),
                     KERNEL(r2, kernel)*c.fNorm, dx.x/ph, dx.y/ph, dx.z/ph,
                     sigma, sigmaLim);
#else
    constexpr double fDivvC = 1.0;
#endif
#ifdef ISPH
    // Linear corrected gradients.
    const Vector3D<double> IgrD = p->IgrD(), IgrOD = p->IgrOD();
    const Vector3D<T> dxterm(dx.x*IgrD.x+dx.y*IgrOD.x+dx.z*IgrOD.z,
                             dx.x*IgrOD.x+dx.y*IgrD.y+dx.z*IgrOD.y,
                             dx.x*IgrOD.z+dx.y*IgrOD.y+dx.z*IgrD.z);
#else
    const Vector3D<T> dxterm = dx;
#endif
    /* Diffusive fluxes update both p and q from this single loop, so each
     * pair is counted twice once q's own loop is included; the 0.5 counts
     * it once.  Matches gasoline's drterm2avg (smoothfcn.c, ONESIDED). */
    const double dxdotdxterm = 0.5;
    /* The diffusion face A_pq,diff = V_p V_diff,qp grad_p W_pq, with the
     * volume V_diff,qp = 2 m_q/(rho_p + rho_q) and the plain kernel gradient
     * rs1 dx (no ISPH matrix, f_corr or sigma_f): it reproduces the classic
     * Brookshaw weights.  In the face-area Laplacian (eq. 31) p takes
     * (2/V_p) (f_q - f_p) (r_qp.A_pq,diff)/r^2 = 2 (f_p - f_q) aDiffP, and q
     * the opposite flux with aDiffQ = V_diff,pq rs1, so m_p f_p + m_q f_q is
     * conserved.  The diffusion terms (thermal, metals, resistivity, entropy
     * cleaning) are their coefficient times (f_p - f_q) times this face. */
    const T aDiff = rs1*2/(p->fDensity + q.fDensity);
    const T aDiffP = aDiff*q.mass;
    const T aDiffQ = aDiff*p->mass;
    const Vector3D<T> dv = vFac*(Vector3D<T>(p->vPred()) - q.vPred);
#if defined(DIFFUSION) && !defined(NODIFFUSIONTHERMAL)
    const T du = p->uPred() - q.uPred;
#endif
#ifdef MHD
    const Vector3D<T> BP(c.BField);
    const Vector3D<T> BQ = BFromEvolved(q.BPred, q.fDensity);
    const Vector3D<T> dB = BP - BQ;
    Vector3D<T> dBrec = dB;
#endif
    /* ISPH-projected dv.dr, peculiar, for PdV, the induction and the
     * density evolution; the Hubble flow enters those as per-particle sinks.
     * The AV takes the plain dv.dx with the Hubble flow (dvdotdrAV0, and
     * dvdotdrAV after the reconstruction) for its switch, work and force. */
    const T dvdotdrB = dot(dv, dxterm);
    const T dvdotdrAV0 = dot(dv, dx) + q.fDist2*H;
    T dvdotdrAV = dvdotdrAV0;
#ifdef RECONSTRUCTION
    {
    /* Pairwise linear reconstruction of the velocity and B differences
     * (SlopeLimiter.h), in the sign convention of dx = x_p - x_q.
     * dvdxD/dvdxOD hold the symmetric strain tensor, so dvrec is only valid
     * in its dx-projection.  dvdotdrAV is bounded by the unreconstructed
     * dv.dx, sign and magnitude.  B is limited componentwise, as gasoline's
     * RECONB; the overshoot guard keeps dB2 = dBrec.dB >= 0, i.e. the
     * resistive heating positive. */
    const Vector3D<T> vrecP = -gradDotDx(p->dvdxD(), p->dvdxOD(), dx);
    const Vector3D<T> vrecQ =  gradDotDx(q.dvdxD, q.dvdxOD, dx);
    const Vector3D<T> dvrec = reconstructDiff(dv, vrecP, vrecQ, dx);
    dvdotdrAV = dot(dvrec, dx) + q.fDist2*H;
    matchSign(dvdotdrAV, dvdotdrAV0);
    clampMagnitude(dvdotdrAV, dvdotdrAV0);
#ifdef MHD
    const Vector3D<T> BrecP = -gradDotDx(p->dBdxD(), p->dBdxUOD(), p->dBdxLOD(), dx);
    const Vector3D<T> BrecQ =  gradDotDx(q.dBdxD, q.dBdxUOD, q.dBdxLOD, dx);
    dBrec = reconstructDiffComponentwise(dB, BrecP, BrecQ);
    limitOvershoot(dBrec, dB);
#endif
    }
#endif
    /* p's face with q, the area A_pq = f_corr,p V_p V_sigma_f,qp G_pq
     * (eq. 38) with the corrected kernel gradient G_pq = C_p grad_p W_pq(h_p)
     * = rs1 dxterm.  p is the paper's a and q its b: dx = x_p - x_q = r_ab
     * = -r_ba, A_pq = A_ab, and q's own face gives A_qp = A_ba.  p's and q's
     * terms take A_pq/m_p and A_pq/m_q (aP, aQ), which stay finite where
     * m_q = 0 (the padding lanes).  igDensity = V_p V_sigma_f,qp/(m_p m_q). */
    const T igDensity = volumeSigma(1.0, p->fDensity, q.fDensity, sigmaF)/p->fDensity;
    const T aFac = fDivvC*igDensity*rs1;
    const Vector3D<T> aP = (aFac*q.mass)*dxterm;
    const Vector3D<T> aQ = (aFac*p->mass)*dxterm;
#ifdef ISPH_STIFF_DT
    if (c.S) {
        /* grad grad W = fNorm1 (DKERNEL I + DDKERNEL dx dx / h^2), with the
         * weight of p's own face: P/rho^2 (+ B^2/2 rho^2) times m_q */
        T w = c.P*igDensity;
#ifdef MHD
        w += 0.5*c.B2*igDensity;
#endif
        w *= q.mass;
        w = select(q.fDist2 > 0.0, w, T(0.0));
        const T wI = w*rs1;
        const T wD = w*fNorm1*DDKERNEL(r2, kernel)*ih2;
        tp.S[0] = wI + wD*dx.x*dx.x;
        tp.S[1] = wI + wD*dx.y*dx.y;
        tp.S[2] = wI + wD*dx.z*dx.z;
        tp.S[3] = wD*dx.x*dx.y;
        tp.S[4] = wD*dx.y*dx.z;
        tp.S[5] = wD*dx.z*dx.x;
    }
    else
        for (int k = 0; k < 6; ++k) tp.S[k] = 0.0;
#endif
#ifdef MHD
    const T dB2 = dot(dBrec, dB);
    const T dBdotdr = dot(dB, dxterm);
    /* q's tensile correction factor (p's is c.Bfac) */
    const T BcritQ = q.PoverRho2*q.fDensity*q.fDensity/(0.5*dot(BQ, BQ));
    const T BfacQ = select(BcritQ < 1.0, T(1.0),
                           select(BcritQ < 2.0, T(2.0 - BcritQ), T(0.0)));
#endif
    /* Courant and artificial viscosity terms */
    const double vSigP = p->vSig();
    dt = dtFacCourant*c.phCour/(2.0*vmax(T(vSigP), q.vSig));
    const auto bAV = dvdotdrAV < 0.0;
    /* mu multiply by a to be consistent with physical c */
    absmu = select(bAV, T(-dvdotdrAV*a/sqrt(select(bAV, q.fDist2, T(1.0)))),
                   T(0.0));
#ifdef CORRPARTITION_AV
    /* The switch: the pair's S = (S_p+S_q)/2 takes alpha from dAlphaMin
     * (S=0) to dConstAlpha (S=1), and beta in proportion to alpha.  A
     * minimum above dConstAlpha (-alpha 0) would invert the switch, and with
     * dConstAlpha = 0 beta keeps its constant value (no 0/0). */
    const T Spq = 0.5*(T(p->CullenAlpha()) + q.S);
    const double alphaMinPQ = std::min(dAlphaMin, alpha);
    const T alphaPQ = bVariableAlpha ? T(alpha - (alpha - alphaMinPQ)*(1.0 - Spq))
                                     : T(alpha);
    const T betaPQ = (bVariableAlpha && alpha > 0.0) ? T(beta*(alphaPQ/alpha))
                                                     : T(beta);
#else
    const double alphaPQ = alpha, betaPQ = beta;
#endif
    const T Avisc = select(bAV, T(alphaPQ*(vSigP + q.vSig)), T(0.0));
    T Bvisc = select(bAV, T(betaPQ*1.5*absmu), T(0.0));
    Bvisc = select(dvdotdrAV0 > 0.0 || dvdotdrAV > 0.0, T(0.0), Bvisc);
    const T dtVisc = dtFacCourant*c.phCour/(0.625*(vSigP + q.vSig)
                                      + 0.375*(Avisc + fabs(Bvisc)));
    dt = select(bAV && dtVisc < dt, dtVisc, dt);
    const T visc = select(bAV, T((Avisc + Bvisc)*absmu/(p->fDensity + q.fDensity)),
                          T(0.0));
#ifdef MHD
    /* Cleaning wave time step (infinite with the cleaning off) */
    dt = vmin(dt, T(c.dtClean));
    /* Artificial resistivity (gasoline's MHDRESISTIVITY_ALT), the sum of
     * three channels, each scaled by its dMagDiff* coefficient: a linear
     * signal-speed term, the subgrid turbulent diffusivity diff(), and a
     * shock term gated like the AV beta term.  The linear channel's speed
     * is the Alfven speed with iMagDiffSpeed 1 (Price 2012; Hopkins &
     * Raives 2016), so a weak field that is only advected gets almost no
     * resistivity, else the magnetosonic vSig. */
    T etaB;  /* the resistivity on the diffusion face */
    {
#ifdef CORRPARTITION
    const T rhoavg = sqrt(p->fDensity*q.fDensity);
#else
    const T rhoavg = 0.5*(p->fDensity + q.fDensity);
#endif
    const T havrg = sqrt(q.fDist2);
    T Bterm = beta*fabs(dvdotdrAV);
    Bterm = select(dvdotdrAV0 > 0.0 || dvdotdrAV > 0.0, T(0.0), Bterm);
    const T vMagQ = (iMagDiffSpeed == 1)
        ? T(sqrt(alfvenSpeed2(q.BPred, q.fDensity))) : q.vSig;
    const T vSigAvg = 0.5*(c.vMag + vMagQ);
    const T kappaLin = havrg*vSigAvg/a;
#ifdef DIFFUSION
    const T kappaTurb = 0.5*(p->diff() + q.diff);
#else
    const T kappaTurb = 0.0;  /* diff() is only computed with DIFFUSION */
#endif
    /* the pair weight 2 m_q/rhoavg^2 over V_diff,qp */
#ifdef CORRPARTITION_AV
    /* the switch on the linear channel alone, from dMagDiffLinMin (S=0) */
    const T magLin = bVariableAlpha
        ? T(dMagDiffLin - (dMagDiffLin - dMagDiffLinMin)*(1.0 - Spq)) : T(dMagDiffLin);
#else
    const double magLin = dMagDiffLin;
#endif
    etaB = (magLin*kappaLin + dMagDiffTurb*kappaTurb
            + dMagDiffShock*Bterm)*(p->fDensity + q.fDensity)/(rhoavg*rhoavg);
    const T diffBturb = 2.0*dMagDiffTurb*kappaTurb/(rhoavg*rhoavg);
    T vSigBdt = magLin*vSigAvg;
    const auto bH = havrg > 0.0;
    vSigBdt = select(bH, T(vSigBdt + dMagDiffShock*a*Bterm
                           /select(bH, havrg, T(1.0))), vSigBdt);
    const auto bTurb = diffBturb > 0.0;
    const T dtTurb = dtFacDiffusion*ph*ph
        /(select(bTurb, diffBturb, T(1.0))*p->fDensity*q.fDensity);
    dt = select(bTurb && dtTurb < dt, dtTurb, dt);
    const auto bLin = vSigBdt > 0.0;
    const T dtLin = dtFacCourant*ph/(2.0*select(bLin, vSigBdt, T(1.0)));
    dt = select(bLin && dtLin < dt, dtLin, dt);
    }
#endif
    /* Diffusion terms (harmonic mean of the coefficients) */
#ifdef DIFFUSION
#ifdef BAROTROPIC
    const double ufactor = 0.0;
#else
    const double ufactor = 1.0;
#endif
#ifdef CORRPARTITION_AV
    /* The shock conduction on the constant beta: the switch acts on the
     * AV and the resistivity only. */
    T BviscC = select(bAV, T(beta*1.5*absmu), T(0.0));
    BviscC = select(dvdotdrAV0 > 0.0 || dvdotdrAV > 0.0, T(0.0), BviscC);
    const T dShockCond = ufactor*sqrt(q.fDist2)*BviscC/a; // m^2/s
#else
    const T dShockCond = ufactor*sqrt(q.fDist2)*Bvisc/a; // m^2/s
#endif
    const T diffSum = (p->diff() + q.diff + 2.0*dShockCond);
#ifdef FEEDBACKDIFFLIMIT
    // no diffusion of feedback energy while either particle's cooling is off
    const auto bNoDiff = diffSum == 0.0
        || vmax(T(p->fTimeCoolIsOffUntil()), q.fTimeCoolIsOffUntil) > dTime;
#else
    const auto bNoDiff = diffSum == 0.0;
#endif
    const T diffBase = select(bNoDiff, T(0.0),
                              T(4.0*(p->diff() + dShockCond)*(q.diff + dShockCond)
                                /select(bNoDiff, T(1.0), diffSum)));
    const T diffMetalsBase = dMetalDiffusionCoeff*diffBase;
#ifndef NODIFFUSIONTHERMAL
#ifdef DIFFUSIONPRICE
    /* Price's signal speed of the pressure jump, on the reconstructed du;
     * no time step limit */
    T durec = du;
#ifdef RECONSTRUCTION
    {
    const T urecP = -gradDotDx(Vector3D<T>(p->dudxD()), dx);
    const T urecQ =  gradDotDx(q.dudxD, dx);
    durec = reconstructDiff(du, urecP, urecQ, dx);
    limitOvershoot(durec, du);
    }
#endif
    /* q's face weight V_q V_sigma_f,pq/(m_q m_p) */
    const T igDensityQ = volumeSigma(1.0, q.fDensity, p->fDensity, sigmaF)/q.fDensity;
    const T PoverRho2Q = q.PoverRho2*q.fDensity*q.fDensity*igDensityQ;
    const T irhobar = 2/(p->fDensity + q.fDensity);
    const T vsig = sqrt(fabs(PoverRho2Q*q.fDensity*q.fDensity
                             - c.P*igDensity*p->fDensity*p->fDensity)*irhobar);
    const T diffu = dThermalDiffusionCoeff*0.5*(ph + q.fBall*0.5)*vsig*durec;
#else
    const T kappaTh = dThermalDiffusionCoeff*diffBase;
    const T diffTh = 2*kappaTh/(p->fDensity + q.fDensity);
#ifdef SUPERBUBBLE
    /* Harmonic average coeff */
    const T dThermalCondSum = p->fThermalCond() + q.fThermalCond;
    const auto bNoCond = dThermalCondSum <= 0.0;
    const T dThermalCond = select(bNoCond, T(0.0),
        T(4*p->fThermalCond()*q.fThermalCond
          /(select(bNoCond, T(1.0), dThermalCondSum)*p->fDensity*q.fDensity)));
    const auto bCond = dThermalCond > 0.0;
#ifdef HYPCOND
    /* Hyperbolic conduction.  The pair's kappa, the harmonic mean, up to
     * rho c h/2 (the smaller of the two) conducts directly, as the parabolic
     * form: there its time step is no shorter than the flux's, and it sees
     * the differences between neighbours that the two first derivatives of
     * the flux form miss.  The rest goes through the heat flux Q,
     * du/dt = -div Q/rho, which relaxes to -kappa grad u in the time
     * tau = dThermalCondTau kappa/(rho c^2) (kick and drift) and so
     * propagates at cHyp = c/sqrt(dThermalCondTau).  Here p's target
     * -kappa grad u, the ISPH gradient from p's own faces only; the
     * divergence of Q is below.  The time step of the flux is the parabolic
     * one with kappa/rho -> h cHyp. */
    const T kappaCond = 0.5*dThermalCond*p->fDensity*q.fDensity;
    const T kappaDir = vmin(kappaCond, T((0.5/a)
        *vmin(T(p->fDensity*p->c()*ph), T(q.fDensity*q.c*0.5*q.fBall))));
    const T kappaFlux = kappaCond - kappaDir;
    tp.QCondTarget = (kappaFlux*volumeSigma(q.mass, p->fDensity, q.fDensity, sigmaF)
                      *rs1*du)*dxterm;
    const T dThermalCondDir = 2*kappaDir/(p->fDensity*q.fDensity);
    T dtCond = dtFacDiffusion*ph*ph
        /(select(bCond, dThermalCondDir, T(1.0))*p->fDensity);
    const T dtFlux = T(dtFacDiffusion*a*ph*sqrt(dThermalCondTau)/p->c());
    dtCond = select(kappaFlux > 0.0 && dtFlux < dtCond, dtFlux, dtCond);
#else
    const T &dThermalCondDir = dThermalCond;
    const T dtCond = dtFacDiffusion*ph*ph
        /(select(bCond, dThermalCond, T(1.0))*p->fDensity);
#endif
    dt = select(bCond && dtCond < dt, dtCond, dt);
#else
    const T dThermalCondDir = 0.0;
#endif
    const auto bTh = diffTh > 0.0;
    const T dtTh = dtFacDiffusion*ph*ph/(select(bTh, diffTh, T(1.0))*p->fDensity);
    dt = select(bTh && dtTh < dt, dtTh, dt);
    /* the conduction's pair weight m_q/(rho_p rho_q) over V_diff,qp */
    const T diffu = (kappaTh + 0.5*(p->fDensity + q.fDensity)*dThermalCondDir)*du;
#endif
#endif
    const T diffMetals = diffMetalsBase*(p->fMetals() - q.fMetals);
    const T diffMetalsOxygen = diffMetalsBase*(p->fMFracOxygen() - q.fMFracOxygen);
    const T diffMetalsIron = diffMetalsBase*(p->fMFracIron() - q.fMFracIron);
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
    {
        auto vexp = [](const T &x) {
            return laneApply(x, [](double v) { return exp(v); }); };
        const T kappa = (dtFacDiffusion/dtFacCourant)*ph*vmax(T(vSigP), q.vSig);
        const T dt_uErr = dtFacDiffusion*ph*ph/(2.0*kappa);
        const double uErrPredp = p->uPred()*(exp(-p->sErrPred()) - 1.0);
        const T uErrPredq = q.uPred*(vexp(-q.sErrPred) - 1.0);
        const T duErrDiff = uErrPredq - uErrPredp;
        const T sDiff = q.sErrPred - p->sErrPred();
        const T uErrmaxp = p->uPred()*(vexp(sDiff) - 1.0);
        const T uErrmaxq = q.uPred*(vexp(-sDiff) - 1.0);
        const T limiter = vmin(fabs(uErrmaxp), fabs(uErrmaxq));
        const T sign_e = select(duErrDiff > 0.0, T(1.0), T(-1.0));
        const T duErrEff = sign_e*vmin(fabs(duErrDiff), limiter);
        /* the pair weight m_q/(2 sqrt(rho_p rho_q)) over V_diff,qp */
        T flux = kappa*duErrEff*(p->fDensity + q.fDensity)
            /(4.0*sqrt(p->fDensity*q.fDensity));
        flux = select(flux*(p->uPred() - q.uPred) < 0.0, T(0.0), flux);
        tp.duErrDot = 0.5*flux*aDiffP*dxdotdxterm;
        tq.duErrDot = -(0.5*flux*aDiffQ*dxdotdxterm);
        dt = select(dt_uErr < dt, dt_uErr, dt);
    }
#endif
#ifdef SPIN
    /* Stress term from spin (p's face for both particles).  It is off
     * unless it transfers kinetic to thermal energy on both faces of the
     * pair, so that the entropy stays positive definite. */
    Vector3D<T> dw;
    T tauspin, etaS;
    {
    const double etarp = 0.25*p->fDensity*vSigP/(dtFacCourant*ph);
    const T etarq = 0.25*q.fDensity*q.vSig/(dtFacCourant*(q.fBall*0.5));
    dw = 0.5*(Vector3D<T>(p->LerrPred()) + q.LerrPred);
    tauspin = vmin(T(0.25*p->fDensity/(2*etarp)), T(0.25*q.fDensity/(2*etarq)));
#ifdef ISPH
    const Vector3D<T> dxtermq(dx.x*q.IgrD.x+dx.y*q.IgrOD.x+dx.z*q.IgrOD.z,
                              dx.x*q.IgrOD.x+dx.y*q.IgrD.y+dx.z*q.IgrOD.y,
                              dx.x*q.IgrOD.z+dx.y*q.IgrOD.y+dx.z*q.IgrD.z);
#else
    const Vector3D<T> &dxtermq = dx;
#endif
    const Vector3D<T> cp = cross(dxterm, dw);
    const T spindivv = dot(cp, dv);
    const T spindivvq = dot(cross(dxtermq, dw), dv);
    const auto bOff = spindivv <= 0.0 || spindivvq <= 0.0;
    tauspin = select(bOff, T(FLT_MAX), tauspin);
    etaS = select(bOff, T(0.0), T(etarp));
    }
#endif

    /* What the faces add to p and to q.  The diffusion terms (thermal,
     * metals, resistivity, entropy cleaning) are on the diffusion face, the
     * others on A_pq. */
    T PdVP = 0.0, uDotDiffP = 0.0, PdVQ = 0.0, uDotDiffQ = 0.0;
#ifdef DIFFUSION
#ifndef NODIFFUSIONTHERMAL
    const T diffuP = diffu*aDiffP*dxdotdxterm;
    const T diffuQ = diffu*aDiffQ*dxdotdxterm;
    PdVP += diffuP;
    uDotDiffP += diffuP;
    PdVQ -= diffuQ;
    uDotDiffQ -= diffuQ;
#ifdef HYPCOND
    /* The divergence of the heat flux (gasoline's one-sided form): p's Q on
     * p's face without f_corr, out of p and into q.  Only where the pair's
     * kappa has a part for the flux: a hot p's Q would otherwise heat or
     * drain a neighbour that conducts little or nothing.  No check that it
     * runs from hot to cold: that breaks the balance of in and outflow in a
     * smooth wave, where Q is still large when the gradient vanishes. */
    {
    const T QdotA = select(kappaFlux > 0.0,
        T(dot(Vector3D<T>(p->QCondPred()), dxterm)*igDensity*rs1), T(0.0));
    PdVP -= QdotA*q.mass;
    uDotDiffP -= QdotA*q.mass;
    PdVQ += QdotA*p->mass;
    uDotDiffQ += QdotA*p->mass;
    }
#endif
#endif
    tp.fMetalsDot = diffMetals*aDiffP*dxdotdxterm;
    tp.fMFracOxygenDot = diffMetalsOxygen*aDiffP*dxdotdxterm;
    tp.fMFracIronDot = diffMetalsIron*aDiffP*dxdotdxterm;
    tq.fMetalsDot = -(diffMetals*aDiffQ*dxdotdxterm);
    tq.fMFracOxygenDot = -(diffMetalsOxygen*aDiffQ*dxdotdxterm);
    tq.fMFracIronDot = -(diffMetalsIron*aDiffQ*dxdotdxterm);
#endif
    /* The AV as an effective pressure on the plain face (C_p = I), Pav
     * A0_pq = 0.5 visc m_p m_q grad_p W_pq: the dv.dx that switches it on
     * is the one it works on, so it never cools; on the ISPH face A_pq the
     * projection dv.(C_p dx) can have the other sign.  No f_corr, and the
     * 0.5 shares the pair's viscosity between its two faces. */
    const T Pav = 0.5*visc/(fDivvC*igDensity);
    const Vector3D<T> aPav = (aFac*q.mass)*dx;
    const Vector3D<T> aQav = (aFac*p->mass)*dx;
    /* Pressure work (eq. 41) and AV heating on the faces of the momentum,
     * so that kinetic plus thermal energy is conserved; the AV heating
     * includes the Hubble flow. */
    const T dvdotaP = dot(dv, aP);
    const T presPdV = c.P*dvdotaP;
    const T avPdV = Pav*(dot(dv, aPav) + H*dot(dx, aPav));
    tp.uDotPdV = presPdV;
    tp.uDotAV = avPdV;
    PdVP += presPdV;
    PdVP += avPdV;
    /* Momentum (eq. 40): P_p A_pq + Pav A0_pq, for both particles, and so
     * p's magnetic stress; only the tensile correction has q's factor and
     * field. */
    Vector3D<T> accP = c.P*aP + Pav*aPav;
    Vector3D<T> accQ = c.P*aQ + Pav*aQav;
#ifdef PHYSVISC
    /* The viscous stress on the same face: P I - tau, p's tau dotted into
     * A_pq for both particles, and its work on p, as the pressure's. */
    const Vector3D<T> tauaP = gradDotDx(c.tauD, c.tauOD, aP);
    accP -= tauaP;
    accQ -= gradDotDx(c.tauD, c.tauOD, aQ);
    const T viscPdV = -dot(tauaP, dv);
    PdVP += viscPdV;
    tp.uDotAV += viscPdV;
    dt = vmin(dt, T(c.dtPhysVisc));
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
    /* rho_p v_pq.A_pq/V_p (eq. 39) */
    tp.fDivv_PdV = p->fDensity*p->fDensity*dvdotaP;
#endif
#ifdef MHD
    // Magnetic pressure and tension, B^2/2 A_pq - B (B.A_pq)
    const T BdotaP = dot(BP, aP);
    const T BdotaQ = dot(BP, aQ);
    accP += 0.5*c.B2*aP - BP*BdotaP;
    accQ += 0.5*c.B2*aQ - BP*BdotaQ;
    // Tensile instability correction
    accP += c.Bfac*BP*BdotaP;
    accQ += BfacQ*BQ*BdotaQ;
    // Induction eq.  divTermCoeff() = (1-n) drops the B(div v) term for
    // B/rho, halves it for B/sqrt(rho); bDotRhoFac() = rho^(1-n).
    const double rhoFacP = bDotRhoFac(p->fDensity);
    const T rhoFacQ = bDotRhoFac(q.fDensity);
    tp.BDot = (divTermCoeff()*BP*dvdotaP - dv*BdotaP)*rhoFacP;
    // MHD artificial resistivity
    const T resP = 0.5*etaB*dB2*aDiffP*dxdotdxterm;
    const T resQ = 0.5*etaB*dB2*aDiffQ*dxdotdxterm;
    PdVP -= resP;
    uDotDiffP -= resP;
    PdVQ -= resQ;
    uDotDiffQ -= resQ;
    tp.BDot += rhoFacP*etaB*dBrec*aDiffP*dxdotdxterm;
    // MHD cleaning, Tricco & Price 2016: psi on the face without f_corr
    const double psiP = p->BCleanPred()*c.ch*psiRhoFac(p->fDensity)/fDivvC;
    tp.BDot -= rhoFacP*psiP*aP;
    tq.BDot = rhoFacQ*psiP*aQ - rhoFacQ*etaB*dBrec*aDiffQ*dxdotdxterm;
    // The psi source (div B and psi div v), div B and curl B take the
    // gradients' volume V_sigma_f,qp = m_q/rho_sigma_f, as grad psi above
    const T rNormQ = rs1*q.mass;
    const T rhoSigmaF = densitySigma(p->fDensity, q.fDensity, sigmaF);
    tp.BCleanDot = (c.ch*dBdotdr + psiDivvCoeff()*p->BCleanPred()*dvdotdrB)
        *rNormQ/rhoSigmaF;
    tp.divB = dBdotdr*rNormQ/rhoSigmaF;
    tp.curlB = cross(dB, dxterm)*rNormQ/rhoSigmaF;
#endif
#ifdef SPIN
    // p's spin stress on the face without f_corr
    const Vector3D<T> spinP = (etaS/fDivvC)*cross(dw, aP);
    accP += spinP;
    accQ += (etaS/fDivvC)*cross(dw, aQ);
    const T spinPdV = dot(spinP, dv);
    PdVP += spinPdV;
    tp.uDotAV += spinPdV;
#endif
    tp.acc = a*accP;
    tq.acc = a*accQ;
#ifdef SPIN
    tp.LerrDot = 0.5*cross(dx, tp.acc);
    tq.LerrDot = 0.5*cross(dx, tq.acc);
    dt = select(tauspin < dt, tauspin, dt);
#endif
#ifdef CHECKQUALITY
    // E0: the momentum equation with P = 1 (its components summed), times
    // rho h of the particle: zero for an exact partition of unity of the
    // gradients.  p's face for both particles.
    tp.E0 = (aP.x + aP.y + aP.z)*p->fDensity*0.5*p->fBall;
    tq.E0 = (aQ.x + aQ.y + aQ.z)*q.fDensity*0.5*q.fBall;
#endif
    tp.PdV = PdVP;
    tp.uDotDiff = uDotDiffP;
    tq.PdV = PdVQ;
    tq.uDotDiff = uDotDiffQ;
}

/// s += t
template <class T>
static inline __attribute__((always_inline)) void
addPressTerms(PressTermsP<T> &s, const PressTermsP<T> &t)
{
    s.acc += t.acc;
    s.PdV += t.PdV;
    s.uDotPdV += t.uDotPdV;
    s.uDotAV += t.uDotAV;
    s.uDotDiff += t.uDotDiff;
#ifdef DIFFUSION
    s.fMetalsDot += t.fMetalsDot;
    s.fMFracOxygenDot += t.fMFracOxygenDot;
    s.fMFracIronDot += t.fMFracIronDot;
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
    s.fDivv_PdV += t.fDivv_PdV;
#endif
#ifdef CORRPARTITION
    s.cpa.add(t.cpa);
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
    s.duErrDot += t.duErrDot;
#endif
#ifdef HYPCOND
    s.QCondTarget += t.QCondTarget;
#endif
#ifdef CHECKQUALITY
    s.E0 += t.E0;
#endif
#ifdef SPIN
    s.LerrDot += t.LerrDot;
#endif
#ifdef MHD
    s.BDot += t.BDot;
    s.curlB += t.curlB;
    s.BCleanDot += t.BCleanDot;
    s.divB += t.divB;
#endif
#ifdef ISPH_STIFF_DT
    for (int k = 0; k < 6; ++k) s.S[k] += t.S[k];
#endif
}

/// Adds lane l of the face terms t to the neighbour q.
template <class T>
static inline void addPressTermsQ(GravityParticle *q, const PressTermsQ<T> &t,
                                  int l)
{
    q->treeAcceleration += Vector3D<double>(laneAt(t.acc.x, l), laneAt(t.acc.y, l),
                                            laneAt(t.acc.z, l));
    q->PdV() += laneAt(t.PdV, l);
    q->uDotDiff() += laneAt(t.uDotDiff, l);
#ifdef DIFFUSION
    q->fMetalsDot() += laneAt(t.fMetalsDot, l);
    q->fMFracOxygenDot() += laneAt(t.fMFracOxygenDot, l);
    q->fMFracIronDot() += laneAt(t.fMFracIronDot, l);
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
    q->duErrDot() += laneAt(t.duErrDot, l);
#endif
#ifdef CHECKQUALITY
    q->E0() += laneAt(t.E0, l);
#endif
#ifdef SPIN
    q->LerrDot() += Vector3D<double>(laneAt(t.LerrDot.x, l),
                                     laneAt(t.LerrDot.y, l),
                                     laneAt(t.LerrDot.z, l));
#endif
#ifdef MHD
    q->BDot() += Vector3D<double>(laneAt(t.BDot.x, l), laneAt(t.BDot.y, l),
                                  laneAt(t.BDot.z, l));
#endif
}

/**
 * @brief p's own faces (centre c) with its neighbours within r2Max, on SIMD
 * lanes.  Scatter (bGather false): each face adds to p and q and sets both
 * particles' mumax and dtNew.  Gather: the faces add to the active p and
 * set the dtNew of an inactive q (atomic).
 * Flattened: GCC does not inline the Vector3D operators on SIMD vectors
 * in a function this large, and passes the vectors through memory.
 */
template <bool bGather>
__attribute__((flatten)) void
PressureSmoothParams::pressureOwnFaces(PressFaceCentre &c, int nSmooth,
                                            pqSmoothNode *nnList, double r2Max)
{
    GravityParticle *p = c.p;
    const bool bPActive = p->rung >= activeRung;
    /* The neighbours that make a face with p.  A pair at the kernel edge
     * (r >= 2h, zero weight) is not a face: the neighbour list keeps pairs
     * up to RESMOOTH_SEARCH_EPS beyond the ball but the node tests do not,
     * so whether the walk finds such a pair depends on the node geometry;
     * it would only add time step terms. */
    static thread_local std::vector<int> idx;
    if ((int)idx.size() < nSmooth) idx.resize(nSmooth);
    int n = 0;
    for (int i = 0; i < nSmooth; ++i) {
        if (!bPActive && nnList[i].p->rung < activeRung) continue;
        if (nnList[i].fKey > r2Max) continue;
        if (nnList[i].fKey*c.ih2 >= 4.0*(1.0 - 1e-12)) continue;
        idx[n++] = i;
    }
    PressTermsP<SimdDouble> sum{};
    double mumax = p->mumax();
    double dtNew = HUGE_VAL;
    for (int j = 0; j < n; j += simdDoubleWidth) {
        PressFaceQ<SimdDouble> fq;
        loadPressFaceQ(fq, nnList, &idx[j], n - j);
        PressTermsP<SimdDouble> tp;
        PressTermsQ<SimdDouble> tq;
        SimdDouble dt, absmu;
        pressureFaceV(c, fq, tp, tq, dt, absmu);
        addPressTerms(sum, tp);
        const int nLanes = std::min(simdDoubleWidth, n - j);
        for (int l = 0; l < nLanes; ++l) {
            GravityParticle *q = nnList[idx[j + l]].p;
            const double dtl = laneAt(dt, l), mu = laneAt(absmu, l);
            if (mu > mumax) mumax = mu;
            dtNew = std::min(dtNew, std::min(dtl, double(4*q->dt)));
            if (bGather) {
#ifdef DTADJUST
                if (q->rung < activeRung)
                    atomicMin(q->dtNew(), std::min(dtl, double(4*p->dt)));
#endif
            }
            else {
                if (mu > q->mumax()) q->mumax() = mu;
                if (q->rung >= activeRung) addPressTermsQ(q, tq, l);
#ifdef DTADJUST
                if (dtl < q->dtNew()) q->dtNew() = dtl;
                if (4*p->dt < q->dtNew()) q->dtNew() = 4*p->dt;
#endif
            }
        }
    }
    if (mumax > p->mumax()) p->mumax() = mumax;
#ifdef DTADJUST
    if (dtNew < p->dtNew()) p->dtNew() = dtNew;
#endif
#ifdef ISPH_STIFF_DT
    if (c.S)
        for (int k = 0; k < 6; ++k) c.S[k] += laneSum(sum.S[k]);
#endif
#ifdef CORRPARTITION
    if (c.cpa) sum.cpa.addTo(*c.cpa);
#endif
    if (!bPActive) return;
    p->treeAcceleration -= laneSum(sum.acc);
    p->PdV() += laneSum(sum.PdV);
    p->uDotPdV() += laneSum(sum.uDotPdV);
    p->uDotAV() += laneSum(sum.uDotAV);
    p->uDotDiff() += laneSum(sum.uDotDiff);
#ifdef DIFFUSION
    p->fMetalsDot() += laneSum(sum.fMetalsDot);
    p->fMFracOxygenDot() += laneSum(sum.fMFracOxygenDot);
    p->fMFracIronDot() += laneSum(sum.fMFracIronDot);
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
    p->fDivv_PdV() -= laneSum(sum.fDivv_PdV);
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
    p->duErrDot() += laneSum(sum.duErrDot);
#endif
#ifdef HYPCOND
    p->QCondTarget() += laneSum(sum.QCondTarget);
#endif
#ifdef CHECKQUALITY
    p->E0() -= laneSum(sum.E0);
#endif
#ifdef SPIN
    p->LerrDot() += laneSum(sum.LerrDot);
#endif
#ifdef MHD
    p->BDot() += laneSum(sum.BDot);
    p->curlB() += laneSum(sum.curlB);
    p->BCleanDot() += laneSum(sum.BCleanDot);
    p->divB() -= laneSum(sum.divB);
#endif
}


void PressureSmoothParams::fcnSmooth(GravityParticle *p, int nSmooth,
                    pqSmoothNode *nnList)
{
    if (iGather != PRESSURE_SCATTER) {
        fcnSmoothGather(p, nSmooth, nnList);
        return;
    }
    if(nSmooth < 2) {
        CkPrintf("nSmooth %d ,iOrder %d fball %f ",nSmooth,p->iOrder,p->fBall);
        CkError("WARNING: lonely SPH particle\n");
        return;
    }
    PressFaceCentre c;
    pressureCentre(p, c);
    pressureOwnTerms(p, c);

#ifdef CORRPARTITION2

/* //Idea on how to adjust self-bias when using varying masses (discrete and continous), get a smoothed estimate of mass from neighbour and scale self-bias to account for it (high mass particles has a bias for higher density and vice versa)
   if (p->rung >= activeRung) {
   double msmooth=0.0;
   double Q1 = 0.0;
   for(i=0;i<nSmooth;++i) {
       q = nnList[i].p;
       if ((p->rung < activeRung) && (q->rung < activeRung)) continue;
       double fDist2 = nnList[i].fKey;
       r2 = fDist2*ih2;
       rs = KERNEL(r2, kernel)*fNorm1*ph*ph;
       
       if (p->rung >= activeRung) {
       msmooth += (q->mass/q->fDensity) * q->mass * rs * 2.0;
       Q1 += (q->mass/q->fDensity) * rs * 2.0;
       }
}
mnorm = pow(msmooth/p->mass,0.1);

//  CkPrintf("pmass %f, massmooth %f ratio %f Q1 %f \n",p->mass,msmooth,mnorm,Q1);
}
*/
#endif
#ifdef CORRPARTITION
CorrPartition cpa;
c.cpa = &cpa;
#endif
#ifdef ISPH_STIFF_DT
    /* Stiffness of p's own-face force a_p = -sum_q w_q C_p grad W_pq: moving p
     * changes each grad W by its Hessian, so -da_p/dr_p = C_p S_p with
     * S_p = sum_q w_q grad grad W_pq. Summed here, with the same neighbours and
     * h as the matrix, so no particle storage is needed. */
    const bool bStiff = dEtaStiff > 0.0 && p->rung >= activeRung;
    double S[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (bStiff) c.S = S;
#endif
    pressureOwnFaces<false>(c, nSmooth, nnList, HUGE_VAL);
#ifdef ISPH_STIFF_DT
    if (bStiff) {
        /* omega^2 of p's own faces, with p's factors (fDivvC) and the comoving
         * factors of the kick (aFac) and the drift (vFac); dt <= dEtaStiff/omega */
        double omega2 = c.fDivvC*a*c.vFac
            *maxEigCS(p->IgrD(), p->IgrOD(), S);
        if (omega2 > 0.0) {
            double dtStiff = dEtaStiff/sqrt(omega2);
            if (dtStiff < p->dtNew()) p->dtNew() = dtStiff;
        }
    }
#endif
#ifdef CORRPARTITION
   if (p->rung >= activeRung) cpa.setQterm(p, nSmooth, nSmoothMin, sigma);
#endif
}

/**
 * @brief Gather pressure pass of an active p (PRESSURE_GATHER): p's own faces
 * (q in p's ball) and the faces of the neighbours q whose ball holds p, added
 * to p, and the pair time steps written to the inactive q.  The faces are the
 * scatter's: a face centred on q only if q is marked (TYPE_NbrOfACTIVE), as
 * the scatter runs only the marked particles, so the sums equal the
 * scatter's to round-off.  (A neighbour whose only active lies exactly on its
 * ball edge, at zero kernel weight, is not marked.)  With bFrozenHalo
 * nothing but the actives is marked, and a face is centred on every gas q
 * whose ball holds p.  With CORRPARTITION p's partition update sums over p's
 * own faces, as in the scatter.
 */
void PressureSmoothParams::fcnSmoothGather(GravityParticle *p, int nSmooth,
                                           pqSmoothNode *nnList)
{
    const double dSearchEps = RESMOOTH_SEARCH_EPS;  // as the walk's ball test
    const double r2Own = (p->fBall*p->fBall)*(1.+dSearchEps);
    int nOwn = 0;
    for (int i = 0; i < nSmooth; ++i)
        if (nnList[i].fKey <= r2Own) nOwn++;
    // As the scatter, a lonely p has no faces of its own.
    const bool bOwn = nOwn >= 2;
    if (!bOwn) {
        CkPrintf("nSmooth %d ,iOrder %d fball %f ",nOwn,p->iOrder,p->fBall);
        CkError("WARNING: lonely SPH particle\n");
    }
    PressFaceCentre c;
    pressureCentre(p, c);
    if (bOwn) pressureOwnTerms(p, c);
#ifdef CORRPARTITION
    CorrPartition cpa;
    if (bOwn) c.cpa = &cpa;
#endif
#ifdef ISPH_STIFF_DT
    const bool bStiff = bOwn && dEtaStiff > 0.0 && p->rung >= activeRung;
    double S[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (bStiff) c.S = S;
#endif
    PressFaceCentre cq;
    if (bOwn) pressureOwnFaces<true>(c, nSmooth, nnList, r2Own);
    for (int i = 0; i < nSmooth; ++i) {
        GravityParticle *q = nnList[i].p;
        const double fDist2 = nnList[i].fKey;
#ifdef CORR_MARK_CHECK
        if (!bFrozenHalo && p->rung >= activeRung && TYPETest(q, TYPE_GAS)
            && !TYPETest(q, TYPE_NbrOfACTIVE)) {
            if (fDist2 < p->fBall*p->fBall)
                corrMarkMiss(0, p, q, fDist2);
            if (fDist2 <= q->fBallMax()*q->fBallMax())
                corrMarkMiss(1, p, q, fDist2);
            }
#endif
        if (q != p && TYPETest(q, bFrozenHalo ? TYPE_GAS : TYPE_NbrOfACTIVE)
            && fDist2 <= (q->fBall*q->fBall)*(1.+dSearchEps)) {
            pressureCentre(q, cq);
            if (fDist2*cq.ih2 >= 4.0*(1.0 - 1e-12)) continue;
            /* q's face with p: p is its neighbour side (all terms), q gets
             * the time step if inactive */
            pqSmoothNode nodeP;
            nodeP.fKey = fDist2;
            nodeP.dx = -nnList[i].dx;
            nodeP.p = p;
            const int i0 = 0;
            PressFaceQ<double> fp;
            loadPressFaceQ(fp, &nodeP, &i0, 1);
            PressTermsP<double> tq;
            PressTermsQ<double> tp;
            double dt, absmu;
            pressureFaceV(cq, fp, tq, tp, dt, absmu);
            if (absmu > p->mumax()) p->mumax() = absmu;
            if (p->rung >= activeRung) addPressTermsQ(p, tp, 0);
#ifdef DTADJUST
            if (dt < p->dtNew()) p->dtNew() = dt;
            if (4*q->dt < p->dtNew()) p->dtNew() = 4*q->dt;
            if (q->rung < activeRung)
                atomicMin(q->dtNew(), std::min(dt, 4*p->dt));
#endif
        }
    }
#ifdef CORRPARTITION
    if (bOwn && p->rung >= activeRung) cpa.setQterm(p, nOwn, nSmoothMin, sigma);
#endif
#ifdef ISPH_STIFF_DT
    if (bStiff) {
        double omega2 = c.fDivvC*a*c.vFac
            *maxEigCS(p->IgrD(), p->IgrOD(), S);
        if (omega2 > 0.0) {
            double dtStiff = dEtaStiff/sqrt(omega2);
            if (dtStiff < p->dtNew()) p->dtNew() = dtStiff;
        }
    }
#endif
}

/*
 * Static divergence cleaning (see Main::divBClean).
 */
#ifdef MHD
/// p->BDot() += dB.  The B pass uses other ranks' particles in place
/// (bLocalInPlace()), so several threads may add to one.
static inline void addBDot(GravityParticle *p, const Vector3D<double> &dB)
{
    atomicAdd(p->BDot().x, dB.x);
    atomicAdd(p->BDot().y, dB.y);
    atomicAdd(p->BDot().z, dB.z);
}
#endif

#ifdef MHD
/// The psi update of the cleaning's staggered step (with the energy it
/// changes for MHD_ENERGYDEBUG)
static inline void divBCleanPsiStep(GravityParticle *p, double dt)
{
#ifdef MHD_ENERGYDEBUG
    auto ePsi = [&]() { const double s = cleanFromEvolved(p->BClean(), p->fDensity);
                        return 0.5*p->mass*s*s/p->fDensity; };
    const double eBefore = ePsi();
#endif
    p->BClean() += p->BCleanDot()*dt;
    p->BCleanPred() += p->BCleanDot()*dt;
#ifdef MHD_ENERGYDEBUG
    p->eDebug() += eBefore - ePsi();
#endif
    }
#endif

int DivBCleanSmoothParams::isSmoothActive(GravityParticle *p)
{
    return (TYPETest(p, TYPE_NbrOfACTIVE));
    }

void DivBCleanSmoothParams::initSmoothParticle(GravityParticle *p)
{
#ifdef MHD
    // Each mode clears only what it computes, so divB survives mode 1.  The
    // psi step clears BDot before mode 1, since other ranks may add to it
    // before this piece starts the pass.
    if (iMode == 0 && p->rung >= activeRung) {
        p->BCleanDot() = 0.0;
        p->divB() = 0.0;
        }
#endif
    }

void DivBCleanSmoothParams::initSmoothCache(GravityParticle *p)
{
#ifdef MHD
    if (p->rung >= activeRung) {
        p->BDot() = 0.0;
        p->BCleanDot() = 0.0;
        p->divB() = 0.0;
        }
#endif
    }

void DivBCleanSmoothParams::combSmoothCache(GravityParticle *p1,
                                            ExternalSmoothParticle *p2)
{
#ifdef MHD
    if (p1->rung >= activeRung) {
        addBDot(p1, p2->BDot);
        p1->BCleanDot() += p2->BCleanDot;
        p1->divB() += p2->divB;
        }
#endif
    }

#ifdef MHD
/*
 * Static cleaning speed / a of one particle: c_h boosted by f >= 1 so that the
 * particle's cleaning Courant step equals the global minimum dCleanDtMin,
 * capped by dCleanOverMax.
 */
static inline double staticCleanSpeed(GravityParticle *p, double fDivvC,
                                      double dCleanCourant, double dCleanDtMin,
                                      double dCleanOverMax, double a)
{
    double f = (dCleanCourant*0.5*p->fBall/(2.0*fDivvC*p->vSig()))/dCleanDtMin;
    if (f > dCleanOverMax) f = dCleanOverMax;
    if (f < 1.0) f = 1.0;
    return f*cleanWaveSpeed(p->vSig(), p->fDensity)/a;
}
#endif

#ifdef MHD
/// The statistics of the cleaning (TreePiece::divBCleanStats()) per PE: max
/// h|div B|/|B|, -min sub-step, max F, then the sums of h|div B|/|B|, gas,
/// F > 2, non-finite gas, V s^2 and V s d (s the psi source, d psi or the
/// Chebyshev direction), the magnetic energy, V B and V |B|; the first
/// DIVB_STATS_NMAX by max
enum { DIVB_STATS_N = 14 };
struct alignas(64) DivBStatsPe { double d[DIVB_STATS_N]; };
static DivBStatsPe divBStatsPe[SMOOTHPROF_MAXPE];
static void divBStatsReset(double *d)
{
    for (int k = 0; k < DIVB_STATS_N; ++k) d[k] = 0.0;
    d[1] = -FLT_MAX;
    }

/// Adds active gas particle p, its div B complete, to the statistics d
static inline void divBStatsAdd(double *d, GravityParticle *p,
                                double dtFacCourant)
{
    d[4] += 1.0;
    const double opFac = faceOpFac(p);
    if (opFac > d[2]) d[2] = opFac;
    if (opFac > 2.0) d[5] += 1.0;
    Vector3D<double> BField = BFromEvolved(p->BPred(), p->fDensity);
    double B2 = dot(BField, BField);
    double h = 0.5*p->fBall;
    if (!std::isfinite(B2) || !std::isfinite(p->divB())
        || !std::isfinite(p->BClean()) || !std::isfinite(p->vSig()))
        d[6] += 1.0;
    if (B2 > 0.0) {
        double err = h*fabs(p->divB())/sqrt(B2);
        d[3] += err;
        if (err > d[0]) d[0] = err;
        }
    if (p->vSig() > 0.0) {
        double dt = dtFacCourant*h*p->divBCleanPhi()/(2.0*opFac*p->vSig());
        if (-dt > d[1]) d[1] = -dt;
        }
    const double V = p->mass/p->fDensity;
    const double sv = cleanFromEvolved(p->BCleanDot(), p->fDensity);
    d[7] += V*sv*sv;
    d[8] += V*sv*cleanFromEvolved(p->BCleanPred(), p->fDensity);
    d[9] += 0.5*V*B2;
    d[10] += V*BField.x;
    d[11] += V*BField.y;
    d[12] += V*BField.z;
    d[13] += V*sqrt(B2);
    }

void DataManager::divBCleanStatsCollect(const CkCallback& cb)
{
    double d[DIVB_STATS_N];
    divBStatsReset(d);
    for (int ip = 0; ip < std::min(CkMyNodeSize(), SMOOTHPROF_MAXPE); ++ip) {
        double *e = divBStatsPe[ip].d;
        for (int k = 0; k < DIVB_STATS_N; ++k)
            d[k] = (k < DIVB_STATS_NMAX) ? std::max(d[k], e[k]) : d[k] + e[k];
        divBStatsReset(e);
        }
    contribute(DIVB_STATS_N*sizeof(double), d, divBStatsReduction, cb);
    }

/// One-time reset of the per-PE statistics (zero is not their start)
static bool divBStatsInit = [] {
    for (int ip = 0; ip < SMOOTHPROF_MAXPE; ++ip)
        divBStatsReset(divBStatsPe[ip].d);
    return true;
    }();
#endif

void DivBCleanSmoothParams::fcnSmooth(GravityParticle *p, int nSmooth,
                                      pqSmoothNode *nnList)
{
#ifdef MHD
    SmoothProfTimer prof(SP_FCN);
    GravityParticle *q;
    double ph = 0.5*p->fBall;
    double ih2 = invH2(p);
    double fNorm1 = M_1_PI*ih2*ih2/ph;
#ifdef CORRPARTITION
    double fDivvCp = p->fDivvCGradH();
#else
    double fDivvCp = 1.0;
#endif
    double chp = staticCleanSpeed(p, faceOpFac(p)/p->divBCleanPhi(), dCleanCourant,
                                  dCleanDtMin, dCleanOverMax, a);
    if (iMode == 2) {
        /* Coupling loads per sub-step.  The cleaning conserves sum V (B^2 +
         * chi^2) (V = m/rho, chi = psi sqrt(psiRhoFac)), and in those
         * variables p's loop couples chi_p to B_q with kappa_p A_pq
         * sqrt(V_p/V_q) (kappa_p = chp sqrt(psiRhoFac): p's speed, A_pq the
         * div B weight of q) and to B_p with kappa_p sum_q A_pq.  Times the
         * sub-step, p's row (its own couplings) collects in its BDot.y and
         * each column (what a particle receives, its own diagonal
         * included) in BDot.x. */
        if (p->rung < activeRung) return;
        const double kdt = chp*sqrt(psiRhoFac(p->fDensity))*dCleanDtMin;
        const double Vp = p->mass/p->fDensity;
        Vector3D<double> aSum = 0.0;
        double rowOff = 0.0;
        for (int i = 0; i < nSmooth; ++i) {
            q = nnList[i].p;
            double r2 = nnList[i].fKey*ih2;
            double rq = DKERNEL(r2, kernel)*fNorm1*q->mass;
            Vector3D<double> dx = nnList[i].dx;
            Vector3D<double> dxterm = dx;
#ifdef ISPH
            dxterm.x = (dx.x*p->IgrD().x+dx.y*p->IgrOD().x+dx.z*p->IgrOD().z);
            dxterm.y = (dx.x*p->IgrOD().x+dx.y*p->IgrD().y+dx.z*p->IgrOD().y);
            dxterm.z = (dx.x*p->IgrOD().z+dx.y*p->IgrOD().y+dx.z*p->IgrD().z);
#endif
            double igDensity2p = volumeSigma(1.0, p->fDensity, q->fDensity, sigmaF)/p->fDensity;
            Vector3D<double> A = fDivvCp*rq*igDensity2p*p->fDensity*dxterm;
            aSum += A;
            const double e = kdt*sqrt(dot(A, A))*sqrt(Vp*q->fDensity/q->mass);
            rowOff += e;
            if (q != p && q->rung >= activeRung)
                addBDot(q, Vector3D<double>(e, 0.0, 0.0));
            }
        const double g = kdt*sqrt(dot(aSum, aSum));
        addBDot(p, Vector3D<double>(g, g + rowOff, 0.0));
        return;
        }
    if (iMode == 3) {
        /* every particle that couples to a column above dLoadMax slows by
         * the excess, so no column (nor row) stays above it; each
         * neighbour's column arrives in BPred.x for this pass */
        if (p->rung < activeRung) return;
        double cMax = p->divBLoad();
        for (int i = 0; i < nSmooth; ++i)
            cMax = std::max(cMax, (double) nnList[i].p->BPred().x);
        if (cMax > dLoadMax)
            p->divBCleanPhi() = std::min((double) p->divBCleanPhi(), dLoadMax/cMax);
        return;
        }
    /* psi is read only by p's own pass B, and BDot is already clear (the
     * B step clears it), so the psi step can come here */
    if (iMode == 1 && dPsiStep > 0.0 && p->rung >= activeRung)
        divBCleanPsiStep(p, dPsiStep);
    /* the Chebyshev solver's direction, read likewise only by p's pass B */
    if (iMode == 1 && dDirBeta >= 0.0 && p->rung >= activeRung)
        p->BCleanPred() = p->BCleanDot() + dDirBeta*p->BCleanPred();
    Vector3D<double> pBField = BFromEvolved(p->BPred(), p->fDensity);

    /* parabolic damping */
    if (iMode == 0 && p->rung >= activeRung)
        p->BCleanDot() -= p->BCleanPred()*dCleanSigma*chp*sqrt(psiRhoFac(p->fDensity))/ph;
    Vector3D<double> pBDot = 0.0;  /* mode 1: p's own sum, added once below */

    for (int i = 0; i < nSmooth; ++i) {
        q = nnList[i].p;
        if ((p->rung < activeRung) && (q->rung < activeRung)) continue;
        double r2 = nnList[i].fKey*ih2;
        double rs1 = DKERNEL(r2, kernel)*fNorm1;
        double rq = rs1*q->mass;
        double rp = rs1*p->mass;
        Vector3D<double> dx = nnList[i].dx;
        Vector3D<double> dxterm = dx;
#ifdef ISPH
        dxterm.x = (dx.x*p->IgrD().x+dx.y*p->IgrOD().x+dx.z*p->IgrOD().z);
        dxterm.y = (dx.x*p->IgrOD().x+dx.y*p->IgrD().y+dx.z*p->IgrOD().y);
        dxterm.z = (dx.x*p->IgrOD().z+dx.y*p->IgrOD().y+dx.z*p->IgrD().z);
#endif
        /* p's kernel only: the one-sided kernel has no q terms */
        double igDensity2p = volumeSigma(1.0, p->fDensity, q->fDensity, sigmaF)/p->fDensity;
        if (iMode == 0) {
            Vector3D<double> dB = pBField - BFromEvolved(q->BPred(), q->fDensity);
            double dBdotdr = dot(dB, dxterm);
            if (p->rung >= activeRung) {
                p->BCleanDot() += fDivvCp*chp*dBdotdr*rq*igDensity2p*p->fDensity; /* psi source from div B */
                p->divB() -= fDivvCp*dBdotdr*rq*igDensity2p*p->fDensity;
                }
            }
        else {
            /* grad psi pair term, shared by p and q so the pair stays conservative */
            Vector3D<double> gpsi = p->BCleanPred()*chp*psiRhoFac(p->fDensity)*igDensity2p*dxterm;
            gpsi *= fDivvCp;
            if (p->rung >= activeRung)
                pBDot -= bDotRhoFac(p->fDensity)*gpsi*rq;
            if (q->rung >= activeRung)
                addBDot(q, bDotRhoFac(q->fDensity)*gpsi*rp);
            }
        }
    if (iMode == 1 && p->rung >= activeRung)
        addBDot(p, pBDot);
    if (bStats && iMode == 0 && p->rung >= activeRung)
        divBStatsAdd(divBStatsPe[CkMyRank()].d, p, dCleanCourant);
#endif
}

#ifdef MHD
/// What modes 0 and 1 read of a distinct neighbour of a piece and, in mode 1,
/// what they add to it: one cache line
struct alignas(64) CleanNbr {
    double x, y, z;  ///< position with the periodic offset
    double w;        ///< mass/rho^sigmaF, the neighbour's part of m_q V^sigma_qp
    double f[3];     ///< mode 0: B; mode 1: the sum of its BDot terms
};
#endif

/*
 * Modes 0 and 1 of fcnSmooth() for the particles iFirst to iLast of a piece:
 * the same sums, in another order.  A neighbour is in some 60 of the lists,
 * so it is read once into a table of this PE (64 B per distinct neighbour of
 * the piece, used again for the next piece), and in mode 1 what the pairs add
 * to it is summed there and added to the particle once, atomically.
 */
bool DivBCleanSmoothParams::fcnSmoothSavedRange(TreePiece *tp,
                                                const SavedNbrLists &s,
                                                int iFirst, int iLast)
{
#ifdef MHD
    if (iMode > 1 || activeRung > 0) return false;
    const int nNbr = s.distinct();
    int64_t nPairs = 0;
    for (int i = iFirst; i <= iLast; ++i) nPairs += s.count(i);
    if (nPairs < 4*(int64_t) nNbr) return false;  // few lists of a large piece
    SmoothProfTimer prof(SP_FCN);
    static thread_local std::vector<CleanNbr> table;
    if ((int) table.size() < nNbr) table.resize(nNbr);
    CleanNbr *t = table.data();
    for (int k = 0; k < nNbr; ++k) {
        // the particles are scattered in memory: fetch them ahead
        if (k + 16 < nNbr) __builtin_prefetch(s.entry(k + 16));
        if (k + 8 < nNbr) __builtin_prefetch(&s.entry(k + 8)->BPred());
        GravityParticle *q = s.entry(k);
        const Vector3D<double> x = s.entryPosition(k);
        t[k].x = x.x;
        t[k].y = x.y;
        t[k].z = x.z;
        t[k].w = q->mass/powFacQV(q->fDensity, sigmaF);
        const Vector3D<double> B = (iMode == 0)
            ? BFromEvolved(q->BPred(), q->fDensity) : Vector3D<double>(0.0);
        t[k].f[0] = B.x;
        t[k].f[1] = B.y;
        t[k].f[2] = B.z;
        }
    GravityParticle *part = tp->getParticles();
    auto range = [&](auto wide) {
    for (int i = iFirst; i <= iLast; ++i) {
        const int n = s.count(i);
        if (n == 0) continue;  // no gas: a gas particle finds itself
        GravityParticle *p = &part[i];
        if (!isSmoothActive(p)) continue;
        initSmoothParticle(p);
        const auto *idx = [&] {
            if constexpr (decltype(wide)::value) return s.wideIndex(s.first(i));
            else return s.index(s.first(i));
            }();
        const double ph = 0.5*p->fBall;
        const double ih2 = invH2(p);
#ifdef CORRPARTITION
        const double fDivvCp = p->fDivvCGradH();
#else
        const double fDivvCp = 1.0;
#endif
        const double chp = staticCleanSpeed(p, faceOpFac(p)/p->divBCleanPhi(), dCleanCourant,
                                            dCleanDtMin, dCleanOverMax, a);
        // f_p times p's part of the volume and of the kernel gradient
        const double cp = fDivvCp*M_1_PI*ih2*ih2/ph/powFacQV(p->fDensity, 1.0 - sigmaF);
        const Vector3D<double> xp(p->position);
        const Vector3D<double> pB = BFromEvolved(p->BPred(), p->fDensity);
        double kp = 0.0;
        if (iMode == 1) {
            if (dPsiStep > 0.0)
                divBCleanPsiStep(p, dPsiStep);
            if (dDirBeta >= 0.0)
                p->BCleanPred() = p->BCleanDot() + dDirBeta*p->BCleanPred();
            kp = p->BCleanPred()*chp*psiRhoFac(p->fDensity)*cp/p->fDensity;
            }
        const double kpm = kp*p->mass;
        double sum = 0.0;               // mode 0: sum_q m_q H_pq.(B_p - B_q)
        Vector3D<double> pSum = 0.0;    // mode 1: sum_q m_q H_pq
        // the pairs j .. j + width - 1, one per lane of T
        auto pairs = [&](auto tag, int j, auto &sumT, auto &pSumT) {
            typedef decltype(tag) T;
            const auto *id = idx + j;
            auto lane = [&](double CleanNbr::*m) {
                return laneGen<T>([&](int l) { return t[id[l]].*m; }); };
            const Vector3D<T> dx(T(xp.x) - lane(&CleanNbr::x),
                                 T(xp.y) - lane(&CleanNbr::y),
                                 T(xp.z) - lane(&CleanNbr::z));
            const T dk = DKERNEL(T(dot(dx, dx)*ih2), kernel);
#ifdef ISPH
            const Vector3D<T> dxt(dx.x*p->IgrD().x + dx.y*p->IgrOD().x + dx.z*p->IgrOD().z,
                                  dx.x*p->IgrOD().x + dx.y*p->IgrD().y + dx.z*p->IgrOD().y,
                                  dx.x*p->IgrOD().z + dx.y*p->IgrOD().y + dx.z*p->IgrD().z);
#else
            const Vector3D<T> dxt = dx;
#endif
            const T dkw = dk*lane(&CleanNbr::w);
            if (iMode == 0) {
                auto f = [&](int c) {
                    return laneGen<T>([&](int l) { return t[id[l]].f[c]; }); };
                sumT += dkw*((T(pB.x) - f(0))*dxt.x + (T(pB.y) - f(1))*dxt.y
                             + (T(pB.z) - f(2))*dxt.z);
                }
            else {
                pSumT += dxt*dkw;
                const Vector3D<T> g = dxt*T(dk*kpm);
                for (int l = 0; l < (int)(sizeof(T)/sizeof(double)); ++l) {
                    double *f = t[id[l]].f;
                    f[0] += laneAt(g.x, l);
                    f[1] += laneAt(g.y, l);
                    f[2] += laneAt(g.z, l);
                    }
                }
            };
        SimdDouble sumV = 0.0;
        Vector3D<SimdDouble> pSumV(SimdDouble(0.0), SimdDouble(0.0), SimdDouble(0.0));
        int j = 0;
        for (; j + simdDoubleWidth <= n; j += simdDoubleWidth)
            pairs(SimdDouble(0.0), j, sumV, pSumV);
        for (; j < n; ++j)
            pairs(0.0, j, sum, pSum);
        sum += laneSum(sumV);
        pSum += laneSum(pSumV);
        if (iMode == 0) {
            p->BCleanDot() += chp*cp*sum
                - p->BCleanPred()*dCleanSigma*chp*sqrt(psiRhoFac(p->fDensity))/ph;
            p->divB() -= cp*sum;
            if (bStats)
                divBStatsAdd(divBStatsPe[CkMyRank()].d, p, dCleanCourant);
            }
        else
            addBDot(p, pSum*(-bDotRhoFac(p->fDensity)*kp));
        }
        };
    if (s.wide())
        range(std::true_type());
    else
        range(std::false_type());
    if (iMode == 1)
        for (int k = 0; k < nNbr; ++k) {
            const Vector3D<double> g(t[k].f[0], t[k].f[1], t[k].f[2]);
            if (g.x == 0.0 && g.y == 0.0 && g.z == 0.0) continue;
            GravityParticle *q = s.entry(k);
            addBDot(q, g*(bDotRhoFac(q->fDensity)/powFacQV(q->fDensity, sigmaF)));
            }
    return true;
#else
    return false;
#endif
    }

/*
 * Staggered update of the static divergence cleaning (gasoline
 * pkdDivBCleanStep): iWhat 0 clears BDot and BCleanDot and drops the saved
 * neighbour lists, 1 advances psi and clears BDot, 2 advances B and clears
 * BDot, 5 does 2 and sets vSig from the new B.  Chebyshev solver: the search
 * direction takes psi's place in BCleanPred; 3 sets it to BCleanDot +
 * dt*direction and clears BDot, 2 moves B along it (dt the step), 4 sets psi
 * and the direction to zero.
 */
void TreePiece::divBCleanStep(int activeRung, double dt, int iWhat,
                              const CkCallback& cb)
{
    divBCleanStepLocal(activeRung, dt, iWhat);
    if (dSavedReplayLoad > 0.0) {  // its part of the shared list replays
        setObjTime(getObjTime() + dSavedReplayLoad);
        dSavedReplayLoad = 0.0;
        }
    // Use shadow array to avoid reduction conflict
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
}

/// The particles' part of divBCleanStep()
void TreePiece::divBCleanStepLocal(int activeRung, double dt, int iWhat)
{
#ifdef MHD
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        // the saved lists tell the gas without reading the particle
        if (savedNbrs != NULL && savedNbrs->count(i) == 0) continue;
        GravityParticle *p = &myParticles[i];
        if (!TYPETest(p, TYPE_GAS) || p->rung < activeRung) continue;
#ifdef MHD_ENERGYDEBUG
        // the energy each update takes, m B^2/(2 rho) and m psi^2/(2 rho)
        auto eMag = [&]() { const Vector3D<double> b = BFromEvolved(p->B(), p->fDensity);
                            return 0.5*p->mass*dot(b, b)/p->fDensity; };
        auto ePsi = [&]() { const double s = cleanFromEvolved(p->BClean(), p->fDensity);
                            return 0.5*p->mass*s*s/p->fDensity; };
        const double eBefore = (iWhat == 2 || iWhat == 5) ? eMag()
            : (iWhat == 1 || iWhat == 4) ? ePsi() : 0.0;
#endif
        if (iWhat == 2 || iWhat == 5) {
            p->B() += p->BDot()*dt;
            p->BPred() += p->BDot()*dt;
            p->BDot() = 0.0;  // the next B pass may advance psi itself
            }
        if (iWhat == 5)  // as the gas pressure sets it
            p->vSig() = sqrt(p->c()*p->c() + alfvenSpeed2(p->BPred(), p->fDensity));
        if (iWhat == 1) {
            p->BClean() += p->BCleanDot()*dt;
            p->BCleanPred() += p->BCleanDot()*dt;
            p->BDot() = 0.0;  // for the B pass, which adds to it in place
            }
        if (iWhat == 3) {  // Chebyshev direction, dt the momentum
            p->BCleanPred() = p->BCleanDot() + dt*p->BCleanPred();
            p->BDot() = 0.0;
            }
        if (iWhat == 4) {  // psi and the direction to zero
            p->BClean() = 0.0;
            p->BCleanPred() = 0.0;
            }
#ifdef MHD_ENERGYDEBUG
        if (iWhat == 2 || iWhat == 5) p->eDebug() += eBefore - eMag();
        if (iWhat == 1 || iWhat == 4) p->eDebug() += eBefore - ePsi();
#endif
        if (iWhat == 0) {
            p->BCleanDot() = 0.0;
            p->BDot() = 0.0;
            p->divBCleanPhi() = 1.0;
            p->divBLoad() = 0.0;
            }
        }
    if (iWhat == 0) {  // start or end of a cleaning: drop the saved lists
        delete savedNbrs;
        savedNbrs = NULL;
        }
#endif
}

#ifdef MHD
void DataManager::divBCleanStepNode(int activeRung, double dt, int iWhat,
                                    const CkCallback& cb)
{
    std::vector<std::pair<int, TreePiece *> > pieces = savedReplayPieces;
    TreePiece::forPiecesNode(pieces, [&](TreePiece *tp) {
        tp->divBCleanStepLocal(activeRung, dt, iWhat);
        }, false);
    contribute(cb);
}
#endif

/*
 * Statistics of the static divergence cleaning over active gas (gasoline
 * pkdDivBCleanStats), in two reductions:
 *   bMax = 1: max_double of {max h|div B|/|B|, -min cleaning sub-step}
 *   bMax = 0: sum_double of {sum h|div B|/|B|, number of gas particles}
 */
/// iWhat 0 and 1 as above; with dArg > 0 they print (at most 2 per piece)
/// the gas whose field is not finite or whose cleaning step is below dArg,
/// for the abort message.  The load cap dArg (after the mode-2 pass):
/// iWhat 2 moves the loads out of BDot, slows each particle whose row is
/// above the cap, puts its column in BPred.x for the mode-3 pass (BPred
/// kept in BDot meanwhile) and reduces max_double of {max row, max
/// column}; iWhat 3 restores BPred and reduces the number of particles
/// slowed (sum_double); iWhat 4 reduces sum V |dB|^2 of pass B's BDot
/// (Chebyshev solver, sum_double).  iWhat 0 also sums V s^2, V s d, the
/// magnetic energy, V B and V |B|, as the per-PE statistics of pass A.
void TreePiece::divBCleanStats(int activeRung, double dtFacCourant, int iWhat,
                               double dArg, const CkCallback& cb)
{
    if (iWhat >= 2) {
        double d[2] = {0.0, 0.0};
#ifdef MHD
        for (unsigned int i = 1; i <= myNumParticles; ++i) {
            GravityParticle *p = &myParticles[i];
            if (!TYPETest(p, TYPE_GAS) || p->rung < activeRung) continue;
            if (iWhat == 2) {
                const double lC = p->BDot().x, lR = p->BDot().y;
                d[0] = std::max(d[0], lR);
                d[1] = std::max(d[1], lC);
                p->divBLoad() = lC;
                p->divBCleanPhi() = (lR > dArg) ? dArg/lR : 1.0;
                p->BDot() = p->BPred();
                p->BPred().x = lC;
                }
            else if (iWhat == 4) {
                const Vector3D<double> dB = BFromEvolved(p->BDot(), p->fDensity);
                d[0] += p->mass*dot(dB, dB)/p->fDensity;
                }
            else {
                p->BPred() = p->BDot();
                p->BDot() = 0.0;
                if (p->divBCleanPhi() < 1.0) d[0] += 1.0;
                }
            }
#endif
        contribute(2*sizeof(double), d, iWhat == 2 ? CkReduction::max_double
                   : CkReduction::sum_double, cb);
        return;
        }
    const int bMax = iWhat;
    const double dtReport = dArg;
    double maxErr = 0.0, sumErr = 0.0, minDt = FLT_MAX, nGas = 0.0;
    double maxFace = 0.0, nFace2 = 0.0;
    double nBad = 0.0;  // gas with B, div B, psi or vSig not finite
    double sumSS = 0.0, sumSD = 0.0;  // Chebyshev: (s,s) and (s,d)
    double sumEB = 0.0;  // magnetic energy, sum m B^2/(2 rho)
    Vector3D<double> sumVB = 0.0;  // flux sum, sum V B
    double sumVBabs = 0.0;  // sum V |B|
    int nReported = 0;
#ifdef MHD
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i];
        if (!TYPETest(p, TYPE_GAS) || p->rung < activeRung) continue;
        if (savedNbrs != NULL && savedNbrs->count(i) == 0)
            CkAbort("divBCleanStats: gas without a saved neighbour list");
        nGas += 1.0;
        const double opFac = faceOpFac(p);
        if (opFac > maxFace) maxFace = opFac;
        if (opFac > 2.0) nFace2 += 1.0;
        Vector3D<double> BField = BFromEvolved(p->BPred(), p->fDensity);
        double B2 = dot(BField, BField);
        double h = 0.5*p->fBall;
        if (!bMax) {
            const double sv = cleanFromEvolved(p->BCleanDot(), p->fDensity);
            const double V = p->mass/p->fDensity;
            sumSS += V*sv*sv;
            sumSD += V*sv*cleanFromEvolved(p->BCleanPred(), p->fDensity);
            sumEB += 0.5*V*B2;
            sumVB += BField*V;
            sumVBabs += V*sqrt(B2);
            }
        const bool bBad = !std::isfinite(B2) || !std::isfinite(p->divB())
            || !std::isfinite(p->BClean()) || !std::isfinite(p->vSig());
        if (bBad) nBad += 1.0;
        if (B2 > 0.0) {
            double err = h*fabs(p->divB())/sqrt(B2);
            sumErr += err;
            if (err > maxErr) maxErr = err;
            }
        double dt = FLT_MAX;
        if (p->vSig() > 0.0) {
            // F = f_a N~_a (faceOpFac): the faces' size against uniform gas
            dt = dtFacCourant*h*p->divBCleanPhi()/(2.0*opFac*p->vSig());
            if (dt < minDt) minDt = dt;
            }
        if (dtReport > 0.0 && (bBad || dt < dtReport) && nReported < 2) {
            ++nReported;
            CkError("DivBClean failure: iOrder %ld rung %d dt %g rho %g h %g |B| %g "
                    "divB %g psi %g vSig %g F %g pos %g %g %g\n",
                    (long) p->iOrder, (int) p->rung, dt, p->fDensity, h, sqrt(B2),
                    p->divB(), p->BClean(), p->vSig(), opFac,
                    p->position.x, p->position.y, p->position.z);
            }
        }
#endif
    if (bMax) {
        double data[3] = {maxErr, -minDt, maxFace};
        contribute(3*sizeof(double), data, CkReduction::max_double, cb);
        }
    else {
        // saved neighbour pairs and their bytes, for the memory report
        double nPairs = 0.0, nBytes = 0.0, nWide = 0.0;
        if (savedNbrs != NULL) {
            nPairs = savedNbrs->pairs();
            savedNbrs->doneSaving();
            nBytes = savedNbrs->bytes();
            nWide = savedNbrs->wide();
            }
        double data[14] = {sumErr, nGas, nPairs, nBytes, nWide, nFace2, nBad,
                           sumSS, sumSD, sumEB, sumVB.x, sumVB.y, sumVB.z,
                           sumVBabs};
        contribute(14*sizeof(double), data, CkReduction::sum_double, cb);
        }
}

/*
 * Methods to distribute Deleted gas
 */
int DistDeletedGasSmoothParams::isSmoothActive(GravityParticle *p) 
{
    return (TYPETest(p, TYPE_DELETED) && TYPETest(p, iType));
    }

void DistDeletedGasSmoothParams::initSmoothCache(GravityParticle *p) 
{
    if(!TYPETest(p, TYPE_DELETED)) {
	/*
	 * Zero out accumulated quantities.
	 */
	p->mass = 0;
	p->velocity[0] = 0;
	p->velocity[1] = 0;
	p->velocity[2] = 0;
#ifndef COOLING_NONE
	p->u() = 0;
	p->uDot() = 0.0;
#endif
	p->fMetals() = 0.0;
	p->fMFracIron() = 0.0;
	p->fMFracOxygen() = 0.0;
#ifdef SUPERBUBBLE
	p->massHot() = 0;
	p->uHot() = 0;
	p->uHotPred() = 0;
#endif
	}
    }

void DistDeletedGasSmoothParams::combSmoothCache(GravityParticle *p1,
					  ExternalSmoothParticle *p2)
{
    /*
     * Distribute u, v, and fMetals for particles returning from cache
     * so that everything is conserved nicely.  
     */
    if(!TYPETest((p1), TYPE_DELETED)) {
	double delta_m = p2->mass;
	double m_new,f1,f2;
	double fTCool; /* time to cool to zero */
	m_new = p1->mass + delta_m;
	if (delta_m > 0) {
	    f1 = p1->mass /m_new;
	    f2 = delta_m  /m_new;
	    p1->velocity = f1*p1->velocity + f2*p2->velocity;            
	    p1->fMetals() = f1*p1->fMetals() + f2*p2->fMetals;
	    p1->fMFracIron() = f1*p1->fMFracIron() + f2*p2->fMFracIron;
	    p1->fMFracOxygen() = f1*p1->fMFracOxygen() + f2*p2->fMFracOxygen;
#ifdef SUPERBUBBLE
	    double mHot_new = p1->massHot() + p2->massHot;
	    if (mHot_new > 0) {
	        double f1_hot = p1->massHot()/mHot_new;
	        double f2_hot = p2->massHot/mHot_new;
	        double mCold_new = m_new-mHot_new;
	        assert(mCold_new>0);
	        double f1_cold = (p1->mass-p1->massHot())/mCold_new;
	        double f2_cold = (delta_m-p2->massHot)/mCold_new;
	        p1->uHot() = f1_hot*p1->uHot()+f2_hot*p2->uHot;
	        p1->uHotPred() = f1_hot*p1->uHotPred()+f2_hot*p2->uHotPred;
	        p1->u() = f1_cold*p1->u()+f2_cold*p2->u;
	        p1->uPred() = f1_cold*p1->uPred()+f2_cold*p2->uPred;
	        p1->massHot() = mHot_new;
	    }
	    else
#endif
#ifndef COOLING_NONE
	    {
	        if(p1->uDot() < 0.0) /* margin of 1% to avoid roundoff problems */
	            fTCool = 1.01*p1->uPred()/p1->uDot(); 
	        p1->u() = f1*p1->u() + f2*p2->u;
	        p1->uPred() = f1*p1->uPred() + f2*p2->uPred;
                if(p1->uDot() < 0.0 && fabs(fTCool*p1->uDot()) > p1->uPred())
                    p1->uDot() = p1->uPred()/fTCool;
                CkAssert(isfinite(p1->uDot()));
	    }
#endif
	    p1->mass = m_new;
	    }
	}
    }

void DistDeletedGasSmoothParams::fcnSmooth(GravityParticle *p, int nSmooth,
					   pqSmoothNode *nnList)
{	
    GravityParticle *q;
    double fNorm,ih2,r2,rs,rstot,delta_m,m_new,f1,f2;
    double fTCool; /* time to cool to zero */
    int i;
    CkAssert(TYPETest(p, TYPE_GAS));
    ih2 = invH2(p);
    rstot = 0;        
    for (i=0;i<nSmooth;++i) {
	double fDist2 = nnList[i].fKey;
	q = nnList[i].p;
	if(TYPETest(q, TYPE_DELETED)) continue;
	CkAssert(TYPETest(q, TYPE_GAS));
	r2 = fDist2*ih2;            
        rs = KERNEL(r2, kernel);
	rstot += rs;
        }
    if(rstot <= 0.0) {
	if(p->mass == 0.0) /* the particle to be deleted has NOTHING */
	    return;
	/* we have a particle to delete and nowhere to put its mass
	 * => we will keep it around */
	unDeleteParticle(p);
	return;
	}
    CkAssert(rstot > 0.0);
    fNorm = 1./rstot;
    CkAssert(p->mass >= 0.0);
#ifdef SUPERBUBBLE
    if (p->massHot() > 0) {
        pqSmoothNode *massList = (pqSmoothNode *) malloc(sizeof(pqSmoothNode)*nSmooth);
        for (i=0;i<nSmooth;++i) {
            massList[i].p = nnList[i].p;
            massList[i].fKey = -1*nnList[i].p->massHot();
        }
        std::sort_heap(massList, massList+nSmooth);
        for(i=0;i<nSmooth;++i) {
            q = massList[i].p;
            m_new = q->mass + p->mass;
            /* Cached copies can have zero mass: skip them */
            if (m_new == 0) continue;
            double mHot_new = q->massHot()+p->massHot();
            f1 = q->mass/m_new;
            f2 = p->mass/m_new;
            double mCold_new = m_new-mHot_new;
            assert(mCold_new > 0);
            double f1_cold = (q->mass-q->massHot())/mCold_new;
            double f2_cold = (p->mass-p->massHot())/mCold_new;
            double f1_hot = q->massHot()/mHot_new;
            double f2_hot = p->massHot()/mHot_new;
            q->velocity = f1*q->velocity + f2*p->velocity;            
            q->fMetals() = f1*q->fMetals() + f2*p->fMetals();
            q->fMFracIron() = f1*q->fMFracIron() + f2*p->fMFracIron();
            q->fMFracOxygen() = f1*q->fMFracOxygen() + f2*p->fMFracOxygen();
            q->u() = f1_cold*q->u()+f2_cold*p->u();
            q->uPred() = f1_cold*q->uPred()+f2_cold*p->uPred();
            q->uHot() = f1_hot*q->uHot()+f2_hot*p->uHot();
            q->uHotPred() = f1_hot*q->uHotPred()+f2_hot*p->uHotPred();
            q->mass = m_new;
            q->massHot() = mHot_new;
            break;
        }
        free(massList);
        return;
    }
#endif
    for (i=0;i<nSmooth;++i) {
	q = nnList[i].p;
	if(TYPETest(q, TYPE_DELETED)) continue;

	double fDist2 = nnList[i].fKey;
	r2 = fDist2*ih2;            
	rs = KERNEL(r2, kernel);
	/*
	 * All these quantities are per unit mass.
	 * Exact if only one gas particle being distributed or in serial
	 * Approximate in parallel (small error).
	 */
	delta_m = rs*fNorm*p->mass;
	m_new = q->mass + delta_m;
	/* Cached copies can have zero mass: skip them */
	if (m_new == 0) continue;
	f1 = q->mass /m_new;
	f2 = delta_m  /m_new;
	q->mass = m_new;
	q->velocity = f1*q->velocity + f2*p->velocity;            
	q->fMetals() = f1*q->fMetals() + f2*p->fMetals();
	q->fMFracIron() = f1*q->fMFracIron() + f2*p->fMFracIron();
	q->fMFracOxygen() = f1*q->fMFracOxygen() + f2*p->fMFracOxygen();
#ifndef COOLING_NONE
        if(q->uDot() < 0.0) /* margin of 1% to avoid roundoff error */
            fTCool = 1.01*q->uPred()/q->uDot();
	q->u() = f1*q->u()+f2*p->u();
	q->uPred() = f1*q->uPred()+f2*p->uPred();
        /* make sure we don't shorten cooling time; N.B.: fTCool is a
           negative number */
        if(q->uDot() < 0.0 && fabs(fTCool*q->uDot()) > q->uPred())
	    q->uDot() = q->uPred()/fTCool;
        CkAssert(isfinite(q->uDot()));
#endif
        }
    }

#ifdef SUPERBUBBLE
int PromoteToHotGasSmoothParams::isSmoothActive(GravityParticle *p)
{
    return TYPETest(p, TYPE_HOTFEEDBACK) && TYPETest(p, iType) && !TYPETest(p, TYPE_PROMOTED);
}
void PromoteToHotGasSmoothParams::initSmoothParticle(GravityParticle *p)
{
    /* Initialize the promotion sums */
    TYPEReset(p,TYPE_PROMOTED);
    p->fPromoteSum() = 0;
    p->fPromoteSumuPred() = 0;
    p->fPromoteuPredInit() = p->uPred();

}
void PromoteToHotGasSmoothParams::initTreeParticle(GravityParticle *p)
{
    TYPEReset(p,TYPE_PROMOTED);
    p->fPromoteSum() = 0;
    p->fPromoteSumuPred() = 0;
    p->fPromoteuPredInit() = p->uPred();
}
void PromoteToHotGasSmoothParams::initSmoothCache(GravityParticle *p)
{
    TYPEReset(p,TYPE_PROMOTED);
    p->fPromoteSum() = 0;
    p->fPromoteSumuPred() = 0;
    p->fPromoteuPredInit() = p->uPred();
}
void PromoteToHotGasSmoothParams::combSmoothCache(GravityParticle *p1, ExternalSmoothParticle *p2)
{
    if(TYPETest(p2, TYPE_PROMOTED)) {
        TYPESet(p1,TYPE_PROMOTED);
        if (p2->fTimeCoolIsOffUntil > p1->fTimeCoolIsOffUntil()) p1->fTimeCoolIsOffUntil() = p2->fTimeCoolIsOffUntil;
        }
    p1->fPromoteSum() += p2->fPromoteSum;
    p1->fPromoteSumuPred() += p2->fPromoteSumuPred;
}
void PromoteToHotGasSmoothParams::fcnSmooth(GravityParticle *p, int nSmooth,
        pqSmoothNode *nnList)
{	
#ifndef COOLING_NONE
    GravityParticle *q;
    double fFactor,ph,ih2,r2,rs,rstot;
    double Tp,Tq,up52,Prob,mPromoted;
    double xc,yc,zc,dotcut2,dot;
	int i,nCold,nHot;

	CkAssert(TYPETest(p, TYPE_GAS));
	CkAssert(TYPETest(p, TYPE_FEEDBACK));
	CkAssert(!TYPETest(p, TYPE_PROMOTED));
    ph = 0.5*p->fBall;
    ih2 = invH2(p);
    /* Exclude cool particles */
    Tp = CoolCodeEnergyToTemperature(tp->Cool(), &p->CoolParticle(), p->uPred(),
#ifdef COOLING_GRACKLE
                                     p->fDensity, /* GRACKLE needs density */
#endif
                                     p->fMetals() );
    CkAssert(Tp < 2e11);
    if (Tp <= dEvapMinTemp) return;

    up52 = pow(p->uPred(),2.5);
    rstot = 0;
    xc = 0; yc = 0; zc = 0; 
    nCold = 0;
	for (i=0;i<nSmooth;++i) {
        q = nnList[i].p;
        if (p->iOrder == q->iOrder) continue;
	    if (TYPETest(q, TYPE_DELETED) || (TYPETest(q, TYPE_FEEDBACK) && !TYPETest(q, TYPE_PROMOTED))) continue;
        Tq = CoolCodeEnergyToTemperature(tp->Cool(), &q->CoolParticle(), q->uPred(),
#ifdef COOLING_GRACKLE
                                         q->fDensity, /* GRACKLE needs density */
#endif
                                         q->fMetals() );
        CkAssert(Tq < 2e11);
        if (q->uHot() > 0 || Tq >= dEvapMinTemp) continue;  /* Exclude hot particles */
	    CkAssert(TYPETest(q, TYPE_GAS));
        CkAssert(!TYPETest(p, TYPE_STAR));
		r2 = nnList[i].fKey*ih2;            
		rs = KERNEL(r2, kernel);
        rstot += rs;
  		xc += rs*nnList[i].dx.x; 
		yc += rs*nnList[i].dx.y;
		zc += rs*nnList[i].dx.z;
        nCold++;
        }

    if (rstot == 0) return;

    /* Check for non-edge hot particle  theta = 45 deg, cos^2 = 0.5 */
    dotcut2 = (xc*xc+yc*yc+zc*zc)*0.5;
    
    for (i=0;i<nSmooth;++i) {
        q = nnList[i].p;
        if (p->iOrder == q->iOrder) continue;
        if (TYPETest(q, TYPE_DELETED)) continue;
        Tq = CoolCodeEnergyToTemperature(tp->Cool(), &q->CoolParticle(), q->uPred(),
#ifdef COOLING_GRACKLE
                                         q->fDensity, /* GRACKLE needs density */
#endif
                                         q->fMetals() );
        CkAssert(Tq < 2e11);
        if (q->uHot() == 0 && Tq <= dEvapMinTemp) continue;  
		dot = xc*nnList[i].dx.x + yc*nnList[i].dx.y + zc*nnList[i].dx.z;
		if (dot > 0 && dot*dot > dotcut2*nnList[i].fKey) {
            return;
            }
        }

    /* Area = h^2 4 pi nCold/nSmooth */
	nHot=nSmooth-nCold;
	CkAssert(nHot > 0);
    fFactor = dDeltaStarForm*dEvapCoeff*ph*12.5664*1.5/(nHot)/rstot;

    mPromoted = 0;
    for (i=0;i<nSmooth;++i) {
        q = nnList[i].p;
        if (p->iOrder == q->iOrder) continue;
	    if(TYPETest(q, TYPE_DELETED) || (TYPETest(q, TYPE_FEEDBACK) && !TYPETest(q, TYPE_PROMOTED))) continue;
        Tq = CoolCodeEnergyToTemperature(tp->Cool(), &q->CoolParticle(), q->uPred(),
#ifdef COOLING_GRACKLE
                                         q->fDensity, /* GRACKLE needs density */
#endif
                                         q->fMetals() );
        CkAssert(Tq < 2e11);
        if (Tq >= dEvapMinTemp ) continue;  /* Exclude hot particles */
	    CkAssert(TYPETest(q, TYPE_GAS));
		r2 = nnList[i].fKey*ih2;            
		rs = KERNEL(r2, kernel);
        q->fPromoteSum() += p->mass;
        q->fPromoteSumuPred() += p->mass*p->uPred();
		
        /* cf. Weaver etal'77 mdot = 4.13d-14 * (dx^2/4 !pi) (Thot^2.5-Tcold^2.5)/dx - 2 udot mHot/(k T/mu) 
           Kernel sets total probability to 1 */
        Prob = fFactor*(up52-pow(q->uPred(),2.5))*rs/q->mass;
        if ( tp->rndGen.dbl() < Prob) {
            mPromoted += q->mass; 
            }
        }

    if (mPromoted > 0) {
        double dTimeCool = dTime + 0.9999*dDeltaStarForm;

        std::sort(nnList, nnList+nSmooth);  // nearest first
        for (i=0;i<nSmooth;++i) {
            q = nnList[i].p;
            if (p->iOrder == q->iOrder) continue;
            if (TYPETest(q, TYPE_DELETED) || TYPETest(q, TYPE_FEEDBACK) || TYPETest(q, TYPE_PROMOTED)) continue;
            Tq = CoolCodeEnergyToTemperature(tp->Cool(), &q->CoolParticle(), q->uPred(),
#ifdef COOLING_GRACKLE
                                             q->fDensity, /* GRACKLE needs density */
#endif
                                             q->fMetals() );
            CkAssert(Tq < 2e11);
            if (Tq >= dEvapMinTemp ) continue;  /* Exclude hot particles */
            CkAssert(TYPETest(q, TYPE_GAS));

            if (dTimeCool > q->fTimeCoolIsOffUntil()) q->fTimeCoolIsOffUntil() = dTimeCool;
            TYPESet(q, TYPE_PROMOTED|TYPE_FEEDBACK);
            mPromoted -= q->mass;
            if (mPromoted < q->mass*0.1) break;
            }
        }
#endif
}

int ShareWithHotGasSmoothParams::isSmoothActive(GravityParticle *p)
{
    return TYPETest(p, TYPE_HOTFEEDBACK) && TYPETest(p, iType) && !TYPETest(p, TYPE_PROMOTED);
}
        
void ShareWithHotGasSmoothParams::initSmoothCache(GravityParticle *p)
{
    if(!TYPETest(p, TYPE_DELETED)) {
        p->u() = 0;  
        p->uPred() = 0;
        }
}

void ShareWithHotGasSmoothParams::combSmoothCache(GravityParticle *p1, ExternalSmoothParticle *p2)
{
	if(!TYPETest((p1), TYPE_DELETED)) {
        p1->u() +=  p2->u;
        p1->uPred() += p2->uPred;
		}
}

void ShareWithHotGasSmoothParams::fcnSmooth(GravityParticle *p,int nSmooth,
        pqSmoothNode *nnList)
{
	GravityParticle *q;
	double uavg,umin;
	double dE,Eadd,factor,Tp;
	int i,nPromoted;

    CkAssert(TYPETest(p, TYPE_GAS));
    CkAssert(TYPETest(p, TYPE_FEEDBACK));
    CkAssert(!TYPETest(p, TYPE_PROMOTED));
    Tp = CoolCodeEnergyToTemperature(tp->Cool(), &p->CoolParticle(),
                                     p->uPred(),
#ifdef COOLING_GRACKLE
                                     p->fDensity, /* GRACKLE needs density */
#endif
                                     p->fMetals() );
    if (Tp <= dEvapMinTemp) return;

    nPromoted = 0;

    dE = 0;
    umin = FLT_MAX;
	for (i=0;i<nSmooth;++i) {
        q = nnList[i].p;
	    if (TYPETest(q, TYPE_PROMOTED)) {
            nPromoted++;
            uavg = (q->mass*q->fPromoteuPredInit() + q->fPromoteSumuPred())/
                (q->mass + q->fPromoteSum());
            if (uavg < umin) umin=uavg;
            Eadd = (uavg-q->fPromoteuPredInit())*q->mass;
            if (Eadd < 0) Eadd=0;
            dE += p->mass/q->fPromoteSum()*Eadd;
            }
        }

    // The energy given away comes off both u and uPred.  A particle at the
    // end of its step holds the half-kicked u = uPred - uDot*dt/2, so with
    // uDot > 0 a limit on uPred alone drove u below zero, and the closing
    // kick starts its cooling from u: limit by the smaller of the two.
    const double uAvail = std::min(p->u(), p->uPred());
    if (!nPromoted || dE == 0 || uAvail <= umin) return;
    factor = ((uAvail-umin)*p->mass)/dE;
    if (factor > 1) factor=1;

	for (i=0;i<nSmooth;++i) {
        q = nnList[i].p;
	    if (TYPETest(q, TYPE_PROMOTED)) {
            nPromoted++;
            uavg = (q->mass*q->fPromoteuPredInit() + q->fPromoteSumuPred())/
                (q->mass + q->fPromoteSum());
            if (uavg < umin) umin=uavg;
            Eadd = (uavg-q->fPromoteuPredInit())*q->mass;
            if (Eadd < 0) continue; //Stop evaporating once we have Eadd worth of mass
            dE = factor*p->mass/q->fPromoteSum()*Eadd;
            q->uPred() += dE/q->mass;
            q->u() += dE/q->mass;
            p->uPred() -=  dE/p->mass;
            p->u() -=  dE/p->mass;
            if (!(q->uPred() > 0))
            {
                CkPrintf("SHARE ERROR: %e %e %e %e %e %e\n", q->uPred(), dE, factor, q->fPromoteSum(), q->fPromoteSumuPred(), q->fPromoteuPredInit());
            }
            CkAssert(q->uPred() > 0);
            CkAssert(q->u() > 0);
            CkAssert(p->uPred() > 0);
            CkAssert(p->u() > 0);
            CkAssert(p->u() < LIGHTSPEED*LIGHTSPEED/tp->Cool()->dErgPerGmUnit);
            CkAssert(p->uPred() < LIGHTSPEED*LIGHTSPEED/tp->Cool()->dErgPerGmUnit);
            CkAssert(q->u() < LIGHTSPEED*LIGHTSPEED/tp->Cool()->dErgPerGmUnit);
            CkAssert(q->uPred() < LIGHTSPEED*LIGHTSPEED/tp->Cool()->dErgPerGmUnit);
            }
        }
}
#endif
