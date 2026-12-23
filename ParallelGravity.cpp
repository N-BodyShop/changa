/**
 * @mainpage ChaNGa: Charm++ N-body Gravity 
 * 
 * For internal documentation of the operation of this code please see the
 * following classes:
 * 
 * Main: Overall control flow of the program.
 * 
 * TreePiece: Structure that holds the particle data and tree
 * structure in each object.
 *
 * Sorter: Organize domain decomposition.
 *
 * DataManager: Organize data across processors.
 *
 * Tree::GenericTreeNode: Interface for the tree data structure.
 *
 * GravityParticle: Per particle data structure.
 */
 
#include <stdint.h>
#include <iostream>

#include <unistd.h>
#include <sys/param.h>
#include <sys/stat.h>

// Debug floating point problems
// #include <fenv.h>

#include "BaseLB.h"
#include "CkLoopAPI.h"

#include "Sorter.h"
#include "ParallelGravity.h"
#include "DataManager.h"
#include "MHDVariable.h"
#include "TreePieceReplica.h"
#include "IntraNodeLBManager.h"
#include "MultistepLB_SFC_Dist.h"
#include "TipsyFile.h"
#include "param.h"
#include "smooth.h"
#include "Sph.h"
#include "starform.h"
#include "feedback.h"
#include "SIDM.h"
#include "FDM.h"
#include "externalForce.h"
#include "formatted_string.h"
#include "PETreeMerger.h"
#include "SimdUtils.h"
#ifdef COLLISION
#include "collision.h"
#endif

#ifdef CUDA
#include "PEList.h"
// for default per-list parameters
#include "cuda_typedef.h"
#include "MemoryPool.h"
#endif

extern char *optarg;
extern int optind, opterr, optopt;
extern const char * const Cha_CommitID;

using namespace std;

/// @brief Proxy for Charm Main Chare
CProxy_Main mainChare;
/// @brief verbosity level.  Higher is more verbose.
int verbosity;
int bVDetails;
CProxy_TreePiece treeProxy; ///< Proxy for the TreePiece chare array
CProxy_Writer writeProxy; ///< proxy for Writer Group
#ifdef REDUCTION_HELPER
CProxy_ReductionHelper reductionHelperProxy;
#endif
CProxy_LvArray lvProxy;	    ///< Proxy for the liveViz array
CProxy_LvArray smoothProxy; ///< Proxy for smooth reductions
CProxy_LvArray gravityProxy; ///< Proxy for gravity reductions
CProxy_CoolingMgr coolMgrProxy; ///< Cooling of other pieces' particles
#ifdef PUSH_GRAVITY
CProxy_PushGravityMgr pushGravityMgrProxy; ///< Per-process push gravity
#endif
/// @brief Proxy for the gravity particle cache group.
CProxy_CkCacheManager<KeyType> cacheGravPart;
/// @brief Proxy for the smooth particle cache group.
CProxy_CkCacheManager<KeyType> cacheSmoothPart;
/// @brief Proxy for the tree node cache group.
CProxy_NodeCache cacheNode;
/// @brief Proxy for the DataManager
CProxy_DataManager dMProxy;
CProxy_TreePieceReplica tpReplicaProxy;
/// @brief Proxy for Managing IntraNode load balancing with ckloop.
CProxy_IntraNodeLBManager nodeLBMgrProxy;

/// @brief Proxy for the dumpframe image data (DumpFrameData).
CProxy_DumpFrameData dfDataProxy;
/// @brief Proxy for the PETreeMerger group.
CProxy_PETreeMerger peTreeMergerProxy;
/// @brief Aggregate the domain decomposition particle exchange per node.
int bNodeShuffle;

#ifdef CUDA
/// @brief Proxies for the PE groups that ship interactions to the GPU
CProxy_PEList peNodeLocalListProxy;
CProxy_PEList peNodeRemoteListProxy;
CProxy_PEList peNodeRemoteResumeListProxy;
CProxy_PEList pePartLocalListProxy;
CProxy_PEList pePartRemoteListProxy;
CProxy_PEList pePartRemoteResumeListProxy;

/// @brief Array for quickly iterating over interaction list proxies
CProxy_PEList* PEListProxies[] = {
    &peNodeLocalListProxy,
    &peNodeRemoteListProxy,
    &peNodeRemoteResumeListProxy,
    &pePartLocalListProxy,
    &pePartRemoteListProxy,
    &pePartRemoteResumeListProxy
};
const int numPEListProxies = sizeof(PEListProxies) / sizeof(PEListProxies[0]);
#endif

/// @brief Use the cache (always on)
bool _cache;
/// @brief Disable the cache (always off)
int _nocache;
/// @brief Size of a Node Cache line, specified by how deep in the
/// tree it goes.
int _cacheLineDepth;
/// @brief The number of buckets to process in the local gravity walk
/// before yielding the processor.
unsigned int _yieldPeriod;
/// Load of a piece on a rung where it has no active particle follows all its
/// particles through domain decomposition (otherwise it is predicted as 0).
int bLBInactiveLoad;
double dLBMoveCost;
double dLBActiveCap;
/// Oct domain decomposition also uses the measured work of the particles.
int bWorkDD;
/// With bWorkDD: domains keep the particle-count rule and only nodes
/// with more than this fraction of a PE's work share are split (0: the
/// work of all domains is balanced).
double dWorkDDCap;
/// With bWorkDD: a split for work leaves no domain of fewer than this
/// number of buckets (0: the number of PEs per process).
int nWorkDDFloor;
/// With bWorkDD and dWorkDDCap: the particle-count domains are sized for
/// this fraction less of the pieces, leaving the rest for work splits.
double dWorkDDReserve;
/// @brief Number of TreePiece replicas (0 = off).
int _nTPReplicas;
/// @brief The type of domain decomposition to use.
DomainsDec domainDecomposition;
double dExtraStore;		///< fraction of extra particle storage
double dMaxBalance;		///< Max piece imbalance for load balancing
double dGlassDamper;    // Damping inverse timescale for making glasses
#ifdef SUPERBUBBLE
int bThermalCondLinear; ///< conductivity dThermalCondCoeff, constant in code units
#endif
double dSoftQuadFrac;   ///< Softened quadrupole for nodes up to this radius / softening
#ifdef ISOR
double dDiskHr;         // ISOR EOS: cs = dDiskHr (R_cyl + 0.001)^-dDiskq
double dDiskq;
#endif
int iGasModel; 			///< For backward compatibility
int peanoKey;
/// @brief type of tree to use.
GenericTrees useTree;
/// @brief A potentially optimized proxy for the tree pieces.  Its use
/// is deprecated.
CProxy_TreePiece streamingProxy;
/// @brief Number of pieces into which to divide the tree.
unsigned int numTreePieces;
/// @brief Number of particles per TreePiece.  Used to determine the
/// number of TreePieces.
unsigned int particlesPerChare;
int nIOProcessor;		///< Number of pieces to be doing I/O at once
int _prefetch;                  ///< Prefetch nodes for the remote walk
int _gravPartShare;             ///< Fetch remote gravity particles once per process
int _numChunks;                 ///< number of chunks into which to
                                ///  split the remote walk.
int _randChunks;                ///< Randomize the chunks for the
                                ///  remote walk.
unsigned int bucketSize;        ///< Maximum number of particles in a bucket.
/// @brief Use Ckloop for node parallelization.
int bUseCkLoopPar;
#ifdef CUDACOOL
/// @brief Pieces with at least this many gas particles to cool integrate
/// the cooling on the GPU.
int nGpuGasMinParts;
#endif

//jetley
/// GPU related settings.
int localNodesPerReq;
int remoteNodesPerReq;
int remoteResumeNodesPerReq;
int localPartsPerReq;
int remotePartsPerReq;
int remoteResumePartsPerReq;

cosmoType theta;                   ///< BH-like opening criterion
cosmoType thetaMono;               ///< Criterion of excepting monopole
                                ///  only cells.

/// @brief Boundary evaluation user event (for Projections tracing).
int boundaryEvaluationUE;
int START_REG;
int START_IB;
int START_PW;
/// @brief Weight balancing during Oct decomposition user event (for Projections tracing).
int weightBalanceUE;
int networkProgressUE;
int nodeForceUE;
int partForceUE;

int tbFlushRequestsUE;
int prefetchDoneUE;

CkGroupID dataManagerID;
CkArrayID treePieceID;

CProxy_ProjectionsControl prjgrp;

/* The following is for backward compatibility and deprecated */
#define GASMODEL_UNSET -1
enum GasModel {
	GASMODEL_ADIABATIC, 
	GASMODEL_ISOTHERMAL, 
	GASMODEL_COOLING, 
	GASMODEL_GLASS
	}; 

int doDumpLB;
int lbDumpIteration;
int doSimulateLB;

/// Number of bins to use for the first iteration
/// of every Oct decomposition step
int numInitDecompBins;

/// Specifies the number of sub-bins a bin is split into
///  for Oct decomposition
int octRefineLevel;

void _Leader(void) {
    puts("USAGE: ChaNGa [SETTINGS | FLAGS] [PARAM_FILE]");
    puts("PARAM_FILE: Configuration file of a particular simulation, which");
    puts("          includes desired settings and relevant input and");
    puts("          output files. Settings specified in this file override");
    puts("          the default settings.");
    puts("SETTINGS");
    puts("or FLAGS: Command line settings or flags for a simulation which");
    puts("          will override any defaults and any settings or flags");
    puts("          specified in the PARAM_FILE.");
}


void _Trailer(void) {
    puts("(see the web page at\nhttps://github.com/N-BodyShop/changa/wiki\nfor more information)");
}

int killAt;
int cacheSize;

/// Wall time of the last flush of stdout by flushMainOutput().
static double dLastOutputFlush = 0.0;

static int flushStdout(void)
{
    fflush(stdout);
    return 0;
}

/// @brief Make stdout block buffered on the process of the main chare.
///
/// Main prints at most of its resumes, and each resume is on the critical
/// path of a substep (all PEs wait for its next broadcast).  When stdout is
/// line buffered (a terminal, or `stdbuf -oL` in a job script) every line is
/// a write() that can wake the launcher's I/O forwarding daemon on a busy
/// core; under srun this cost the main PE about 0.5 ms per resume that
/// printed.  The output is flushed instead at most once a second
/// (flushMainOutput()), after each big step, and when the process aborts.
static void bufferMainOutput()
{
    fflush(stdout);
    setvbuf(stdout, NULL, _IOFBF, 1 << 16);
#if CMK_RECONVERSE
    CmiRegisterAbortFlush(flushStdout);
#endif
    dLastOutputFlush = CkWallTimer();
}

/// @brief Flush stdout if bForce or a second has passed since the last flush.
static void flushMainOutput(bool bForce)
{
    double t = CkWallTimer();
    if(bForce || t - dLastOutputFlush > 1.0) {
        flushStdout();
        dLastOutputFlush = t;
    }
}

///
/// @brief Main routine to start simulation.
///
/// This routine parses the command line and file specified parameters,
/// and allocates the charm structures.  The charm "readonly" variables
/// are writable in this method, and are broadcast globally once this
/// method exits.  Note that the method finishes with an asynchronous
/// call to setupICs().
///
Main::Main(CkArgMsg* m) {
	bufferMainOutput();
	args = m;
	_cache = true;
	mainChare = thishandle;
	bIsRestarting = 0;
	iCoolTimeGen = 0;
	bBFieldFromFile = 0;
	bSphStepZero = 0;
	iDivBCleanStepCount = 0;
	dDivBCleanDtMin = 1.0;
	bFluxTargetSet = 0;
        bHaveAlpha = 0;
#ifdef OUTURBDRIVER
	outurb = NULL;
#endif
	bChkFirst = 1;
	dSimStartTime = CkWallTimer();

  int threadNum = CkMyNodeSize();

	// Floating point exceptions.
	// feenableexcept(FE_OVERFLOW | FE_DIVBYZERO | FE_INVALID);

        START_REG = traceRegisterUserEvent("Register");
        START_IB = traceRegisterUserEvent("Init Buckets");
        START_PW = traceRegisterUserEvent("Prefetch Walk");
        boundaryEvaluationUE = traceRegisterUserEvent("Evaluating Boudaries");
        weightBalanceUE = traceRegisterUserEvent("Weight Balancer");
        networkProgressUE = traceRegisterUserEvent("CmiNetworkProgress");
        nodeForceUE = traceRegisterUserEvent("Node interaction");
        partForceUE = traceRegisterUserEvent("Particle interaction");
#ifdef HAPI_TRACE
        traceRegisterUserEvent("Tree Serialization", CUDA_SER_TREE);
        traceRegisterUserEvent("List Serialization", CUDA_SER_LIST);
	traceRegisterUserEvent("Ser Local Walk", SER_LOCAL_WALK);
	traceRegisterUserEvent("Ser Local Gather", SER_LOCAL_GATHER);
	traceRegisterUserEvent("Ser Local Trans", SER_LOCAL_TRANSFORM);
	traceRegisterUserEvent("Ser Local Memcpy", SER_LOCAL_MEMCPY);

        traceRegisterUserEvent("Xfer Local", CUDA_XFER_LOCAL);
        traceRegisterUserEvent("Xfer Remote", CUDA_XFER_REMOTE);
        traceRegisterUserEvent("Grav Tree Local", CUDA_GRAV_TREE_LOCAL);
        traceRegisterUserEvent("Grav Nodelist Local", CUDA_GRAV_NODELIST_LOCAL);
        traceRegisterUserEvent("Grav Partlist Local", CUDA_GRAV_PARTLIST_LOCAL);
        traceRegisterUserEvent("Grav Nodelist Remote", CUDA_GRAV_NODELIST_REMOTE);
        traceRegisterUserEvent("Grav Partlist Remote", CUDA_GRAV_PARTLIST_REMOTE);
        traceRegisterUserEvent("Grav Nodelist Remote Resume", CUDA_GRAV_NODELIST_REMOTE_RESUME);
        traceRegisterUserEvent("Grav Partlist Remote Resume", CUDA_GRAV_PARTLIST_REMOTE_RESUME);
        traceRegisterUserEvent("Xfer Back", CUDA_XFER_BACK);
        traceRegisterUserEvent("Ewald", CUDA_EWALD);
#endif

        tbFlushRequestsUE = traceRegisterUserEvent("TreeBuild::buildOctTree::flushRequests");

        prefetchDoneUE = traceRegisterUserEvent("PrefetchDone");
	
	prmInitialize(&prm,_Leader,_Trailer);
	csmInitialize(&param.csm);

	param.dDelta = 0.0;
	prmAddParam(prm, "dDelta", paramDouble, &param.dDelta,
		    sizeof(double),"dt", "Base Timestep for integration");
	param.iMaxRung = MAXRUNG;
	prmAddParam(prm, "iMaxRung", paramInt, &param.iMaxRung,
		    sizeof(int),"mrung", "Maximum timestep rung (IGNORED)");
	param.nSteps = 1;
	prmAddParam(prm, "nSteps", paramInt, &param.nSteps,
		    sizeof(int),"n", "Number of Timesteps");
	param.iStartStep = 0;
	prmAddParam(prm, "iStartStep", paramInt, &param.iStartStep,
		    sizeof(int),"nstart", "Initial step numbering");
	param.iWallRunTime = 0;
	prmAddParam(prm,"iWallRunTime",paramInt,&param.iWallRunTime,
		    sizeof(int),"wall",
		    "<Maximum Wallclock time (in minutes) to run> = 0 = infinite");

        killAt = 0;
        prmAddParam(prm, "killAt", paramInt, &killAt,
		    sizeof(int),"killat", "Stop the simulation after this step");

	param.bEpsAccStep = 1;
	prmAddParam(prm, "bEpsAccStep", paramBool, &param.bEpsAccStep,
		    sizeof(int),"epsacc", "Use sqrt(eps/a) timestepping");
	param.bEpsAccH = 0;
	prmAddParam(prm, "bEpsAccH", paramBool, &param.bEpsAccH,
		    sizeof(int),"epsacch",
		    "Gas: sqrt(h/a) instead of sqrt(min(h,eps)/a) timestepping; default on without gravity");
    param.bKepStep = 0;
    prmAddParam(prm, "bKepStep", paramBool, &param.bKepStep,
            sizeof(int),"kepstep",
            "Use pericenter distance timestepping");
	param.bGravStep = 0;
	prmAddParam(prm, "bGravStep", paramBool, &param.bGravStep,
		    sizeof(int),"gravstep",
		    "Use gravity interaction timestepping");
	param.dEta = 0.03;
	prmAddParam(prm, "dEta", paramDouble, &param.dEta,
		    sizeof(double),"eta", "Time integration accuracy");
	param.bCannonical = 1;
	prmAddParam(prm, "bCannonical", paramBool, &param.bCannonical,
		    sizeof(int),"can", "Cannonical Comoving eqns (IGNORED)");
	param.bKDK = 1;
	prmAddParam(prm, "bKDK", paramBool, &param.bKDK,
		    sizeof(int),"kdk", "KDK timestepping (IGNORED)");
#ifdef DTADJUST
	param.bDtAdjust = 1;
#else
	param.bDtAdjust = 0;
#endif
	prmAddParam(prm, "bDtAdjust", paramBool, &param.bDtAdjust,
		    sizeof(int),"dtadj", "Emergency adjust of timesteps");
	param.bDtLimitInit = 1;
	prmAddParam(prm, "bDtLimitInit", paramBool, &param.bDtLimitInit,
		    sizeof(int),"dtliminit",
		    "<Apply the rung limiter between neighbours when the initial rungs are set> = 1");
	
	param.bBenchmark = 0;
	prmAddParam(prm, "bBenchmark", paramBool, &param.bBenchmark,
		    sizeof(int),"bench", "Benchmark only; no output or checkpoints");
	param.dGlassDamper = 0.0;
	prmAddParam(prm,"dGlassDamper",paramDouble,&param.dGlassDamper,
		sizeof(double), "dGlassDamper",
		"<Damping force inverse timescale> = 0.0");
#ifdef ISOR
	param.dDiskHr = 0.1;
	prmAddParam(prm,"dDiskHr",paramDouble,&param.dDiskHr,
		sizeof(double), "DiskHr",
		"<ISOR disk aspect ratio: cs = dDiskHr R^-dDiskq> = 0.1");
	param.dDiskq = 0.5;
	prmAddParam(prm,"dDiskq",paramDouble,&param.dDiskq,
		sizeof(double), "Diskq",
		"<ISOR sound-speed exponent: cs = dDiskHr R^-dDiskq> = 0.5");
#endif
	//
	// Output flags
	//
	param.iOutInterval = 10;
	prmAddParam(prm, "iOutInterval", paramInt, &param.iOutInterval,
		    sizeof(int),"oi", "Output Interval");
	param.iLogInterval = 1;
	prmAddParam(prm, "iLogInterval", paramInt, &param.iLogInterval,
		    sizeof(int),"ol", "Log Interval");
	param.iCheckInterval = 10;
	prmAddParam(prm, "iCheckInterval", paramInt, &param.iCheckInterval,
		    sizeof(int),"oc", "Checkpoint Interval");
	param.iOrbitOutInterval = 1;
        prmAddParam(prm,"iOrbitOutInterval", paramInt,
		    &param.iOrbitOutInterval,sizeof(int), "ooi",
                    "<number of timsteps between orbit outputs> = 1");
	param.iBinaryOut = 0;
	prmAddParam(prm, "iBinaryOutput", paramInt, &param.iBinaryOut,
		    sizeof(int), "binout",
		    "<array outputs 0 ascii, 1 float, 2 double, 3 FLOAT(internal)> = 0");
	param.bDoDensity = 1;
	prmAddParam(prm, "bDoDensity", paramBool, &param.bDoDensity,
		    sizeof(int),"den", "Enable Density outputs");
	param.bDoIOrderOutput = 0;
	prmAddParam(prm,"bDoIOrderOutput",paramBool,&param.bDoIOrderOutput,
		    sizeof(int), "iordout","enable/disable iOrder outputs = -iordout");
#ifdef SPLITGAS 
	param.bDoIOrderOutput = 1; //This becomes very important if particles can split.
#endif
	param.bDoSoftOutput = 0;
	prmAddParam(prm,"bDoSoftOutput",paramBool,&param.bDoSoftOutput,
		    sizeof(int),
		    "softout","enable/disable soft outputs = -softout");
	param.bDohOutput = 0;
	prmAddParam(prm,"bDohOutput",paramBool,&param.bDohOutput,sizeof(int),
		    "hout","enable/disable h outputs = -hout");
	param.bDoCSound = 0;
	prmAddParam(prm,"bDoCSound",paramBool,&param.bDoCSound,sizeof(int),
		    "csound","enable/disable sound speed outputs = -csound");
	param.bDoStellarLW = 1; /*CC */
	prmAddParam(prm,"bDoStellarLW",paramBool,&param.bDoStellarLW,sizeof(int),
		    "LWout","enable/disable Lyman Werner outputs = -LWout");
	param.nSmooth = 64;
	prmAddParam(prm, "nSmooth", paramInt, &param.nSmooth,
		    sizeof(int),"s", "Number of neighbors for smooth");
	param.nSmoothMin = 8;
	prmAddParam(prm,"nSmoothMin",paramInt,&param.nSmoothMin,
				sizeof(int),"smin","<Minimum neighbour count for CORRPARTITION ball gather> = 8");
	param.nSmoothMax = 640;
	prmAddParam(prm,"nSmoothMax",paramInt,&param.nSmoothMax,
				sizeof(int),"smax","<Maximum neighbour count for CORRPARTITION ball gather> = 50 nSmooth");
	param.nInitCorrIter = 50;
	prmAddParam(prm,"nInitCorrIter",paramInt,&param.nInitCorrIter,
				sizeof(int),"nInitCorrIter","<Number of initial CORRPARTITION density iterations> = 50");
	param.facQ = 0.0;
        prmAddParam(prm,"facQ",paramDouble,&param.facQ,
                                sizeof(double),"facQ","<Volume weight sigma of the partition sum (eq. 12, 32), 0 is the density estimate> = 0");
#ifdef GDFORCE
	param.dFacQf = 1.0;
#else
	param.dFacQf = 0.0;
#endif
	prmAddParam(prm,"dFacQf",paramDouble,&param.dFacQf,
			sizeof(double),"facQf","<Volume weight sigma_f of the gradients and forces (eq. 23), 0 traditional SPH, 1 geometric density forces> = 1 with GDFORCE, else 0");
	param.dFacQuplim = 0.0;
	prmAddParam(prm,"dFacQuplim",paramDouble,&param.dFacQuplim,
			sizeof(double),"facQuplim","<Volume weight sigma_lim < sigma of the partition sum that caps the correction, 0 is the density estimate> = 0.0");
	param.bDoGravity = 1;
	prmAddParam(prm, "bDoGravity", paramBool, &param.bDoGravity,
		    sizeof(int),"g", "Enable Gravity");
	param.dSoft = 0.0;
	prmAddParam(prm, "dSoft", paramDouble, &param.dSoft,
		    sizeof(double),"e", "Gravitational softening");
	param.dSoftMax = 0.0;
	prmAddParam(prm,"dSoftMax",paramDouble, &param.dSoftMax,
		    sizeof(double),"eMax", "maximum comoving gravitational softening length (abs or multiplier)");
	param.bPhysicalSoft = 0;
	prmAddParam(prm,"bPhysicalSoft", paramBool, &param.bPhysicalSoft,
		    sizeof(int),"PhysSoft", "Physical gravitational softening length");
	param.bSoftMaxMul = 1;
	prmAddParam(prm,"bSoftMaxMul", paramBool, &param.bSoftMaxMul,
		    sizeof(int),"SMM", "Use maximum comoving gravitational softening length as a multiplier +SMM");
	param.dTheta = 0.7;
	prmAddParam(prm, "dTheta", paramDouble, &param.dTheta,
		    sizeof(double), "theta", "Opening angle");
	param.dSoftQuadFrac = 0.3;
	prmAddParam(prm, "dSoftQuadFrac", paramDouble, &param.dSoftQuadFrac,
		    sizeof(double), "softq",
		    "Nodes overlapping the softening with radius up to this fraction of the softening are used as softened quadrupoles, not opened (0 = open them) = 0.3");
	param.dTheta2 = 0.7;
	prmAddParam(prm, "dTheta2", paramDouble, &param.dTheta2,
		    sizeof(double),"theta2",
		    "Opening angle after switchTheta");
	param.daSwitchTheta = 1./3.;
	prmAddParam(prm,"daSwitchTheta",paramDouble,&param.daSwitchTheta,
		    sizeof(double),"aSwitchTheta",
		    "<a to switch theta at> = 1./3.");
#ifdef HEXADECAPOLE
	param.iOrder = 4;
#else
	param.iOrder = 2;
#endif
	prmAddParam(prm, "iOrder", paramInt, &param.iOrder,
		    sizeof(int), "or", "Multipole expansion order(IGNORED)");
	//
	// Cosmology parameters
	//
	param.bPeriodic = 0;
	prmAddParam(prm, "bPeriodic", paramBool, &param.bPeriodic,
		    sizeof(int),"per", "Periodic Boundaries");
	param.nReplicas = 0;
	prmAddParam(prm, "nReplicas", paramInt, &param.nReplicas,
		    sizeof(int),"nrep", "Number of periodic replicas");
	param.fPeriod = 1.0;
	prmAddParam(prm, "dPeriod", paramDouble, &param.fPeriod,
		    sizeof(double),"L", "Periodic size");
	param.vPeriod.x = 1.0;
	prmAddParam(prm,"dxPeriod",paramDouble,&param.vPeriod.x,
		    sizeof(double),"Lx",
		    "<periodic box length in x-dimension> = 1.0");
	param.vPeriod.y = 1.0;
	prmAddParam(prm, "dyPeriod",paramDouble,&param.vPeriod.y,
		    sizeof(double),"Ly",
		    "<periodic box length in y-dimension> = 1.0");
	param.vPeriod.z = 1.0;
	prmAddParam(prm,"dzPeriod",paramDouble,&param.vPeriod.z,
		    sizeof(double),"Lz",
		    "<periodic box length in z-dimension> = 1.0");
	param.bEwald = 1;
	prmAddParam(prm,"bEwald",paramBool, &param.bEwald, sizeof(int),
		    "ewald", "enable/disable Ewald correction = +ewald");
	param.dEwCut = 2.6;
	prmAddParam(prm,"dEwCut", paramDouble, &param.dEwCut, sizeof(double),
		    "ewc", "<dEwCut> = 2.6");
	param.dEwhCut = 2.8;
	prmAddParam(prm,"dEwhCut", paramDouble, &param.dEwhCut, sizeof(double),
		    "ewh", "<dEwhCut> = 2.8");
	param.csm->bComove = 0;
	prmAddParam(prm, "bComove", paramBool, &param.csm->bComove,
		    sizeof(int),"cm", "Comoving coordinates");
	param.csm->dHubble0 = 0.0;
	prmAddParam(prm,"dHubble0",paramDouble,&param.csm->dHubble0, 
		    sizeof(double),"Hub", "<dHubble0> = 0.0");
	param.csm->dOmega0 = 1.0;
	prmAddParam(prm,"dOmega0",paramDouble,&param.csm->dOmega0,
		    sizeof(double),"Om", "<dOmega0> = 1.0");
	param.csm->dLambda = 0.0;
	prmAddParam(prm,"dLambda",paramDouble,&param.csm->dLambda,
		    sizeof(double),"Lambda", "<dLambda> = 0.0");
	param.csm->dOmegaRad = 0.0;
	prmAddParam(prm,"dOmegaRad",paramDouble,&param.csm->dOmegaRad,
		    sizeof(double),"Omrad", "<dOmegaRad> = 0.0");
	param.csm->dOmegab = 0.0;
	prmAddParam(prm,"dOmegab",paramDouble,&param.csm->dOmegab,
		    sizeof(double),"Omb", "<dOmegab> = 0.0");
	param.csm->dQuintess = 0.0;
	prmAddParam(prm,"dQuintess",paramDouble,&param.csm->dQuintess,
		    sizeof(double),"Quint",
		    "<dQuintessence (constant w = -1/2) > = 0.0");
	param.dRedTo = 0.0;
	prmAddParam(prm,"dRedTo",paramDouble,&param.dRedTo,sizeof(double),
		    "zto", "specifies final redshift for the simulation");

	//
	// Parameters for GrowMass: slowly growing mass of particles.
	//
	param.bDynGrowMass = 1;
	prmAddParam(prm,"bDynGrowMass",paramBool,&param.bDynGrowMass,
		    sizeof(int),"gmd","<dynamic growmass particles>");
	param.nGrowMass = 0;
	prmAddParam(prm,"nGrowMass",paramInt,&param.nGrowMass,sizeof(int),
		    "gmn","<number of particles to increase mass> = 0");
	param.dGrowDeltaM = 0.0;
	prmAddParam(prm,"dGrowDeltaM",paramDouble,&param.dGrowDeltaM,
		    sizeof(double),"gmdm",
		    "<Total growth in mass/particle> = 0.0");
	param.dGrowStartT = 0.0;
	prmAddParam(prm,"dGrowStartT",paramDouble,&param.dGrowStartT,
		    sizeof(double),"gmst",
		    "<Start time for growing mass> = 0.0");
	param.dGrowEndT = 1.0;
	prmAddParam(prm,"dGrowEndT",paramDouble,&param.dGrowEndT,
		    sizeof(double),"gmet","<End time for growing mass> = 1.0");

	//
	// Gas parameters
	//
	param.bDoGas = 0;
	prmAddParam(prm, "bDoGas", paramBool, &param.bDoGas,
		    sizeof(int),"gas", "Enable Gas Calculation");
	param.bFastGas = 1;
	prmAddParam(prm, "bFastGas", paramBool, &param.bFastGas,
		    sizeof(int),"Fgas", "Fast Gas Method");
	param.dFracFastGas = 0.2;
	prmAddParam(prm,"dFracFastGas",paramDouble,&param.dFracFastGas,
		    sizeof(double),"ffg",
		    "<Fraction of Active Particles for Fast Gas>");
	param.nMarkGatherMax = 65536;
	prmAddParam(prm,"nMarkGatherMax",paramInt,&param.nMarkGatherMax,
		    sizeof(int),"markg",
		    "<Most active gas particles whose positions are gathered to mark inverse neighbours locally; above it the tree walk marks them> = 65536");
	param.iPressureGather = 2;
	prmAddParam(prm,"iPressureGather",paramInt,&param.iPressureGather,
		    sizeof(int),"pgather",
		    "<Pressure pass on passes with few actives: 0 scatter, 1 gather"
		    " (the actives only), 2 gather shared among the PEs of the"
		    " process> = 2");
	param.dFracPressureGather = 0.1;
	prmAddParam(prm,"dFracPressureGather",paramDouble,&param.dFracPressureGather,
		    sizeof(double),"fpgather",
		    "<Gather-only pressure pass when the active gas fraction is below"
		    " this; with CORRPARTITION the actives' neighbours then keep their"
		    " last pre-force values (no marking, pre-force on the actives"
		    " only)> = 0.1");
	param.dhMinOverSoft = 0.0;
	prmAddParam(prm,"dhMinOverSoft",paramDouble,&param.dhMinOverSoft,
		    sizeof(double),"hmin",
		    "<Minimum h as a fraction of Softening> = 0.0");
        param.dResolveJeans = 0.0;
        prmAddParam(prm,"dResolveJeans",paramDouble,&param.dResolveJeans,
                    sizeof(double),"resjeans",
                    "<Fraction of pressure to resolve minimum Jeans mass> = 0.0");
	// The viscosity limiter was removed.  Its parameters are still read so
	// that old parameter files run; a non-zero value is reported and ignored.
	// static: the parameter list keeps these addresses (the log reads them).
	static int bViscosityLimiterRemoved = 0;
	prmAddParam(prm,"bViscosityLimiter",paramBool,&bViscosityLimiterRemoved,
		    sizeof(int), "vlim","<removed, ignored>");
	static int iViscosityLimiterRemoved = 0;
	prmAddParam(prm,"iViscosityLimiter",paramInt,&iViscosityLimiterRemoved,
		    sizeof(int), "ivlim","<removed, ignored>");
	param.bGeometric = 0;
	prmAddParam(prm,"bGeometric",paramBool,&param.bGeometric,sizeof(int),
		    "geo","geometric/arithmetic mean to calc Grad(P/rho) = +geo");
	param.bGasAdiabatic = 0;
	prmAddParam(prm,"bGasAdiabatic",paramBool,&param.bGasAdiabatic,
		    sizeof(int),"GasAdiabatic",
		    "<Gas is Adiabatic> = +GasAdiabatic");
	param.bGasIsothermal = 0;
	prmAddParam(prm,"bGasIsothermal",paramBool,&param.bGasIsothermal,
		    sizeof(int),"GasIsothermal",
		    "<Gas is Isothermal> = -GasIsothermal");
	param.bGasCooling = 0;
	prmAddParam(prm,"bGasCooling",paramBool,&param.bGasCooling,
		    sizeof(int),"GasCooling",
		    "<Gas is Cooling> = +GasCooling");
	iGasModel = GASMODEL_UNSET;	/* Deprecated in for backwards
					   compatibility */
	prmAddParam(prm,"iGasModel", paramInt, &iGasModel, sizeof(int),
		    "GasModel", "<Gas model employed> = 0 (Adiabatic)");
	CoolAddParams(&param.CoolParam, prm);
        param.dMaxEnergy = 1e300;
        prmAddParam(prm,"dMaxTemperature",paramDouble,&param.dMaxEnergy,
                    sizeof(double),"maxTemp", "<Maximum allowed gas temperature = 1e300>");
	param.dMsolUnit = 1.0;
	prmAddParam(prm,"dMsolUnit",paramDouble,&param.dMsolUnit,
		    sizeof(double),"msu", "<Solar mass/system mass unit>");
	param.dKpcUnit = 1000.0;
	prmAddParam(prm,"dKpcUnit",paramDouble,&param.dKpcUnit,
		    sizeof(double),"kpcu", "<Kiloparsec/system length unit>");
	param.ddHonHLimit = 0.1;
	prmAddParam(prm,"ddHonHLimit",paramDouble,&param.ddHonHLimit,
		    sizeof(double),"dhonh", "<|dH|/H Limiter> = 0.1");
#ifdef RECONSTRUCTION
	param.dConstAlpha = 2.0;
	prmAddParam(prm,"dConstAlpha",paramDouble,&param.dConstAlpha,
		    sizeof(double),"alpha",
		    "<Alpha constant in viscosity> = 2.0 (RECONSTRUCTION)");
	param.dConstBeta = 8.0;
	prmAddParam(prm,"dConstBeta",paramDouble,&param.dConstBeta,
		    sizeof(double),"beta",
		    "<Beta constant in viscosity> = 8.0 (RECONSTRUCTION)");
#else
	param.dConstAlpha = 1.0;
	prmAddParam(prm,"dConstAlpha",paramDouble,&param.dConstAlpha,
		    sizeof(double),"alpha",
		    "<Alpha constant in viscosity> = 1.0");
	param.dConstBeta = 2.0;
	prmAddParam(prm,"dConstBeta",paramDouble,&param.dConstBeta,
		    sizeof(double),"beta",
		    "<Beta constant in viscosity> = 2.0");
#endif
#ifdef CORRPARTITION_AV
	param.bVariableAlpha = 1;
	prmAddParam(prm,"bVariableAlpha",paramBool,&param.bVariableAlpha,
		    sizeof(int),"valpha",
		    "<Switch the AV and the linear resistivity with the rate of change of the partition (off: -valpha)> = 1");
	param.dAlphaMin = 0.3;
	prmAddParam(prm,"dAlphaMin",paramDouble,&param.dAlphaMin,
		    sizeof(double),"alphamin",
		    "<AV alpha where the switch is off> = 0.3");
	param.dQRateMin = 1e-3;
	prmAddParam(prm,"dQRateMin",paramDouble,&param.dQRateMin,
		    sizeof(double),"qratemin",
		    "<Rate of change of the partition Q per signal-crossing time where the switch starts> = 1e-3");
	param.dQRateMax = 1e-2;
	prmAddParam(prm,"dQRateMax",paramDouble,&param.dQRateMax,
		    sizeof(double),"qratemax",
		    "<Rate of change of the partition Q per signal-crossing time where the switch is fully on> = 1e-2");
	param.dTauAlpha = 0.1;
	prmAddParam(prm,"dTauAlpha",paramDouble,&param.dTauAlpha,
		    sizeof(double),"taualpha",
		    "<The switch decays on h/(dTauAlpha vSig)> = 0.1");
	param.dMagDiffLinMin = 0.0;
	prmAddParam(prm,"dMagDiffLinMin",paramDouble,&param.dMagDiffLinMin,
		    sizeof(double),"magdifflinmin",
		    "<Linear Magnetic Diffusion coefficient where the switch is off> = 0.0");
#endif
#ifdef CULLENALPHA
	param.dConstAlphaMax = 4.0;
	prmAddParam(prm, "dConstAlphaMax", paramDouble, &param.dConstAlphaMax,
		    sizeof(double), "AlphaMax", 
		    "< Cullen and Dehnen Alpha Max constant in viscosity> = 1.0");
#endif
#ifdef PHYSVISC
	param.dPhysViscEta = 0.01;
	prmAddParam(prm,"dPhysViscEta",paramDouble,&param.dPhysViscEta,
		    sizeof(double),"PhysViscEta",
		    "<Physical shear viscosity: kinematic, or alpha of nu = alpha c H with PHYSALPHA> = 0.01");
	param.dPhysViscXi = 0.0;
	prmAddParam(prm,"dPhysViscXi",paramDouble,&param.dPhysViscXi,
		    sizeof(double),"PhysViscXi",
		    "<Physical bulk viscosity, in the units of dPhysViscEta> = 0.0");
#endif
#ifdef MHD
	param.dMagDiffLin = 0.02;
	prmAddParam(prm,"dMagDiffLin",paramDouble,&param.dMagDiffLin,
				sizeof(double),"magdifflin",
				"<Coefficient on the linear term in Magnetic Diffusion> = 0.02");
	param.bMHDFluxCorrect = 0;
	prmAddParam(prm,"bMHDFluxCorrect",paramBool,&param.bMHDFluxCorrect,
				sizeof(int),"fluxcorrect",
				"<Periodic boxes: after each global step add the field lambda w (weight -fluxcorrw) that restores the net flux sum V B to its value at the start (comoving, B = a^3/2 B_phys and sqrt(a) sum V B, the flux of a^2 B_phys, is held)> = 0");
	param.iMHDFluxCorrectWeight = 0;
	prmAddParam(prm,"iMHDFluxCorrectWeight",paramInt,&param.iMHDFluxCorrectWeight,
				sizeof(int),"fluxcorrw",
				"<bMHDFluxCorrect: the correction's weight, 0 = proportional to |B| (each particle's field changes by the same small fraction; the static cleaning removes the divergence it adds), 1 = uniform (divergence-free, also in weak-field gas)> = 0");
	param.dMagDiffTurb = 0.0;
	prmAddParam(prm,"dMagDiffTurb",paramDouble,&param.dMagDiffTurb,
				sizeof(double),"magdiffturb",
				"<Coefficient on the subgrid turbulent term in Magnetic Diffusion> = 0.0");
	param.dMagDiffShock = 0.0;
	prmAddParam(prm,"dMagDiffShock",paramDouble,&param.dMagDiffShock,
				sizeof(double),"magdiffshock",
				"<Coefficient on the shock term in Magnetic Diffusion> = 0.0");
	param.iMagDiffSpeed = 0;
	prmAddParam(prm,"iMagDiffSpeed",paramInt,&param.iMagDiffSpeed,
				sizeof(int),"magdiffspeed",
				"<Signal speed of the linear Magnetic Diffusion term: 0 magnetosonic, 1 Alfven> = 0");
	param.dMHDCleanFac = 1.0;
	prmAddParam(prm,"dMHDCleanFac",paramDouble,&param.dMHDCleanFac,
				sizeof(double),"fch",
				"<Cleaning factor in cleaning> = 1");
	param.dMHDPsidecFac = 1.0;
	prmAddParam(prm,"dMHDPsidecFac",paramDouble,&param.dMHDPsidecFac,
				sizeof(double),"psidecfac",
				"<PsidecFac constant in cleaning> = 1");
	param.bDivBClean = 2;
	prmAddParam(prm,"bDivBClean",paramInt,&param.bDivBClean,
				sizeof(int),"bDivBClean",
				"<Frozen-particle divB cleaning: 0=off, 1=initial doSph only, 2=initial + every iDivBCleanInterval global steps> = 1");
	param.dDivBCleanTarget = 0.01;
	prmAddParam(prm,"dDivBCleanTarget",paramDouble,&param.dDivBCleanTarget,
				sizeof(double),"dDivBCleanTarget",
				"<Target h|divB|/|B| for divB cleaning> = 0.01");
	param.nDivBCleanIterMax = 1000;
	prmAddParam(prm,"nDivBCleanIterMax",paramInt,&param.nDivBCleanIterMax,
				sizeof(int),"nDivBCleanIterMax",
				"<Max iterations per divB cleaning pass> = 1000");
	param.iDivBCleanInterval = 1;
	prmAddParam(prm,"iDivBCleanInterval",paramInt,&param.iDivBCleanInterval,
				sizeof(int),"iDivBCleanInterval",
				"<Do divB cleaning every N global steps> = 1");
	param.dDivBCleanOverMax = 1.0e30;
	prmAddParam(prm,"dDivBCleanOverMax",paramDouble,&param.dDivBCleanOverMax,
				sizeof(double),"dDivBCleanOverMax",
				"<Cap on per-particle divB overcleaning factor (1=off, large=full)> = 1e30");
	param.iDivBCleanCrit = 1;
	prmAddParam(prm,"iDivBCleanCrit",paramInt,&param.iDivBCleanCrit,
				sizeof(int),"iDivBCleanCrit",
				"<divB cleaning convergence target: 0=max, 1=mean> = 1");
	param.dDivBCleanCourant = 0.4;
	prmAddParam(prm,"dDivBCleanCourant",paramDouble,&param.dDivBCleanCourant,
				sizeof(double),"dDivBCleanCourant",
				"<Courant coeff for divB cleaning sub-step> = 0.4");
	param.dDivBCleanSigma = 1.0;
	prmAddParam(prm,"dDivBCleanSigma",paramDouble,&param.dDivBCleanSigma,
				sizeof(double),"dDivBCleanSigma",
				"<Parabolic psi damping coeff (sigma) for the static divB cleaning; 0.2 lets the waves spread the error before it decays (cosmo box 424 vs 29 iterations)> = 1");
	param.dDivBCleanLoadMax = 1.6;
	prmAddParam(prm,"dDivBCleanLoadMax",paramDouble,&param.dDivBCleanLoadMax,
				sizeof(double),"dDivBCleanLoadMax",
				"<Largest coupling load of a particle per static divB cleaning sub-step (its own couplings and what it receives, density-weighted); particles above it are slowed, which keeps the cleaning stable (< 2); 0 = no cap> = 1.6");
	param.bDivBCleanSaveNbr = 1;
	prmAddParam(prm,"bDivBCleanSaveNbr",paramInt,&param.bDivBCleanSaveNbr,
				sizeof(int),"bDivBCleanSaveNbr",
				"<divB cleaning reuses its first pass's neighbour lists and keeps other processes' neighbours as copies for the call (about 4 B per neighbour pair)> = 1");
	param.iDivBCleanSolver = 1;
	prmAddParam(prm,"iDivBCleanSolver",paramInt,&param.iDivBCleanSolver,
				sizeof(int),"iDivBCleanSolver",
				"<Static divB cleaning solver: 0 = damped cleaning waves (fixed sub-step and damping), 1 = Chebyshev schedule of the sub-step and damping with every particle at the load cap (needs dDivBCleanLoadMax > 0; dDivBCleanCourant and dDivBCleanSigma unused; psi is zero afterwards)> = 1");
	param.dDivBCleanChebKappa = 0.0;
	prmAddParam(prm,"dDivBCleanChebKappa",paramDouble,&param.dDivBCleanChebKappa,
				sizeof(double),"dDivBCleanChebKappa",
				"<iDivBCleanSolver 1: eigenvalue range (largest/smallest) the Chebyshev schedule damps evenly; wider reaches longer waves but disturbs weak-field gas on the way.  0: per call, 16 times (error at the start)/(target), between 64 and 256> = 0");
	param.dDivBCleanChebBound = 1.0;
	prmAddParam(prm,"dDivBCleanChebBound",paramDouble,&param.dDivBCleanChebBound,
				sizeof(double),"dDivBCleanChebBound",
				"<iDivBCleanSolver 1: largest eigenvalue assumed, as a fraction of the load cap's bound dDivBCleanLoadMax^2 (1 = the bound itself); if a step would then raise the magnetic energy the bound itself is used from there on> = 1");
#endif
	param.dConstGamma = 5.0/3.0;
	prmAddParam(prm,"dConstGamma",paramDouble,&param.dConstGamma,
		    sizeof(double),"gamma", "<Ratio of specific heats> = 5/3");
	param.dMeanMolWeight = 1.0;
	prmAddParam(prm,"dMeanMolWeight",paramDouble,&param.dMeanMolWeight,
		    sizeof(double),"mmw",
		    "<Mean molecular weight in amu> = 1.0");
	param.dGasConst = 1.0;
	prmAddParam(prm,"dGasConst",paramDouble,&param.dGasConst,
		    sizeof(double),"gcnst", "<Gas Constant>");
	param.bBulkViscosity = 0;
	prmAddParam(prm,"bBulkViscosity",paramBool,&param.bBulkViscosity,
		    sizeof(int), "bulk","<Bulk Viscosity> = 0");
	param.dMetalDiffusionCoeff = 0;
	prmAddParam(prm,"dMetalDiffusionCoeff",paramDouble,
		    &param.dMetalDiffusionCoeff, sizeof(double),"metaldiff",
				"<Coefficient in Metal Diffusion> = 0.0");
#ifdef DIFFUSIONPRICE
	param.dThermalDiffusionCoeff = 1;
#else
	param.dThermalDiffusionCoeff = 0.1;
#endif
	prmAddParam(prm,"dThermalDiffusionCoeff",paramDouble,
		    &param.dThermalDiffusionCoeff, sizeof(double),"thermaldiff",
				"<Coefficient in Thermal Diffusion> = 0.1 (1 with DIFFUSIONPRICE)");
	param.bConstantDiffusion = 0;
	prmAddParam(prm,"bConstantDiffusion",paramBool,&param.bConstantDiffusion,
				sizeof(int),"constdiff", "<Constant Diffusion BC> = +constdiff");
	param.dEtaDiffusion = 0.1;
	prmAddParam(prm,"dEtaDiffusion",paramDouble,&param.dEtaDiffusion,sizeof(double),
                    "etadiff", "<Diffusion dt criterion> = 0.1");
	// SPH timestepping
	param.bSphStep = 1;
	prmAddParam(prm,"bSphStep",paramBool,&param.bSphStep,sizeof(int),
		    "ss","<SPH timestepping>");
	static int bViscosityLimitdtRemoved = 0;
	prmAddParam(prm,"bViscosityLimitdt",paramBool,
		    &bViscosityLimitdtRemoved,sizeof(int),
		    "vlim","<removed, ignored>");
	param.dEtaCourant = 0.4;
	prmAddParam(prm,"dEtaCourant",paramDouble,&param.dEtaCourant,
		    sizeof(double),"etaC", "<Courant criterion> = 0.4");
	param.dEtaStiff = 1.0;
	prmAddParam(prm,"dEtaStiff",paramDouble,&param.dEtaStiff,
		    sizeof(double),"etaStiff",
		    "<ISPH stiffness step: dt <= dEtaStiff/omega of a particle's own faces, 0 = off> = 1.0");
	param.dEtauDot = 0.25;
	prmAddParam(prm,"dEtauDot",paramDouble,&param.dEtauDot,
		    sizeof(double),"etau", "<uDot criterion> = 0.25");
	param.nTruncateRung = 0;
        prmAddParam(prm,"nTruncateRung",paramInt,&param.nTruncateRung,
		    sizeof(int),"nTR",
		    "<number of MaxRung particles to delete MaxRung> = 0");
	param.bSingleStep = 0;
	prmAddParam(prm, "bSingleStep", paramBool, &param.bSingleStep,
		    sizeof(int), "sstep",
		    "Single stepping: all particles use the same timestep");

	param.bStarForm = 0;
	prmAddParam(prm,"bStarForm",paramBool,&param.bStarForm,sizeof(int),
		    "stfm","<Star Forming> = 0");

	param.stfm = new Stfm();
	param.stfm->AddParams(prm);

	param.bFeedback = 0;
	prmAddParam(prm,"bFeedBack",paramBool,&param.bFeedback,sizeof(int),
		    "fdbk","<Stars provide feedback> = 0");

	param.feedback = new Fdbk();
	param.feedback->AddParams(prm);
	param.dEvapMinTemp = 1e5;
	prmAddParam(prm,"dEvapMinTemp",paramDouble,&param.dEvapMinTemp,
				sizeof(double),"evaptmin",
				"<Minimumum temperature for evaporation > = 1e5");
	param.dEvapCoeff = 1.2e-7;
	prmAddParam(prm,"dEvapCoeff",paramDouble,&param.dEvapCoeff,
				sizeof(double),"evap",
				"<Evap Coefficient due to thermal Conductivity (electrons), e.g. 1.2e-7 > = 0");
	param.dThermalCondCoeff = 1.2e-7;
	prmAddParam(prm,"dThermalCondCoeff",paramDouble,&param.dThermalCondCoeff,
				sizeof(double),"thermalcond",
				"<Coefficient in Thermal Conductivity (electrons), e.g. 1.2e-7 > = 0");
	param.dThermalCondSatCoeff = 17;
	prmAddParam(prm,"dThermalCondSatCoeff",paramDouble,&param.dThermalCondSatCoeff,
				sizeof(double),"thermalcondsat",
				"<Coefficient in Saturated Thermal Conductivity, e.g. 17 > = 17");
	param.dThermalCond2Coeff = 5.0e2;
	prmAddParam(prm,"dThermalCond2Coeff",paramDouble,&param.dThermalCond2Coeff,
				sizeof(double),"thermalcond2",
				"<Coefficient in Thermal Conductivity 2 (atoms), e.g. 5.0e2 > = 0");
	param.dThermalCond2SatCoeff = 0.5;
	prmAddParam(prm,"dThermalCond2SatCoeff",paramDouble,&param.dThermalCond2SatCoeff,
				sizeof(double),"thermalcond2sat",
				"<Coefficient in Saturated Thermal Conductivity 2, e.g. 0.5 > = 0.5");
#ifdef SUPERBUBBLE
	param.bThermalCondLinearCodeUnits = 0;
	prmAddParam(prm,"bThermalCondLinearCodeUnits",paramBool,
				&param.bThermalCondLinearCodeUnits,sizeof(int),
				"thermalcondlinearcodeunits",
				"<Conductivity dThermalCondCoeff constant in code units: no unit conversion, u^2.5, saturation or minimum temperature> = 0");
#endif
#ifdef HYPCOND
	param.dThermalCondTau = 1.0;
	prmAddParam(prm,"dThermalCondTau",paramDouble,&param.dThermalCondTau,
				sizeof(double),"thermalcondtau",
				"<Relaxation time of the conductive heat flux in units of kappa/(rho c^2): the flux propagates at c/sqrt(dThermalCondTau)> = 1");
#endif

        param.bDoExternalForce = 0;
        prmAddParam(prm, "bDoExternalForce", paramBool, &param.bDoExternalForce,
            sizeof(int), "bDoExternalForce", "<Apply external force field to particles> = 0");
        // bDoExternalGravity was renamed to bDoExternalForce
        // Include the old parameter name to ensure backwards compatibility
        param.bDoExternalGravity = 0;
        prmAddParam(prm, "bDoExternalGravity", paramBool, &param.bDoExternalGravity,
            sizeof(int), "bDoExternalGravity", "<Apply external gravity field to particles> = 0");

       param.externalForce.AddParams(prm);
#ifdef OUTURBDRIVER
       param.outurb.AddParams(prm);
#endif

#ifdef COLLISION
       param.bCollision = 0;
       prmAddParam(prm, "bCollision", paramBool, &param.bCollision,
           sizeof(int), "bCollision", "<Do collision detection and response on particles> = 0");
       param.collision.AddParams(prm);
#endif

	param.iRandomSeed = 1;
	prmAddParam(prm,"iRandomSeed", paramInt, &param.iRandomSeed,
		    sizeof(int), "iRand", "<Random Seed> = 1");
	
	param.sinks.AddParams(prm, param);

        param.dSIDMSigma=0;
        prmAddParam(prm,"dSIDMSigma",paramDouble,&param.dSIDMSigma,sizeof(double),
                    "dSIDMSigma","DM cross section in cm^2/g (NA,constant,knee value, or norm)"); 

        param.dSIDMVariable=0;
        prmAddParam(prm,"dSIDMVariable",paramDouble,&param.dSIDMVariable,sizeof(double),
                    "dSIDMVariable","(NA,NA, break value in km/s, exponent value)"); 

        param.iSIDMSelect=0;
        prmAddParam(prm,"iSIDMSelect",paramInt, &param.iSIDMSelect, sizeof(int),
                 "iSIDMSelect","SIDM version (0 off, 1 constant, 2 classical, 3 resonant)");

#ifdef FDM
        param.bFDM = 0;
        prmAddParam(prm, "bFDM", paramBool, &param.bFDM, sizeof(int),
                    "bFDM", "<Fuzzy dark matter quantum pressure on dark particles> = 0");
        param.dFDMMass_eV = 1e-22;
        prmAddParam(prm, "dFDMMass_eV", paramDouble, &param.dFDMMass_eV,
                    sizeof(double), "dFDMMass_eV", "<FDM boson mass in eV> = 1e-22");
        param.dEtaFDM = 0.3;
        prmAddParam(prm, "dEtaFDM", paramDouble, &param.dEtaFDM,
                    sizeof(double), "dEtaFDM",
                    "<FDM timestep dt = dEtaFDM a^2 h^2 m/hbar; 0 = off> = 0.3");
        param.nSmoothFDM = 0;
        prmAddParam(prm, "nSmoothFDM", paramInt, &param.nSmoothFDM, sizeof(int),
                    "nSmoothFDM", "<FDM neighbour number, separate from the gas nSmooth; 0 = nSmooth> = 0");
        param.dFDMFacQf = 0.5;
        prmAddParam(prm, "dFDMFacQf", paramDouble, &param.dFDMFacQf,
                    sizeof(double), "dFDMFacQf",
                    "<FDM gradient volume weight as dFacQf: 1 m_j/rho_j, 0.5 AX Theta=sqrt(rho), 0 m_j/rho_i> = 0.5");
        param.iFDMHMode = 0;
        prmAddParam(prm, "iFDMHMode", paramInt, &param.iFDMHMode, sizeof(int),
                    "iFDMHMode", "<FDM h: 0 nSmoothFDM nearest, 1 rho h^3 = 3 nSmoothFDM m/(32 pi) by Newton, 2 as 1 + Omega (with bFDMSoftH the gravity zeta term)> = 0");
        param.bFDMDiss = 1;
        prmAddParam(prm, "bFDMDiss", paramBool, &param.bFDMDiss, sizeof(int),
                    "bFDMDiss", "<FDM Hopkins-type dissipation on approaching pairs (slope-limited reconstructed velocity jump); removed kinetic energy into e (.fdme), which acts as the pressure (2/3) rho e> = 1");
        param.dFDMDissAlpha = 1.0;
        prmAddParam(prm, "dFDMDissAlpha", paramDouble, &param.dFDMDissAlpha,
                    sizeof(double), "dFDMDissAlpha",
                    "<FDM dissipation strength: face pressure alpha rho_bar c |w|/2 (1 = Rusanov, about the gas AV with alpha 1)> = 1");
        param.dFDMDissCap = 0.25;
        prmAddParam(prm, "dFDMDissCap", paramDouble, &param.dFDMDissCap,
                    sizeof(double), "dFDMDissCap",
                    "<FDM dissipation cap: face pressure at most dFDMDissCap x the quantum stress along the pair> = 0.25");
        param.bFDMSoftH = 0;
        prmAddParam(prm, "bFDMSoftH", paramBool, &param.bFDMSoftH, sizeof(int),
                    "bFDMSoftH", "<Dark softening = FDM h, set after the density pass and before gravity (needs iFDMHMode 1 or 2; 2 adds the zeta term)> = 0");
#endif

	//
	// Output parameters
	//
	param.bStandard = 1;
	prmAddParam(prm, "bStandard", paramBool, &param.bStandard,sizeof(int),
		    "std", "output in standard TIPSY binary format (IGNORED)");
        param.bDoublePos = 0;
        prmAddParam(prm, "bDoublePos", paramBool, &param.bDoublePos,
                    sizeof(int), "dp",
                    "input/output double precision positions = -dp");
        param.bDoubleVel = 0;
        prmAddParam(prm,"bDoubleVel", paramBool, &param.bDoubleVel,sizeof(int),
                    "dv", "input/output double precision velocities = -dv");
	param.bOverwrite = 1;
	prmAddParam(prm, "bOverwrite", paramBool, &param.bOverwrite,sizeof(int),
		    "overwrite", "overwrite outputs (IGNORED)");
	param.bParaRead = 1;
	prmAddParam(prm, "bParaRead", paramBool, &param.bParaRead,sizeof(int),
		    "par", "enable/disable parallel reading of files (IGNORED)");
	param.bParaWrite = 1;
	prmAddParam(prm, "bParaWrite", paramBool, &param.bParaWrite,sizeof(int),
		    "paw", "enable/disable parallel writing of files");
	param.nIOProcessor = 0;
	prmAddParam(prm,"nIOProcessor",paramInt,&param.nIOProcessor,
		    sizeof(int), "npio",
		    "number of simultaneous I/O processors = 0 (one per process)");
	param.achInFile[0] = '\0';
	prmAddParam(prm,"achInFile",paramString,param.achInFile,
		    256, "I", "input file name (or base file name)");
	strcpy(param.achOutName,"pargrav");
	prmAddParam(prm,"achOutName",paramString,param.achOutName,256,"o",
				"output name for snapshots and logfile");
	param.dExtraStore = 0.01;
	prmAddParam(prm,"dExtraStore",paramDouble,&param.dExtraStore,
		    sizeof(double), "estore",
		    "Extra memory for new particles");
	param.dMaxBalance = 1e10;
	prmAddParam(prm,"dMaxBalance",paramDouble,&param.dMaxBalance,
		    sizeof(double), "maxbal",
		    "Maximum piece ratio for load balancing");
	param.dFracLoadBalance = 0.0001;
	prmAddParam(prm,"dFracLoadBalance",paramDouble,&param.dFracLoadBalance,
		    sizeof(double), "fraclb",
		    "Minimum active particles for load balancing");
	
	bDumpFrame = 0;
	df = NULL;
	param.dDumpFrameStep = -1.0;
	prmAddParam(prm,"dDumpFrameStep",paramDouble, &param.dDumpFrameStep,
		    sizeof(double), "dfi",
		    "<number of steps between dumped frames> = -1 (disabled)");
	param.dDumpFrameTime = -1.0;
	prmAddParam(prm,"dDumpFrameTime",paramDouble,&param.dDumpFrameTime,
		    sizeof(double), "dft",
		    "<time interval between dumped frames> = -1 (disabled)");
	param.iDirector = 1;
	prmAddParam(prm,"iDirector",paramInt,&param.iDirector,sizeof(int),
		    "idr","<number of director files: 1, 2, 3> = 1");

	param.bLiveViz = 0;
	prmAddParam(prm, "bLiveViz", paramInt,&param.bLiveViz, sizeof(int),
		    "liveviz", "enable real-time simulation render support (disabled)");

	param.bUseCkLoopPar = 1;
	prmAddParam(prm, "bUseCkLoopPar", paramBool,&param.bUseCkLoopPar, sizeof(int),
		    "useckloop", "enable CkLoop to parallelize within node");

	param.bStaticTest = 0;
	prmAddParam(prm, "bStaticTest", paramBool, &param.bStaticTest,
		    sizeof(int),"st", "Static test of performance");
	
	_randChunks = 1;
	prmAddParam(prm, "bRandChunks", paramBool, &_randChunks,
		    sizeof(int),"rand", "Randomize the order of remote chunk computation (default: ON)");
	
	_nocache = 0;
	// prmAddParam(prm, "bNoCache", paramBool, &_nocache,
	//	    sizeof(int),"nc", "Disable the CacheManager caching behaviour");
	
        param.iVerbosity = 0;
	prmAddParam(prm, "iVerbosity", paramInt, &param.iVerbosity,
		    sizeof(int),"v", "Verbosity");
	bVDetails = 0;
	prmAddParam(prm, "bVDetails", paramBool, &bVDetails,
		    sizeof(int),"vdetails", "Verbosity");
	numTreePieces = 8 * CkNumPes();
	prmAddParam(prm, "nTreePieces", paramInt, &numTreePieces,
		    sizeof(int),"p", "Number of TreePieces (default: 8*procs)");
#ifdef CUDA
        param.nGpuMinParts = 1000;
        prmAddParam(prm, "nGpuMinParts", paramInt, &param.nGpuMinParts,
                    sizeof(int),"gpup", "Min particles on rung to trigger GPU (default: 1000)");
#ifdef CUDACOOL
        param.nGpuGasMinParts = 200;
        prmAddParam(prm, "nGpuGasMinParts", paramInt, &param.nGpuGasMinParts,
                    sizeof(int), "gpugp",
                    "<Min gas particles to cool on a piece to integrate its cooling on the GPU> = 200");
#endif
        param.bGpuMemLogger = 0;
        prmAddParam(prm, "bGpuMemLogger", paramBool, &param.bGpuMemLogger,
                    sizeof(int), "gpumemlog",
                    "Enable GPU memory pool logger");
        param.bCpuMemLogger = 0;
        prmAddParam(prm, "bCpuMemLogger", paramBool, &param.bCpuMemLogger,
                    sizeof(int), "cpumemlog",
                    "Enable CPU memory pool logger");
        param.dHostPoolTargetCapacityGB = 5.0;
        prmAddParam(prm, "dHostPoolTargetCapacityGB", paramDouble, 
                    &param.dHostPoolTargetCapacityGB,
                    sizeof(double), "hptarget",
                    "Target capacity for host pool (per DM) in GB (default: 5.0)");
        param.nHostPoolMinCapacityPerBucketMB = 50;
        prmAddParam(prm, "nHostPoolMinCapacityPerBucketMB", paramInt,
                    &param.nHostPoolMinCapacityPerBucketMB,
                    sizeof(int), "hpminbucket",
                    "Min capacity per host pool bucket size during trim in MB (default: 50)");
        param.bHostPoolDebug = 0;
        prmAddParam(prm, "bHostPoolDebug", paramBool, &param.bHostPoolDebug,
                    sizeof(int), "hpdebug",
                    "Enable host pool debug output and statistics");
#endif
	particlesPerChare = 0;
	prmAddParam(prm, "nPartPerChare", paramInt, &particlesPerChare,
            sizeof(int),"ppc", "Average number of particles per TreePiece");
	bucketSize = 24;
	prmAddParam(prm, "nBucket", paramInt, &bucketSize,
		    sizeof(int),"b", "Particles per Bucket (default: 24)");
	_numChunks = 1;
	prmAddParam(prm, "nChunks", paramInt, &_numChunks,
		    sizeof(int),"c", "Chunks per TreePiece (default: 1)");
	bLBInactiveLoad = 1;
	prmAddParam(prm, "bLBInactiveLoad", paramBool, &bLBInactiveLoad,
		    sizeof(int), "lbinact",
		    "<Keep the measured load of pieces without active particles on a rung> = 1");
	dLBMoveCost = 2e-3;
	prmAddParam(prm, "dLBMoveCost", paramDouble, &dLBMoveCost,
		    sizeof(double), "lbmc",
		    "<Load balancing keeps the placement unless the largest predicted PE load drops by more than this time (s) per piece the busiest PE sends or receives; 0: always move> = 2e-3");
	dLBActiveCap = 1.5;
	prmAddParam(prm, "dLBActiveCap", paramDouble, &dLBActiveCap,
		    sizeof(double), "lbcap",
		    "<Load balancing places at most this many times the mean number of pieces per PE in one PE's stretch of active pieces, and moves pieces without active particles off PEs above it; lifted in force substeps with most pieces active; 0: no cap> = 1.5");
	bWorkDD = 1;
	prmAddParam(prm, "bWorkDD", paramBool, &bWorkDD,
		    sizeof(int), "wdd",
		    "<Oct domain decomposition uses the measured work per big step of the particles (dWorkDDCap)> = 1");
	dWorkDDCap = 0.25;
	prmAddParam(prm, "dWorkDDCap", paramDouble, &dWorkDDCap,
		    sizeof(double), "wddcap",
		    "<With bWorkDD, keep the particle-count domains and split only the domains with more work per big step than this fraction of the work per PE; 0 balances the work of all domains> = 0.25");
	nWorkDDFloor = 1;
	prmAddParam(prm, "nWorkDDFloor", paramInt, &nWorkDDFloor,
		    sizeof(int), "wddfloor",
		    "<With bWorkDD, smallest domain in buckets that a split for work makes; 0 is the number of PEs per process> = 1");
	dWorkDDReserve = 0.4;
	prmAddParam(prm, "dWorkDDReserve", paramDouble, &dWorkDDReserve,
		    sizeof(double), "wddres",
		    "<With bWorkDD and dWorkDDCap, fraction of the pieces kept free of the particle-count domains for the work splits> = 0.4");
	_yieldPeriod=3;
	prmAddParam(prm, "nYield", paramInt, &_yieldPeriod,
		    sizeof(int),"y", "Yield Period (default: 3)");
	_nTPReplicas=0;
	prmAddParam(prm, "nTPReplicas", paramInt, &_nTPReplicas,
		    sizeof(int),"ntprep", "Number of TreePiece replicas (default: 0 = off)");
	param.cacheLineDepth=4;
	prmAddParam(prm, "nCacheDepth", paramInt, &param.cacheLineDepth,
		    sizeof(int),"d", "Cache Line Depth (default: 4)");
	_prefetch=true;
	prmAddParam(prm, "bPrefetch", paramBool, &_prefetch,
		    sizeof(int),"f", "Enable prefetching in the cache (default: ON)");
	_gravPartShare = 1;
	prmAddParam(prm, "bGravPartShare", paramBool, &_gravPartShare,
		    sizeof(int),"gpshare", "Fetch a remote bucket's gravity particles once per process, not once per PE (default: ON)");
	cacheSize = 100000000;
	prmAddParam(prm, "nCacheSize", paramInt, &cacheSize,
		    sizeof(int),"cs", "Size of cache (IGNORED)");
	domainDecomposition=Oct_dec;
        peanoKey=0;
	prmAddParam(prm, "nDomainDecompose", paramInt, &domainDecomposition,
		    sizeof(int),"D", "Kind of domain decomposition of particles");
	param.dFracNoDomainDecomp = 0.2;
	prmAddParam(prm, "dFracNoDomainDecomp", paramDouble,
		    &param.dFracNoDomainDecomp, sizeof(double),"fndd",
		    "Fraction of active particles for no new DD = 0.2");
	param.dFracNoTPReplication = 0.05;
	prmAddParam(prm, "dFracNoTPReplication", paramDouble,
		    &param.dFracNoTPReplication, sizeof(double),"fntpr",
		    "Fraction of active particles below which TP replication is skipped = 0.05");
	param.bConcurrentSph = 1;
	prmAddParam(prm, "bConcurrentSph", paramBool, &param.bConcurrentSph,
		    sizeof(int),"consph", "Enable SPH running concurrently with Gravity");
	param.bNodeShuffle = 1;
	prmAddParam(prm, "bNodeShuffle", paramBool, &param.bNodeShuffle,
		    sizeof(int),"nodeshuffle",
		    "Aggregate domain decomposition particle exchange per node = +nodeshuffle");
        // Recognize (and ignore) gasoline compatibility parameters.
        static int iDummy = 0;
	prmAddParam(prm, "bRestart", paramBool, &iDummy,
		    sizeof(int),"restartg", "(IGNORED) gasoline compatible restart");
	prmAddParam(prm, "bDoSelfGravity", paramBool, &iDummy,
		    sizeof(int),"sg", "(IGNORED) Use bDoGravity");
	prmAddParam(prm, "bVStart", paramBool, &iDummy,
                    sizeof(int), "vstart","(IGNORED)");
	prmAddParam(prm, "bVStep", paramBool, &iDummy,
                    sizeof(int), "vstep", "(IGNORED)");
	prmAddParam(prm, "bVRungStat", paramBool, &iDummy,
                    sizeof(int), "vrungstat", "(IGNORED)");

	param.bCoolCkLoop = 1;
	prmAddParam(prm, "bCoolCkLoop", paramBool, &param.bCoolCkLoop,
		    sizeof(int), "coolckloop",
		    "<Share each piece's cooling among the PEs of its process with CkLoop (needs +useckloop)> = 1");
	param.bFuseSubsteps = 1;
	prmAddParam(prm, "bFuseSubsteps", paramBool, &param.bFuseSubsteps,
		    sizeof(int), "fusesub",
		    "<Run the particle updates between the force calculations of a substep in three broadcasts> = 1");
	param.nMaxStaleKeys = 32;
	prmAddParam(prm, "nMaxStaleKeys", paramInt, &param.nMaxStaleKeys,
		    sizeof(int), "nstale",
		    "<Push-gravity substeps in a row that keep the particle keys and order (no new keys, no re-sort; the tree is rebuilt on the old keys from the current positions)> = 32");
	param.bFBCkLoop = 1;
	prmAddParam(prm, "bFBCkLoop", paramBool, &param.bFBCkLoop,
		    sizeof(int), "fbckloop",
		    "<Share each piece's stellar feedback among the PEs of its process with CkLoop (needs +useckloop)> = 1");
	param.bShareSmoothWalk = 1;
	prmAddParam(prm, "bShareSmoothWalk", paramBool, &param.bShareSmoothWalk,
		    sizeof(int), "swck",
		    "<Share the bucket walks of the density, marking and pressure (-pgather 2) passes among idle PEs of the process with CkLoop (needs +useckloop)> = 1");
	param.bCompactSph = 1;
	prmAddParam(prm, "bCompactSph", paramBool, &param.bCompactSph,
		    sizeof(int), "compactsph",
		    "<The pre-force and pressure passes send other processes and PEs only the particle fields they read and write back> = 1");
	param.nBallQueryMax = 100000;
	prmAddParam(prm, "nBallQueryMax", paramInt, &param.nBallQueryMax,
		    sizeof(int), "bqmax",
		    "<Most active gas particles for which the pre-force and gather pressure passes ask each other process once for the neighbours inside their balls, instead of fetching nodes and buckets; 0: off> = 100000");

	gravActiveBox = 1;
	prmAddParam(prm, "bGravActiveBox", paramBool, &gravActiveBox,
		    sizeof(int), "actbox",
		    "<Gravity opening tests on the box of each target node's active particles instead of its bounding box> = 1");
#ifdef PUSH_GRAVITY
        param.dPushPerProcess = 500;
	prmAddParam(prm, "dPushPerProcess", paramDouble, &param.dPushPerProcess, sizeof(double), "pushpp",
		    "<Push gravity while active particles are fewer than this many per process; 0: off> = 500");
	param.dPushActives = 40000;
	prmAddParam(prm, "dPushActives", paramDouble, &param.dPushActives, sizeof(double), "pushact",
		    "<From 16 processes up, push gravity while active particles are fewer than this many (instead of -pushpp per process); 0: -pushpp at any process count> = 40000");
#endif


#ifdef SELECTIVE_TRACING
        /* tracing control */ 
        monitorRung = 12;
        prmAddParam(prm, "iTraceRung", paramInt, &monitorRung,
              sizeof(int),"traceRung", "Gravity starting rung to trace selectively");

        monitorStart = 0;
        prmAddParam(prm, "iTraceStart", paramInt, &monitorStart,
              sizeof(int),"traceStart", "When to start selective tracing");

        numTraceIterations = 3;
        prmAddParam(prm, "iTraceFor", paramInt, &numTraceIterations,
              sizeof(int),"traceFor", "Trace this many instances of the selected rungs");

        numSkipIterations = 400;
        prmAddParam(prm, "iTraceSkip", paramInt, &numSkipIterations,
              sizeof(int),"traceSkip", "Skip tracing for these many iterations");

        numMaxTrace = 5;
        prmAddParam(prm, "iTraceMax", paramInt, &numMaxTrace,
              sizeof(int),"traceMax", "Max. num. iterations traced");


        traceIteration = 0;
        traceState = TraceNormal;
        projectionsOn = false;
#endif

        numInitDecompBins = (1<<11);
        prmAddParam(prm, "iInitDecompBins", paramInt, &numInitDecompBins,
              sizeof(int),"initDecompBins", "Number of bins to use for the first iteration of every Oct decomposition step");

        octRefineLevel = 1;
        prmAddParam(prm, "iOctRefineLevel", paramInt, &octRefineLevel,
                    sizeof(int),"octRefineLevel", "Binary logarithm of the number of sub-bins a bin is split into for Oct decomposition (e.g. octRefineLevel 3 splits into 8 sub-bins) (default: 1)");

        doDumpLB = false;
        prmAddParam(prm, "bdoDumpLB", paramBool, &doDumpLB,
              sizeof(int),"doDumpLB", "Should Orb3dLB dump LB database to text file and stop?");

        lbDumpIteration = 0;
        prmAddParam(prm, "ilbDumpIteration", paramInt, &lbDumpIteration,
              sizeof(int),"lbDumpIteration", "Load balancing iteration for which to dump database");

        doSimulateLB = false;
        prmAddParam(prm, "bDoSimulateLB", paramBool, &doSimulateLB,
              sizeof(int),"doSimulateLB", "Should Orb3dLB simulate LB decisions from dumped text file and stop?");

        CkAssert(!(doDumpLB && doSimulateLB));

    
          // jetley - cuda parameters
#ifdef CUDA

          localNodesPerReqDouble = NODE_INTERACTIONS_PER_REQUEST_L;
	  prmAddParam(prm, "localNodesPerReq", paramDouble, &localNodesPerReqDouble,
                sizeof(double),"localnodes", "Num. local node interactions allowed per CUDA request (in millions)");

          remoteNodesPerReqDouble = NODE_INTERACTIONS_PER_REQUEST_RNR;
	  prmAddParam(prm, "remoteNodesPerReq", paramDouble, &remoteNodesPerReqDouble,
                sizeof(double),"remotenodes", "Num. remote node interactions allowed per CUDA request (in millions)");

          remoteResumeNodesPerReqDouble = NODE_INTERACTIONS_PER_REQUEST_RR;
	  prmAddParam(prm, "remoteResumeNodesPerReq", paramDouble, &remoteResumeNodesPerReqDouble,
                sizeof(double),"remoteresumenodes", "Num. remote resume node interactions allowed per CUDA request (in millions)");

          localPartsPerReqDouble = PART_INTERACTIONS_PER_REQUEST_L;
            prmAddParam(prm, "localPartsPerReq", paramDouble, &localPartsPerReqDouble,
                sizeof(double),"localparts", "Num. local particle interactions allowed per CUDA request (in millions)");

          remotePartsPerReqDouble = PART_INTERACTIONS_PER_REQUEST_RNR;
            prmAddParam(prm, "remotePartsPerReq", paramDouble, &remotePartsPerReqDouble,
                sizeof(double),"remoteparts", "Num. remote particle interactions allowed per CUDA request (in millions)");

          remoteResumePartsPerReqDouble = PART_INTERACTIONS_PER_REQUEST_RR;
          prmAddParam(prm, "remoteResumePartsPerReq", paramDouble, &remoteResumePartsPerReqDouble,
              sizeof(double),"remoteresumeparts", "Num. remote resume particle interactions allowed per CUDA request (in millions)");

#endif

        int processSimfile = 1;
	if(!prmArgProc(prm,m->argc,m->argv, processSimfile)) {
	    CkExit();
        }

        // ensure that number of bins is a power of 2
        if (numInitDecompBins > numTreePieces) {
          unsigned int numBins = 1;
          while (numBins < numTreePieces) {
            numBins <<= 1;
          }
          numInitDecompBins = numBins;
        }
	
	if(bVDetails && !param.iVerbosity)
	    param.iVerbosity = 1;
	
	if(prmSpecified(prm, "iMaxRung")) {
	    ckerr << "WARNING: ";
	    ckerr << "iMaxRung parameter ignored. MaxRung is " << MAXRUNG
		  << endl;
	    }
	if(prmSpecified(prm, "bKDK")) {
	    ckerr << "WARNING: ";
	    ckerr << "bKDK parameter ignored; KDK is always used." << endl;
	    }
	if(prmSpecified(prm, "bStandard")) {
	    ckerr << "WARNING: ";
	    ckerr << "bStandard parameter ignored; Output is always standard."
		  << endl;
	    }
	if(prmSpecified(prm, "iOrder")) {
	    ckerr << "WARNING: ";
#ifdef HEXADECAPOLE
	    ckerr << "iOrder parameter ignored; expansion order is 4."
#else
	    ckerr << "iOrder parameter ignored; expansion order is 2."
#endif
		  << endl;
	    }
        if(prmSpecified(prm, "bRestart")) {
            ckerr << "WARNING: ";
            ckerr << "bRestart parameter ignored; "
                  << "restart from checkpoint is done with ++restart."
                  << endl;
            }
        if(!prmSpecified(prm, "bEpsAccH"))
            param.bEpsAccH = !param.bDoGravity;
        if(prmSpecified(prm, "bDoSelfGravity")) {
            ckerr << "WARNING: ";
            ckerr << "bDoSelfGravity parameter ignored; "
                  << "Use bDoGravity to turn gravity on or off."
                  << endl;
            }
        if(prmSpecified(prm, "bVStart")) {
            ckerr << "WARNING: ";
            ckerr << "bVStart parameter ignored"
                  << "use -v # to increase verbosity"
                  << endl;
            }
        if(prmSpecified(prm, "bVStep")) {
            ckerr << "WARNING: ";
            ckerr << "bVStep parameter ignored"
                  << "use -v # to increase verbosity"
                  << endl;
            }
        if(prmSpecified(prm, "bVRungStat")) {
            ckerr << "WARNING: ";
            ckerr << "bVRungStat parameter ignored"
                  << "use -v # to increase verbosity"
                  << endl;
            }
	if(!prmSpecified(prm, "dTheta2")) {
	    param.dTheta2 = param.dTheta;
	    }
	/* set readonly/global variables */
	theta = param.dTheta;
        thetaMono = theta*theta*theta*theta;
	dSoftQuadFrac = param.dSoftQuadFrac;
	dExtraStore = param.dExtraStore;
	bNodeShuffle = param.bNodeShuffle;
	dMaxBalance = param.dMaxBalance;
	dGlassDamper = param.dGlassDamper;
#ifdef SUPERBUBBLE
	bThermalCondLinear = param.bThermalCondLinearCodeUnits;
#endif
#ifdef ISOR
	dDiskHr = param.dDiskHr;
	dDiskq = param.dDiskq;
#endif
	_cacheLineDepth = param.cacheLineDepth;
	verbosity = param.iVerbosity;
	nIOProcessor = param.nIOProcessor;
#if CMK_SMP
  bUseCkLoopPar = param.bUseCkLoopPar;
#else
  bUseCkLoopPar = 0;
#endif
#ifdef CUDACOOL
  nGpuGasMinParts = param.nGpuGasMinParts;
#endif
  if (bUseCkLoopPar) {
    CkPrintf("Using CkLoop %d\n", param.bUseCkLoopPar);
  } else {
    CkPrintf("Not Using CkLoop %d\n", param.bUseCkLoopPar);
  }


	if(prmSpecified(prm, "bCannonical")) {
	    ckerr << "WARNING: ";
	    ckerr << "bCannonical parameter ignored; integration is always cannonical"
		  << endl;
	    }
	if(prmSpecified(prm, "bOverwrite")) {
	    ckerr << "WARNING: ";
	    ckerr << "bOverwrite parameter ignored."
		  << endl;
	    }
	if(param.iOutInterval <= 0) {
	    ckerr << "WARNING: ";
	    ckerr << "iOutInterval is non-positive; setting to 1."
		  << endl;
	    param.iOutInterval = 1;
	    }
	    
	if(param.iLogInterval <= 0) {
	    ckerr << "WARNING: ";
	    ckerr << "iLogInterval is non-positive; setting to 1."
		  << endl;
	    param.iLogInterval = 1;
	    }
	    
#ifdef MHD
	if (param.bMHDFluxCorrect && !param.bPeriodic) {
	    ckerr << "WARNING: bMHDFluxCorrect reset to 0: the net flux is conserved only in a periodic box\n";
	    param.bMHDFluxCorrect = 0;
	    }
#endif
	if (param.bPhysicalSoft) {
	    if (!param.csm->bComove) {
		ckerr << "WARNING: bPhysicalSoft reset to 0 for non-comoving (bComove == 0)\n";
		param.bPhysicalSoft = 0;
		}
#ifndef CHANGESOFT
	    ckerr << "ERROR: You must compile with -DCHANGESOFT to use changing softening options\n";
	    CkAbort("CHANGESOFT needed");
#endif
	    }
	
        dTimeOld = 0.0; // Reset if this is restarting from an output.

	/*
	 ** Make sure that we have some setting for nReplicas if
	 ** bPeriodic is set.
	 */
	if (param.bPeriodic && !prmSpecified(prm,"nReplicas")) {
	    param.nReplicas = 1;
	    }
	/*
	 ** Warn that we have a setting for nReplicas if bPeriodic NOT set.
	 */
	if (!param.bPeriodic && param.nReplicas != 0) {
	    CkPrintf("WARNING: nReplicas set to non-zero value for non-periodic!\n");
	    }
	/*
	 ** Warn that nReplicas is set to 0 for bPeriodic.
	 */
	if (param.bPeriodic && param.nReplicas == 0) {
	    CkPrintf("WARNING: nReplicas set to zero value for periodic!\n");
	    }
	/*
	 ** The CORRPARTITION ball gathers keep at most nSmoothMax neighbours:
	 ** 50 nSmooth unless given.
	 */
	if (!prmSpecified(prm,"nSmoothMax"))
	    param.nSmoothMax = 50*param.nSmooth;
	/*
	 ** Determine the period of the box that we are using.
	 ** Set the new d[xyz]Period parameters which are now used instead
	 ** of a single dPeriod, but we still want to have compatibility
	 ** with the old method of setting dPeriod.
	 */
	if (prmSpecified(prm,"dPeriod") && !prmSpecified(prm,"dxPeriod")) {
	    param.vPeriod.x = param.fPeriod;
	    }
	if (prmSpecified(prm,"dPeriod") && !prmSpecified(prm,"dyPeriod")) {
	    param.vPeriod.y = param.fPeriod;
	    }
	if (prmSpecified(prm,"dPeriod") && !prmSpecified(prm,"dzPeriod")) {
	    param.vPeriod.z = param.fPeriod;
	    }
	/*
	 ** Periodic boundary conditions can be disabled along any of the
	 ** x,y,z axes by specifying a period of zero for the given axis.
	 ** Internally, the period is set to infinity (Cf. pkdBucketWalk()
	 ** and pkdDrift(); also the INTERSECT() macro in smooth.h).
	 */
	if (param.fPeriod  == 0) param.fPeriod  = 1.0e38;
	if (param.vPeriod.x == 0) param.vPeriod.x = 1.0e38;
	if (param.vPeriod.y == 0) param.vPeriod.y = 1.0e38;
	if (param.vPeriod.z == 0) param.vPeriod.z = 1.0e38;
#ifdef OUTURBDRIVER
	if (!param.bPeriodic)
	    CkAbort("OUturb: turbulence driving needs bPeriodic = 1\n");
	param.outurb.dBoxSize = param.vPeriod.x;
#endif
	if(!param.bPeriodic) {
	    param.nReplicas = 0;
	    param.fPeriod = 1.0e38;
	    param.vPeriod = Vector3D<double>(1.0e38);
	    param.bEwald = 0;
	    }
#ifdef CUDA
          double mil = 1e6;
          localNodesPerReq = (int) (localNodesPerReqDouble * mil);
          remoteNodesPerReq = (int) (remoteNodesPerReqDouble * mil);
          remoteResumeNodesPerReq = (int) (remoteResumeNodesPerReqDouble * mil);
          localPartsPerReq = (int) (localPartsPerReqDouble * mil);
          remotePartsPerReq = (int) (remotePartsPerReqDouble * mil);
          remoteResumePartsPerReq = (int) (remoteResumePartsPerReqDouble * mil);

          ckout << "INFO: ";
          ckout << "localNodes: " << localNodesPerReqDouble << endl;
          ckout << "INFO: ";
          ckout << "remoteNodes: " << remoteNodesPerReqDouble << endl;
          ckout << "INFO: ";
          ckout << "remoteResumeNodes: " << remoteResumeNodesPerReqDouble << endl;
          ckout << "INFO: ";
          ckout << "localParts: " << localPartsPerReqDouble << endl;
          ckout << "INFO: ";
          ckout << "remoteParts: " << remotePartsPerReqDouble << endl;
          ckout << "INFO: ";
          ckout << "remoteResumeParts: " << remoteResumePartsPerReqDouble << endl;
#endif

	if(prmSpecified(prm, "bGeometric")) {
	    ckerr << "WARNING: ";
	    ckerr << "bGeometric parameter ignored." << endl;
	    }
	if(bViscosityLimiterRemoved || iViscosityLimiterRemoved
	   || bViscosityLimitdtRemoved) {
	    ckerr << "WARNING: ";
	    ckerr << "the viscosity limiter was removed: bViscosityLimiter, "
		  << "iViscosityLimiter and bViscosityLimitdt are ignored." << endl;
	    }

	if(prmSpecified(prm, "iGasModel")) {
	    switch(iGasModel) {
	    case GASMODEL_ADIABATIC:
		param.bGasAdiabatic = 1;	
		break;
	    case GASMODEL_ISOTHERMAL:
		param.bGasIsothermal = 1;
		break;
	    case GASMODEL_COOLING:
		param.bGasCooling = 1;
		break;
		}
	    }
		
	if(param.bGasCooling && (param.bGasIsothermal || param.bGasAdiabatic)) {
	    ckerr << "WARNING: ";
	    ckerr << "More than one gas model set.  ";
	    ckerr << "Defaulting to Cooling.";
	    ckerr << endl;
	    param.bGasCooling = 1;
	    param.bGasAdiabatic = 0;
	    param.bGasIsothermal = 0;
	    }
	if(param.bGasAdiabatic && param.bGasIsothermal) {
	    ckerr << "WARNING: ";
	    ckerr << "Both adiabatic and isothermal set.";
	    ckerr << "Defaulting to Adiabatic.";
	    ckerr << endl;
	    param.bGasAdiabatic = 1;
	    param.bGasIsothermal = 0;
	    }
        if(param.dConstGamma <= 1.0) {
            ckerr << "dConstGamma relates pressure to internal energy and must be greater than 1.0";
            ckerr << endl;
            CkAbort("Bad value for dConstGamma");
            }
        if(param.iPressureGather < 0 || param.iPressureGather > 2)
            CkAbort("Bad value for iPressureGather");
#ifdef HYPCOND
        if(param.dThermalCondTau <= 0.0)
            CkAbort("dThermalCondTau must be greater than 0");
#endif
#ifdef MHD
        if (param.iDivBCleanInterval < 1) param.iDivBCleanInterval = 1;
        // The static cleaning's wave: Courant 0.4 is stable, 0.8 diverged
        // (cosmo box, sigma 1)
        if (param.bDivBClean && param.dDivBCleanCourant > 0.5) {
            ckerr << "WARNING: dDivBCleanCourant " << param.dDivBCleanCourant
                  << " > 0.5: lowered to 0.5 (the static cleaning's wave diverged at 0.8)" << endl;
            param.dDivBCleanCourant = 0.5;
            }
        // Keep the parabolic damping of the static divB cleaning stable.
        if (param.bDivBClean && param.dDivBCleanSigma > 0.0 &&
            param.dDivBCleanCourant*param.dDivBCleanSigma > 1.0) {
            double dCleanCourantOld = param.dDivBCleanCourant;
            param.dDivBCleanCourant = 0.9/param.dDivBCleanSigma;
            ckerr << "WARNING: dDivBCleanCourant*dDivBCleanSigma > 1: lowered dDivBCleanCourant "
                  << dCleanCourantOld << " -> " << param.dDivBCleanCourant << endl;
            }
#endif
        
	if(prmSpecified(prm, "bBulkViscosity")) {
	    ckerr << "WARNING: ";
	    ckerr << "bBulkViscosity parameter ignored." << endl;
	    }
#ifdef COOLING_NONE
        CkMustAssert(!param.bGasCooling, "Gas cooling requested but not compiled in");
#endif
	if(param.bGasCooling) {
	    CkAssert(prmSpecified(prm, "dMsolUnit")
		     && prmSpecified(prm, "dKpcUnit"));
	    }
	if((param.bFeedback || param.bStarForm) && !param.bDoGas) {
	    ckerr << "WARNING: star formation set without enabling SPH" << endl;
	    ckerr << "Enabling SPH" << endl;
	    param.bDoGas = 1;
	    }
        if(!param.bStarForm && !prmSpecified(prm, "bDoStellarLW")) {
            // Stellar LW output is meaningless if we are not forming stars.
            param.bDoStellarLW = 0;
            }
	if(param.bDoGas && !(param.bGasCooling || param.bGasAdiabatic
			     || param.bGasIsothermal)) {
	    ckerr << "Defaulting to Adiabatic Gas Model." << endl;
	    param.bGasAdiabatic = 1;
	    }
        if(!param.bDoGas) {
            param.bSphStep = 0;
            param.bDtAdjust = 0; // DtAdjust only affects gas
            }
#if WENDLAND == 1
        if(param.bDoGas && param.nSmooth < 32) {
            ckerr << "WARNING: nSmooth < 32 with WENDLAND kernel." << endl;
            ckerr << "WARNING: M4 kernel with be used for smoothing." << endl;
            }
#endif
#include "physconst.h"
	/*
	 ** Convert kboltz/mhydrogen to system units, assuming that
	 ** G == 1.
	 */
	if(prmSpecified(prm, "dMsolUnit") &&
	   prmSpecified(prm, "dKpcUnit")) {
		param.dGasConst = param.dKpcUnit*KPCCM*KBOLTZ
			/MHYDR/GCGS/param.dMsolUnit/MSOLG;
                double dTuFac = param.dGasConst/(param.dConstGamma-1)/param.dMeanMolWeight;
                param.dMaxEnergy *= dTuFac;
		/* code energy per unit mass --> erg per g */
		param.dErgPerGmUnit = GCGS*param.dMsolUnit*MSOLG
		    /(param.dKpcUnit*KPCCM);
		/* code density --> g per cc */
		param.dGmPerCcUnit = (param.dMsolUnit*MSOLG)
		    /pow(param.dKpcUnit*KPCCM,3.0);
		/* code time --> seconds */
		param.dSecUnit = sqrt(1/(param.dGmPerCcUnit*GCGS));
		/* code comoving density --> g per cc = param.dGmPerCcUnit (1+z)^3 */
		param.dComovingGmPerCcUnit = param.dGmPerCcUnit;
#ifdef SUPERBUBBLE
        /* Thermal conductivity, c.f. Tielens p. 448 
           Heat flux = K(T) grad T,  dE/dt = div K(T) grad T   E = rho u
              K(T) = 6.1e-7 T^2.5 erg s^-1 deg^-7/2 cm^-1 
              Silich: B-field reduces K(T) by ~ factor 10
           we use du/dt = div k(u)/rho grad u    
              u erg/gm = 1.5 k_B / (0.6*m_H) T  (ionized) */
        /* Heat flux is k(u) u^2.5 grad u saturating at n_e 3/2 k T_e v_e 
           k(u) u^2.5 has units of erg (erg/g)^-1 s^-1 cm^-1
           saturation value ~ 17 rho c_s h  (g s^-1 cm^-1)
           Assuming primordial v_e ~ 33 c_s, n_e ~ 0.52 n, grad u ~ u/h
           So dThermalCondSatCoeff ~ 17, so time is 1/17 Courant time */

        /* Convert K(T) to k(u)  erg s^-1 (erg/gm)^-7/2 cm^-1 */
        param.dThermalCondCoeffCode = param.dThermalCondCoeff
            *pow(1.5*KBOLTZ/(0.6*MHYDR),-3.5);
        /* Convert K2(T) to k2(u)  erg s^-1 (erg/gm)^-3/2 cm^-1 */
        param.dThermalCond2CoeffCode = param.dThermalCond2Coeff
            *pow(1.5*KBOLTZ/(0.6*MHYDR),-1.5);
        /* Convert to code units */
        param.dThermalCondCoeffCode /= 
            pow(param.dErgPerGmUnit,-3.5)
            *param.dErgPerGmUnit*param.dGmPerCcUnit
            *pow(param.dKpcUnit*KPCCM,2.0)
            /param.dSecUnit;
        param.dThermalCond2CoeffCode /= 
            pow(param.dErgPerGmUnit,-1.5)
            *param.dErgPerGmUnit*param.dGmPerCcUnit
            *pow(param.dKpcUnit*KPCCM,2.0)
            /param.dSecUnit;
        /* You enter effective thermal coefficient e.g. kappa0=6.1d-7 erg s^-1 K^-7/2 cm^-1 
           Code then multiplies by prefactors to 4/25 kappa0 mmw/k (1.5k/mmw)^-5/2 */
        param.dEvapCoeffCode = param.dEvapCoeff*pow(32./param.nSmooth,.3333333333)*
            4/25.*(0.6*MHYDR)/KBOLTZ*pow(1.5*KBOLTZ/(0.6*MHYDR),-2.5);
        /* Convert final units: g/cm/s (erg/g)^-2.5 to code units 
               [Later: Multiply by u^5/2 and multiply a length gives mdot   units g/s] */
        param.dEvapCoeffCode /= 
            pow(param.dErgPerGmUnit,-2.5)
            *param.dGmPerCcUnit*pow(param.dKpcUnit*KPCCM,2.0)
            /param.dSecUnit;
#else
#ifdef BAROTROPIC
        // Using the superbubble parameters for less clutter in implementation of barotropic EOS for MHD collapse case
        param.dThermalCondCoeffCode = (5.0279933*1e18/param.dMsolUnit)/(pow(3.24077929/param.dKpcUnit,3));  // RHO_C for barotropic EOS in MHD collapse test [msolpc^-3];
        param.dThermalCond2CoeffCode = ((0.2*1e-17*3.24077929/param.dKpcUnit)*param.dSecUnit); //// c_(s,0) for barotropic EOS in MHD collapse test (m/s);
        param.dEvapCoeffCode = 0;  
#else
#ifdef SPIN
	param.dThermalCondCoeffCode = 0.0;
	param.dThermalCond2CoeffCode = 0.1; //// isothermal disk scale height;
	param.dEvapCoeffCode = 0.0;
#else
        param.dThermalCondCoeffCode = 0;
        param.dThermalCond2CoeffCode = 0;
        param.dEvapCoeffCode = 0;
#endif
#endif
#endif
		}

#ifdef SUPERBUBBLE
        if (param.bThermalCondLinearCodeUnits)
            param.dThermalCondCoeffCode = param.dThermalCondCoeff;
#endif
#ifndef DIFFUSION
        CkMustAssert(!prmSpecified(prm,"dMetalDiffusionCoeff"), "Metal Diffusion Rate specified but not compiled for\nUse -DDIFFUSION during compilation\n");
#endif
#ifdef NODIFFUSIONTHERMAL
        CkMustAssert(!prmSpecified(prm, "dThermalDiffusionCoeff"), "Thermal Diffusion Rate specified but not compiled for\n");
#endif

        if (domainDecomposition == SFC_peano_dec) peanoKey = 3;
        if (domainDecomposition == SFC_peano_dec_2D) peanoKey = 2;
        if (domainDecomposition == SFC_peano_dec_3D) peanoKey = 3;

	// hardcoding some parameters, later may be full options
	if(domainDecomposition==ORB_dec || domainDecomposition==ORB_space_dec){
	    useTree = Binary_ORB;
	    // CkAbort("ORB decomposition known to be bad and not implemented");
	    }
	else { useTree = Binary_Oct; }

#define xstr(s) str(s)
#define str(s) #s
	ckerr << "ChaNGa version " << xstr(NBODY_PACKAGE_VERSION) << ", commit "
              << Cha_CommitID << endl;
#undef str
#undef xstr
        ckerr << "Running on " << CkNumPes() << " processors/ "<< CkNumNodes() <<" nodes with " << numTreePieces << " TreePieces" << endl;

	if (verbosity) 
	  ckerr << "yieldPeriod set to " << _yieldPeriod << endl;
    CkMustAssert(_cacheLineDepth >= 0, "Cache Line depth must be greater than or equal to 0");

        if(verbosity)
          ckerr << "Prefetching..." << (_prefetch?"ON":"OFF") << endl;
  
        if (verbosity)
	  ckerr << "Number of chunks for remote tree walk set to " << _numChunks << endl;
    CkMustAssert(_numChunks > 0, "Number of chunks for remote tree walk must be greater than 0");

        if(verbosity)
          ckerr << "Chunk Randomization..." << (_randChunks?"ON":"OFF") << endl;
  
	if(param.achInFile[0]) {
	    basefilename = param.achInFile;
	}else{
		ckerr<<"Base file name missing\n";
		CkExit();
	}

        if (_nocache) _cacheLineDepth = 0;

	if(verbosity) {
	  ckerr<<"cache "<<_cache << (_nocache?" (disabled)":"") <<endl;
	  ckerr<<"cacheLineDepth "<<_cacheLineDepth<<endl;
        }
	if (verbosity) {
	  ckerr << "Verbosity level " << verbosity << endl;
        }
        if(verbosity) {
          switch(domainDecomposition){
          case SFC_dec:
            ckerr << "Domain decomposition...SFC Morton" << endl;
            break;
          case Oct_dec:
            ckerr << "Domain decomposition...Oct" << endl;
            break;
          case ORB_dec:
            ckerr << "Domain decomposition...ORB" << endl;
            break;
          case ORB_space_dec:
            ckerr << "Domain decomposition...ORB space" << endl;
            break;
          case SFC_peano_dec:
            ckerr << "Domain decomposition...SFC Peano-Hilbert" << endl;
            break;
          case SFC_peano_dec_3D:
            ckerr << "Domain decomposition... new SFC Peano-Hilbert" << endl;
            break;
          case SFC_peano_dec_2D:
            ckerr << "Domain decomposition... 2D SFC Peano-Hilbert" << endl;
            break;
          default:
            CkAbort("None of the implemented decompositions specified");
          }
        }

        CkMustAssert(numTreePieces >= CkNumPes(),
                     "We need at least one treepiece on each processor");
	CkArrayOptions opts(numTreePieces); 
#ifdef ROUND_ROBIN_WITH_OCT_DECOMP
	if (domainDecomposition == Oct_dec) {
            CProxy_RRMap myMap=CProxy_RRMap::ckNew(); 
            opts.setMap(myMap);
	} else {
#endif
            CProxy_DefaultArrayMap myMap = CProxy_DefaultArrayMap::ckNew();
            opts.setMap(myMap);
#ifdef ROUND_ROBIN_WITH_OCT_DECOMP
	}
#endif

	CProxy_TreePiece pieces = CProxy_TreePiece::ckNew(opts);

        prjgrp = CProxy_ProjectionsControl::ckNew();

	treeProxy = pieces;
        writeProxy = CProxy_Writer::ckNew();
#ifdef REDUCTION_HELPER
        reductionHelperProxy = CProxy_ReductionHelper::ckNew();
#endif
	opts.bindTo(treeProxy);
	lvProxy = CProxy_LvArray::ckNew(opts);
	// Create an array for the smooth reductions
	smoothProxy = CProxy_LvArray::ckNew(opts);
	// Create an array for the gravity reductions
	gravityProxy = CProxy_LvArray::ckNew(opts);
	coolMgrProxy = CProxy_CoolingMgr::ckNew();
#ifdef PUSH_GRAVITY
	pushGravityMgrProxy = CProxy_PushGravityMgr::ckNew();
#endif

        peTreeMergerProxy = CProxy_PETreeMerger::ckNew();
        dfDataProxy = CProxy_DumpFrameData::ckNew();

#ifdef CUDA
	peNodeLocalListProxy = CProxy_PEList::ckNew(1, 0, 0);
	peNodeRemoteListProxy = CProxy_PEList::ckNew(1, 1, 0);
	peNodeRemoteResumeListProxy = CProxy_PEList::ckNew(1, 1, 1);
	pePartLocalListProxy = CProxy_PEList::ckNew(0, 0, 0);
	pePartRemoteListProxy = CProxy_PEList::ckNew(0, 1, 0);
	pePartRemoteResumeListProxy = CProxy_PEList::ckNew(0, 1, 1);
#endif
	
	// create CacheManagers
	// Gravity particles
	cacheGravPart = CProxy_CkCacheManager<KeyType>::ckNew(cacheSize, pieces.ckLocMgr()->getGroupID());
	// Smooth particles
	cacheSmoothPart = CProxy_CkCacheManager<KeyType>::ckNew(cacheSize, pieces.ckLocMgr()->getGroupID());
	// Nodes
#if CHANGA_SMPCACHE
	CkGroupID nodeCacheLocMgr = pieces.ckLocMgr()->getGroupID();
	cacheNode = CProxy_NodeCache::ckNew(1, &nodeCacheLocMgr);
#else
	cacheNode = CProxy_CkCacheManager<KeyType>::ckNew(cacheSize, pieces.ckLocMgr()->getGroupID());
#endif

	//create the DataManager
	CProxy_DataManager dataManager = CProxy_DataManager::ckNew(pieces);
	dataManagerID = dataManager;
        dMProxy = dataManager;
	CProxy_TreePieceReplica tpReplica = CProxy_TreePieceReplica::ckNew();
	tpReplicaProxy = tpReplica;
  nodeLBMgrProxy = CProxy_IntraNodeLBManager::ckNew(1,pieces.ckLocMgr()->getGroupID());
  sfcDistHelperProxy = CProxy_SFCDistHelper::ckNew();

	streamingProxy = pieces;

	//create the Sorter
	sorter = CProxy_Sorter::ckNew(0);

  CkLoop_Init(threadNum);

	if(verbosity)
	  ckerr << "Created " << numTreePieces << " pieces of tree" << endl;
	
	CProxy_Main(thishandle).setupICs();
}

/// 
/// @brief Restart Main constructor
///
/// This is only called when restarting from a checkpoint.
///
Main::Main(CkMigrateMessage* m) : CBase_Main(m) {
    bufferMainOutput();
    args = (CkArgMsg *)malloc(sizeof(*args));
    args->argv = CmiCopyArgs(((CkArgMsg *) m)->argv);
    mainChare = thishandle;
    bIsRestarting = 1;
    iCoolTimeGen = 0;
    bBFieldFromFile = 0;   // checkpoint holds the evolved variable already
    bSphStepZero = 0;
    iDivBCleanStepCount = 0;
    dDivBCleanDtMin = 1.0;
    bHaveAlpha = 1;
#ifdef OUTURBDRIVER
    outurb = NULL;
#endif
    CkPrintf("Main(CkMigrateMessage) called\n");
    sorter = CProxy_Sorter::ckNew(0);
    }


/// @brief entry method to cleanly shutdown.  Only used for debugging.
void Main::niceExit() {
  static unsigned int count = 0;
  if (++count == numTreePieces) CkExit();
}

/// @brief determine start time of simulation
///
/// Function to determine the start time of the simulation.
/// Modifies dTime member of main.
void Main::getStartTime() 
{
	// Grab starting time.
	if(param.csm->bComove) {
	    if(param.csm->dHubble0 == 0.0) {
		ckerr << "No hubble constant specified" << endl;
		CkExit();
		return;
		}
	    /* input time is expansion factor.  Convert */
	    double dAStart = treeProxy[0].ckLocal()->dStartTime;
            if(dAStart <= 0.0) {
                ckerr << "Attempt to start at infinite redshift" << endl;
                CkExit();
                return;
                }
	    double z = 1.0/dAStart - 1.0;
	    double aTo, tTo;
	    dTime = csmExp2Time(param.csm, dAStart);
	    if (verbosity > 0)
		ckout << "Input file, Time:" << dTime << " Redshift:" << z
		      << " Expansion factor:" << dAStart << endl;
	    if (prmSpecified(prm,"dRedTo")) {

                aTo = 1.0/(param.dRedTo + 1.0);
                tTo = csmExp2Time(param.csm,aTo);
                if (verbosity > 0)
                    ckout << "Simulation to Time:" << tTo << " Redshift:"
                          << 1.0/aTo - 1.0 << " Expansion factor:" << aTo
                          << endl;
                if (tTo < dTime) {
                    ckerr << "Badly specified final redshift, check -zto parameter."
                          << endl;
                    CkExit();
                    } 

		if (!prmArgSpecified(prm,"nSteps") &&
		    prmArgSpecified(prm,"dDelta")) {

		    param.nSteps = (int)ceil((tTo-dTime)/param.dDelta)+param.iStartStep;
		    }
		else if (!prmArgSpecified(prm,"dDelta") &&
			 prmArgSpecified(prm,"nSteps")) {
		    if(param.nSteps != 0)
			param.dDelta =
				(tTo-dTime)/(param.nSteps - param.iStartStep);
		    else
			/* set dDelta to a non-zero value so timestep
			 * adjustment works. */
			param.dDelta = 1.0;
		    }
		else if (!prmSpecified(prm,"nSteps") &&
			 prmFileSpecified(prm,"dDelta")) {
		    param.nSteps = (int)ceil((tTo-dTime)/param.dDelta) + param.iStartStep;
		    }
		else if (!prmSpecified(prm,"dDelta") &&
			 prmFileSpecified(prm,"nSteps")) {
		    if(param.nSteps != 0)
			param.dDelta =	(tTo-dTime)/(param.nSteps
							 - param.iStartStep);
		    else
			/* set dDelta to a non-zero value so timestep
			 * adjustment works. */
			param.dDelta = 1.0;
		    }
		}
	    else {
		tTo = dTime + (param.nSteps-param.iStartStep)*param.dDelta;
		aTo = csmTime2Exp(param.csm,tTo);
		if (verbosity > 0)
		    ckout << "Simulation to Time:" << tTo << " Redshift:"
			  << 1.0/aTo - 1.0 << " Expansion factor:"
			  << aTo << endl;
		}
	    // convert to canonical comoving coordinates.
	    treeProxy.velScale(dAStart*dAStart, CkCallbackResumeThread());
	    }
	else {  // not Comove
	    dTime = treeProxy[0].ckLocal()->dStartTime; 
	    if(verbosity > 0)
		ckout << "Input file, Time:" << dTime << endl;
	    double tTo = dTime + (param.nSteps-param.iStartStep)*param.dDelta;
	    if (verbosity > 0) {
		ckout << "Simulation to Time:" << tTo << endl;
		}
	    }
        if(param.nSteps == 0 && !isfinite(1.0/param.dDelta)) {
            /* set dDelta to a non-zero value so timestep
             * adjustment works. */
            param.dDelta = 1.0;
        }
    }

/// @brief Return true if we need to write an output
/// 
/// Advances iOut attribute, therefore this can only be called once
/// per timestep.
///
int Main::bOutTime()
{	
    if (iOut < vdOutTime.size()) {
	if (dTime >= vdOutTime[iOut]) {
	    ++iOut;
	    return(1);
	    }
	else return(0);
	}
    else return(0);
    }

///
/// @brief Read in desired output times and reshifts from a file
///
/// Fills in the vdOutTime vector by reading the .red file
///
void Main::getOutTimes()
{
    FILE *fp;
    int ret;
    double z,a,n,t;
    char achIn[80];
    string achFileName = string(param.achOutName) + ".red";
	
    fp = fopen(achFileName.c_str(),"r");
    if (!fp) {
	if (verbosity && param.csm->bComove)
	    cerr << "WARNING: Could not open redshift input file: "
		 << achFileName << endl;
	return;
	}
    while (1) {
	if (!fgets(achIn,80,fp))
	    break;
	
        ret = 1; // default return if redshift is invalid
	switch (achIn[0]) {
	case 'z':
            if(!param.csm->bComove) {
                cerr << "WARNING: output redshift invalid in non-comoving coordinates" << endl;
                break;
                }
	    ret = sscanf(&achIn[1],"%lf",&z);
	    if (ret != 1) break;
	    a = 1.0/(z+1.0);
	    vdOutTime.push_back(csmExp2Time(param.csm,a));
	    break;
	case 'a':
            if(!param.csm->bComove) {
                cerr << "WARNING: output expansion invalid in non-comoving coordinates" << endl;
                break;
                }
	    ret = sscanf(&achIn[1],"%lf",&a);
	    if (ret != 1) break;
	    vdOutTime.push_back(csmExp2Time(param.csm,a));
	    break;
	case 't':
	    ret = sscanf(&achIn[1],"%lf",&t);
	    if (ret != 1) break;
	    vdOutTime.push_back(t);
	    break;
	case 'n':
	    ret = sscanf(&achIn[1],"%lf",&n);
	    if (ret != 1) break;
	    vdOutTime.push_back(dTime + (n-0.5)*param.dDelta);
	    break;
	default:
            if(!param.csm->bComove) {
                cerr << "WARNING: output redshift invalid in non-comoving coordinates" << endl;
                break;
                }
	    ret = sscanf(achIn,"%lf",&z);
	    if (ret != 1) break;
	    a = 1.0/(z+1.0);
	    vdOutTime.push_back(csmExp2Time(param.csm,a));
	    }
	if (ret != 1)
	    break;
	}
    /*
     ** Now sort the array of output times into ascending order.
     */
    vdOutTime.quickSort();
    fclose(fp);
    }

// determine if we need a smaller step for dumping frames
inline int Main::nextMaxRungIncDF(int nextMaxRung) 
{
    if (bDumpFrame && nextMaxRung < df[0]->iMaxRung)
	nextMaxRung = df[0]->iMaxRung;
    return nextMaxRung;
}

#ifdef CUDA
/// @brief Path iPathTest lost (its mean is the larger) on a rung where both
/// paths ran with at most half (CPU) or at least twice (GPU) nActive
/// actives: the CPU's time grows faster with the actives than the GPU's.
bool GravPathChoice::lostElsewhere(int iPathTest, int64_t nActive) const
{
    for(int r = 0; r <= MAXRUNG; r++) {
        const double *tm = tMean[r];
        if(tm[0] == 0.0 || tm[1] == 0.0 || tm[iPathTest] <= tm[1-iPathTest])
            continue;
        const int64_t n = nAct[r][iPathTest];
        if(iPathTest == 0 ? 2*n <= nActive : n >= 2*nActive)
            return true;
    }
    return false;
}

/// @brief The CPU was faster on a rung where both paths ran with at least
/// half nActive actives.
bool GravPathChoice::cpuWonWith(int64_t nActive) const
{
    for(int r = 0; r <= MAXRUNG; r++) {
        const double *tm = tMean[r];
        if(tm[0] > 0.0 && tm[1] > 0.0 && tm[0] < tm[1]
           && 2*nAct[r][0] >= nActive)
            return true;
    }
    return false;
}

/// @brief The path of the next gravity call on rung iRung with nActive
/// actives (0: CPU, 1: GPU): first the GPU, then the CPU, unless one lost
/// elsewhere (lostElsewhere()) or the CPU try may be long (the GPU took
/// more than tCpuTryMax and cpuWonWith() fails); then the faster one,
/// trying the other one every nTry[iRung] calls when it was close or the
/// actives changed.
int GravPathChoice::choose(int iRung, int64_t nActive)
{
    bTry = false;
    nActCur = nActive;
    const double *tm = tMean[iRung];
    if(tm[1] == 0.0 && !lostElsewhere(1, nActive))
        return 1;
    if(tm[0] == 0.0 && !lostElsewhere(0, nActive)
       && (tm[1] == 0.0 || tm[1] <= tCpuTryMax || cpuWonWith(nActive)))
        return 0;
    if(tm[0] == 0.0 || tm[1] == 0.0)     // the other path not tried
        return tm[0] > 0.0 ? 0 : 1;
    const int p = iPath[iRung];
    if(++nSinceTry[iRung] >= nTry[iRung]) {
        nSinceTry[iRung] = 0;
        const int64_t nLo = std::min(nActive, nAct[iRung][1-p]);
        const int64_t nHi = std::max(nActive, nAct[iRung][1-p]);
        if(tm[1-p] < 1.5*tm[p] || nHi > 2*std::max<int64_t>(nLo, 1)) {
            bTry = true;
            return 1 - p;
        }
    }
    return p;
}

/// @brief Record the phase time t of a call on path iPathUsed: a try of the
/// other path replaces its mean, a call on the rung's path updates it.  The
/// rung switches path when the other one is more than 5% faster.
void GravPathChoice::record(int iRung, int iPathUsed, double t)
{
    double &tm = tMean[iRung][iPathUsed];
    tm = (bTry || tm == 0.0) ? t : 0.7*tm + 0.3*t;
    nAct[iRung][iPathUsed] = nActCur;
    const int p = iPath[iRung];
    if(tMean[iRung][1-p] > 0.0 && tMean[iRung][1-p] < 0.95*tMean[iRung][p]) {
        iPath[iRung] = 1 - p;
        nTry[iRung] = nTryMin;
        nSinceTry[iRung] = 0;
    }
    else if(bTry)
        nTry[iRung] = std::min(2*nTry[iRung], nTryMax);
    bTry = false;
}

/// @brief Print the gravity times of the processes (the maxima over the
/// processes of DataManager::gravityRecord()): this call, and the mean on
/// the CPU, on the GPU and on the faster path of each process, which a
/// choice per process would give.
static void gravPathReport(CkReductionMsg *msg, int iRung)
{
    if(msg->getSize() != DataManager::nGravRecord*sizeof(double))
        return;
    const double *rec = (const double *)msg->getData();
    CkPrintf("Gravity per process (rung %d): slowest %g s, at most %.0f actives; slowest mean CPU %g GPU %g s, on each process's faster path %g s\n",
             iRung, rec[3], rec[4], rec[0], rec[1], rec[2]);
}
#endif

/// @brief wait for gravity in the case of concurrent SPH
inline void Main::waitForGravity(const CkCallback &cb, double startTime,
                                 int activeRung) 
{
    if(param.bConcurrentSph && param.bDoGravity) {
        CkReductionMsg *msgGrav = (CkReductionMsg *)cb.thread_delay();
#ifdef CUDA
        if(iGravPathPending >= 0)
            gravPathReport(msgGrav, activeRung);
#endif
        CkFreeMsg(msgGrav);
    }
        double tGrav = CkWallTimer()-startTime;
        timings[activeRung].tGrav += tGrav;
        CkPrintf("Calculating gravity and SPH took %g seconds.\n", tGrav);
#ifdef CUDA
        if(iGravPathPending >= 0) {
            gravPath.record(activeRung, iGravPathPending, tGrav);
            iGravPathPending = -1;
        }
#endif
#ifdef SELECTIVE_TRACING
        turnProjectionsOff();
#endif
    }

#ifdef COLLISION

///
/// @brief Alternative version of 'advanceBigStep' which is used when
//         collision stepping is enabled
/// @param iStep The current step number.
///
/// This method also implements the "Kick Drift Kick" hierarchial
/// timestepping algorithm. Particles can step on either the base
/// rung or the collision rung. After the initial 'kick', the
/// updated velocities are used to determine which particles need to
/// be placed on the collision step rung. These particles are then
/// unkicked and rekicked with the smaller timestep.

void Main::advanceBigCollStep(int iStep) {
  int currentStep = 0; // the current timestep within the big step
  int activeRung = 0;  // the minimum rung that is active
  int nextMaxRung = 0; // the rung that determines the smallest time for advancing

  // We need to know the velocities for the current step in order to decide whether
  // collision stepping is necessary. To do this, we will do an opening kick, check
  // for near-collisions, and then undo the kick and evolve the simulation as in
  // 'advanceBigStep'.

  // Do the opening kick (is this still the right way?)
  CkCallback cbNull(CkCallback::invalid);
  kick(false, activeRung, activeRung, cbNull, 0.0);
  
  ckout << "Checking for near collisions ...";
     
  double startTime = CkWallTimer();
  treeProxy.buildTree(bucketSize, CkCallbackResumeThread());
  timings[activeRung].tTBuild += CkWallTimer() - startTime;

  startTime = CkWallTimer();
  doNearCollisions(dTime, param.dDelta, activeRung);
  timings[activeRung].tColl += CkWallTimer() - startTime;

  CkReductionMsg *msgChk;
  treeProxy.getNeedCollStep(param.collision.iCollStepRung, CkCallbackResumeThread((void*&)msgChk));
  int iNeedSubsteps = *(int *)msgChk->getData();
  delete msgChk;

  if (iNeedSubsteps > 0) {
      ckout << " " << iNeedSubsteps <<  " particles are on a near collision course and will be stepped on rung "
            << param.collision.iCollStepRung << " \n";
      // Place the central star (assuming its particle 0) on the collision stepping rung
      treeProxy.placeOnCollRung(0, param.collision.iCollStepRung, CkCallbackResumeThread());
  } else ckout << "Not needed\n";

  startTime = CkWallTimer();
  treeProxy.finishNodeCache(CkCallbackResumeThread());
  timings[activeRung].tCache += CkWallTimer() - startTime;

  // At this point, the 'rung' field of any near-colliding particles should be set
  // We can probably get rid of the 'getNeedCollStep' function now
  
  // If we are collsion stepping, the star (p0) needs to go on the collision rung

  // Undo the opening kick
  treeProxy.unKickCollStep(activeRung, 0.5*param.dDelta, CkCallbackResumeThread());

  while (currentStep < MAXSUBSTEPS) {

    if(!param.bStaticTest) {
      CkAssert(param.dDelta != 0.0);
      timings[activeRung].count++;
      emergencyAdjust(activeRung);
      // Find new rung for active particles
      nextMaxRung = adjust(activeRung);
      if(currentStep == 0) rungStats();
      if(verbosity) ckout << "MaxRung: " << nextMaxRung << endl;

      CkAssert(nextMaxRung <= MAXRUNG); // timesteps WAY too short
 
      // Once per big step: a global round, which would hold up every
      // substep.
      if(verbosity > 1 || (verbosity && currentStep == 0))
	  memoryStats();
      // Opening Kick
      CkCallback cbNull(CkCallback::invalid); // Nothing to wait for
                                              // in opening Kick
      kick(false, activeRung, nextMaxRung, cbNull, 0.0);

      if(verbosity > 1)
	  memoryStats();
      // Dump frame may require a smaller step
      int driftRung = nextMaxRungIncDF(nextMaxRung);
      // Get number of drift steps from driftRung
      int driftSteps = 1;
      while(driftRung > nextMaxRung) {
	  driftRung--;
	  driftSteps <<= 1;
	  }
      driftRung = nextMaxRungIncDF(nextMaxRung);
      if(param.bDoGas && (driftRung == nextMaxRung)) {
	  driftRung++;
	  driftSteps <<=1;
	  }

      double dTimeSub = RungToDt(param.dDelta, driftRung);
      // Drift of smallest step
      for(int iSub = 0; iSub < driftSteps; iSub++) 
	  {
	      if(verbosity)
		  CkPrintf("Drift: Rung %d Delta %g\n", driftRung, dTimeSub);

          if (param.collision.bDelEjected)
              treeProxy.delEjected(param.collision.dDelDist, CkCallbackResumeThread());
          // Collision detection and response handling
          if (param.bCollision) {
              CkPrintf("Starting collision detection and response\n");

              treeProxy.buildTree(bucketSize, CkCallbackResumeThread());
              startTime = CkWallTimer();
              doCollisions(dTime, param.dDelta, activeRung, iStep, param.externalForce.dCentMass);
              double tColl = CkWallTimer() - startTime;
              timings[activeRung].tColl += tColl;
              treeProxy.finishNodeCache(CkCallbackResumeThread());
              }

              double startTime = CkWallTimer();
	      // Only effective if growmass parameters have been set.
	      growMass(dTime, dTimeSub);
	      // Are the GrowMass particles locked in place?
	      int nGrowMassDrift = param.nGrowMass;
	      if(param.bDynGrowMass) nGrowMassDrift = 0;
	      
	      double dDriftFac = csmComoveDriftFac(param.csm, dTime, dTimeSub);
	      double dKickFac = csmComoveKickFac(param.csm, dTime, dTimeSub);
	      bool bBuildTree = (iSub + 1 == driftSteps);
	      treeProxy.drift(dDriftFac, param.bDoGas, param.bGasIsothermal,
			      dKickFac, dTimeSub, nGrowMassDrift, bBuildTree,
                              param.dMaxEnergy,
			      CkCallbackResumeThread());
              double tDrift = CkWallTimer() - startTime;
              timings[activeRung].tDrift += tDrift;
              if(verbosity)
                  CkPrintf("Drift took %g seconds.\n", tDrift);

	      // Advance time to end of smallest step
	      dTime += dTimeSub;
	      currentStep += RungToSubsteps(driftRung);
	      /* 
	       ** Dump Frame
	       */
	      double dStep = iStep + ((double) currentStep)/MAXSUBSTEPS;
	      if (param.dDumpFrameTime > 0 && dTime >= df[0]->dTime)
		  DumpFrame(dTime, dStep );
	      else if(param.dDumpFrameStep > 0 && dStep >= df[0]->dStep) 
		  DumpFrame(dTime, dStep );
	      // Update uDot at the 1/2 way point.
	      if(param.bDoGas && (iSub+1 == driftSteps >> 1)) {
                  double duKick[MAXRUNG+1] = {};
                  double dStartTime[MAXRUNG+1] = {};

                  duKick[nextMaxRung] = 0.5*RungToDt(param.dDelta, nextMaxRung);
                  dStartTime[nextMaxRung] = dTime; // only updating this rung
                  updateuDot(nextMaxRung, duKick, dStartTime, 0, 0);
              }
          }
    }

    // determine largest timestep that needs a kick
    activeRung = 0;
    int tmpRung = currentStep;
    while (tmpRung &= ~MAXSUBSTEPS) {
      activeRung++;
      tmpRung <<= 1;
    }

    ckout << "\nStep: " << (iStep + ((double) currentStep)/MAXSUBSTEPS)
          << " Time: " << dTime
          << " Rungs " << activeRung << " to "
          << nextMaxRung << ". ";

    countActive(activeRung);
    
    if(verbosity > 1)
	memoryStats();

    /***** Resorting of particles and Domain Decomposition *****/
    domainDecomp(activeRung, false, nextMaxRung);

    if(verbosity > 1)
	memoryStats();
    /********* Load balancer ********/
    loadBalance(activeRung);

    if(verbosity > 1)
	memoryStats();

    /******** Tree Build *******/
    buildTree(activeRung);

    CkCallback cbGravity(CkCallback::resumeThread);

    if(verbosity > 1)
	memoryStats();
    double gravStartTime;
    startGravity(cbGravity, activeRung, &gravStartTime);
    if(param.bDoExternalForce)
        externalForce(activeRung);

    if(!param.bStaticTest) {
        // Closing Kick
        kick(true, activeRung, nextMaxRung, cbGravity, gravStartTime);
    }
    else
        waitForGravity(cbGravity, gravStartTime, activeRung);

    double startTime = CkWallTimer();
    treeProxy.finishNodeCache(CkCallbackResumeThread());
    double tCache = CkWallTimer() - startTime;
    timings[activeRung].tCache += tCache;
    if(verbosity)
        CkPrintf("Finish NodeCache took %g seconds.\n", tCache);
    flushMainOutput(false);

#ifdef CHECK_TIME_WITHIN_BIGSTEP
    if(param.iWallRunTime > 0 && ((CkWallTimer()-wallTimeStart) > param.iWallRunTime*60.)){
      CkPrintf("wall time %g exceeded limit %g within advancestep\n", CkWallTimer()-wallTimeStart, param.iWallRunTime*60.);
      CkExit();
    }
#endif
  }

  treeProxy.resetRungs(CkCallbackResumeThread());
  if (param.collision.bDelEjected)
      treeProxy.delEjected(param.collision.dDelDist, CkCallbackResumeThread());
}
#endif

/// @brief Perform domain decomposition
/// @param Active rung (or phase).
/// @param bKeepDomains Re-sort the particles into the existing domains.
/// @param iMaxRung Top rung of the big step (work weights of bWorkDD).

void Main::domainDecomp(int iPhase, bool bKeepDomains, int iMaxRung)
{
    double startTime = CkWallTimer();
    CkPrintf("Domain decomposition ... ");
    // determine new domains (true) or use existing domains (false)
    bool bDoDD = !bKeepDomains
        && param.dFracNoDomainDecomp*nTotalParticles < nActiveGrav;

    if (bDoDD) {
        sorter.startSorting(dataManagerID, ddTolerance,
                            CkCallbackResumeThread(), bDoDD, iMaxRung);
    } else {
      CkReductionMsg *isTPEmpty;
      treeProxy.unshuffleParticlesWoDD(CkCallbackResumeThread((void*&)isTPEmpty));

      // After shuffling of particles based on the previous boundaries, a
      // TreePiece whose domain received no particles cannot build its tree.
      // Key domains drop such domains; ORB domains need a new
      // decomposition.
      if (*((int*)isTPEmpty->getData())) {
        if (domainDecomposition != ORB_dec
            && domainDecomposition != ORB_space_dec)
          dropEmptyDomains();
        else
          sorter.startSorting(dataManagerID, ddTolerance,
                              CkCallbackResumeThread(), bDoDD, iMaxRung);
      }
      delete isTPEmpty;
    }
    double tDD = CkWallTimer()-startTime;
    timings[iPhase].tDD += tDD;
    CkPrintf("total %g seconds.\n", tDD);

    if(verbosity && !bDoDD)
        CkPrintf("Skipped DD\n");
}

/// @brief Drop the domains that received no particles in a re-sort into
/// the old domains (DataManager::dropEmptyDomains), and give the
/// TreePieces their new places.  A new decomposition would do the same
/// job at the cost of a full histogram and particle exchange.
void Main::dropEmptyDomains()
{
    CkReductionMsg *msg;
    dMProxy.collectEmptiedDomains(CkCallbackResumeThread((void*&)msg));
    std::vector<int> places;
    int nMaxBefore = 0;
    int64_t nSumBefore = 0;
    CkReduction::setElement *el = (CkReduction::setElement *)msg->getData();
    while(el != NULL) {
        const int *d = (const int *)el->data;
        const int nInt = el->dataSize/sizeof(int);
        for(int i = 0; i + 1 < nInt; i += 2) {
            places.push_back(d[i]);
            if(d[i + 1] > nMaxBefore)
                nMaxBefore = d[i + 1];
            nSumBefore += d[i + 1];
        }
        el = el->next();
    }
    delete msg;
    CkAssert(!places.empty());
    std::sort(places.begin(), places.end());
    dMProxy.dropEmptyDomains(places.size(), places.data(),
                             CkCallbackResumeThread());
    treeProxy.updatePlace(CkCallbackResumeThread());
    CkPrintf("dropped %d empty domains (particles before the re-sort: max %d, mean %.1f) ... ",
             (int)places.size(), nMaxBefore,
             nSumBefore/(double)places.size());
}

/// @brief Perform load balance.
/// @param iPhase Active rung (or phase).  -1 indicates initial LB.
void
Main::loadBalance(int iPhase)
{
    if(iPhase == -1) {
        CkPrintf("Initial load balancing ... ");
        treeProxy.balanceBeforeInitialForces(CkCallbackResumeThread());
    }
    else {
        double startTime = CkWallTimer();

        bool bDoLB = true;
        if(iPhase != -1) {
            int64_t nActivePart;
            if(iPhase == PHASE_FEEDBACK) {
                CkPrintf("Load balancer for star formation/feedback... ");
                nActivePart = nTotalSPH + nTotalStar;
            }
            else {
                CkPrintf("Load balancer ... ");
                nActivePart = nActiveGrav;
                if(nActiveSPH > nActivePart) nActivePart = nActiveSPH;
                }
            bDoLB = ((float)nActivePart/nTotalParticles > param.dFracLoadBalance) ?
                true : false;
        }
        else
            CkPrintf("Load balancer ... ");
        treeProxy.startlb(CkCallbackResumeThread(), iPhase, bDoLB);
        double tLB = CkWallTimer()-startTime;
        timings[iPhase].tLoadB += tLB;
        CkPrintf("took %g seconds.\n", tLB);
    }
}

#ifdef PUSH_GRAVITY
/// @brief Number of active particles below which gravity is pushed.
/// Push gravity saves the re-key, domain decomposition and load balancing
/// of a substep, while its own cost grows with the active particles and
/// does not fall with more processes: every process walks its tree for
/// every active particle.  So from 16 processes up the threshold is a fixed
/// count of active particles (-pushact).  On fewer processes the saving is
/// small and the threshold scales with them (-pushpp per process).
/// -pushpp 0 turns push gravity off at any process count.
double Main::pushThreshold() const
{
    if(param.dPushPerProcess <= 0)
        return 0;
    if(param.dPushActives > 0 && CkNumNodes() >= 16)
        return param.dPushActives;
    return param.dPushPerProcess*CkNumNodes();
}
#endif

/// @brief Build Tree
/// @param iPhase Active rung (or phase).
/// @param bReplicas Replicate the TreePieces (if -fntpr allows).
/// @brief Whether a substep keeps the particle keys and order of the
/// previous one: push gravity without a domain decomposition, no star
/// formation or feedback (they add particles and give new keys), and at
/// most nMaxStaleKeys such substeps in a row.  The tree is then built on
/// the old keys: the same nodes and buckets, with boxes and moments from
/// the current positions.  In a periodic box the drifts leave the particles
/// that cross its edge beyond it until new keys (DriftArgs::bDeferWrap), so
/// the last substep of a big step (rung 0) takes new keys, and outputs and
/// checkpoints see the particles in the box; so does every substep with
/// external forces, which act on the positions in the box.
bool Main::staleKeysOK(int activeRung, int64_t nActive)
{
#ifdef PUSH_GRAVITY
    if(nStaleKeys >= param.nMaxStaleKeys)
        return false;
    if(param.bPeriodic && (activeRung == 0 || param.bDoExternalForce))
        return false;
    if(!(pushThreshold() > nActive))
        return false;
    if(param.dFracNoDomainDecomp*nTotalParticles < nActive)
        return false;
    if((param.bStarForm || param.bFeedback)
       && param.stfm->isStarFormRung(activeRung))
        return false;
    return true;
#else
    return false;
#endif
}

/// @brief domainDecomp() of a substep that keeps the keys and order
/// (staleKeysOK()): no particle moves; the pieces only save the load of
/// the phase that ended, as before a re-sort.
void Main::keepKeys(int iPhase)
{
    double startTime = CkWallTimer();
    CkPrintf("Domain decomposition ... ");
    treeProxy.keepKeysNoSort(CkCallbackResumeThread());
    double tDD = CkWallTimer()-startTime;
    timings[iPhase].tDD += tDD;
    CkPrintf("total %g seconds.\n", tDD);
    if(verbosity)
        CkPrintf("Skipped DD, kept keys and order (%d)\n", nStaleKeys);
}

void Main::buildTree(int iPhase, bool bReplicas)
{
    dMProxy.clearRegisteredPieces(CkCallbackResumeThread());
#ifdef PUSH_GRAVITY
    bool bDoPush = pushThreshold() > nActiveGrav;
    if(bDoPush) CkPrintf("[main] fracActive %f PUSH_GRAVITY\n", 1.0*nActiveGrav/nTotalParticles);
#endif
    CkPrintf("Building trees ... ");
    double startTime = CkWallTimer();
#ifdef PUSH_GRAVITY
    // Always merge: SPH walks and push gravity use the merged node-level
    // tree
    treeProxy.buildTree(bucketSize, CkCallbackResumeThread(), true);
#else
    treeProxy.buildTree(bucketSize, CkCallbackResumeThread());
#endif

    if (_nTPReplicas > 0) {
        bool bReplicate = bReplicas
            && nActiveGrav >= param.dFracNoTPReplication * nTotalParticles;
        tpReplicaProxy.clearTable(bReplicate, CkCallbackResumeThread());
        if (bReplicate) {
            treeProxy.replicateTreePieces(CkCallbackResumeThread());
        }
    }

    double tTB =  CkWallTimer()-startTime;
    timings[iPhase].tTBuild += tTB;

    CkPrintf("took %g seconds.\n", tTB);

}

/// @brief Routine to start self gravity; if gravity is not being
/// calculated, then clear the accelerations.
/// @param cbGravity Callback if we overlapping gravity with SPH.
/// @param iActiveRung Rung (and higher) on which to calculate forces.
/// @param pointer to start time
void Main::startGravity(const CkCallback& cbGravity, int iActiveRung,
                        double *startTime)
{
    if(param.bDoGravity) {
#ifdef PUSH_GRAVITY
        bool bDoPush = pushThreshold() > nActiveGrav;
#endif
        updateSoft();
        if(param.csm->bComove) {
            double a = csmTime2Exp(param.csm,dTime);
            if (a >= param.daSwitchTheta) theta = param.dTheta2;
        }
        /******** Force Computation ********/
#ifdef SELECTIVE_TRACING
        turnProjectionsOn(iActiveRung);
#endif

        int bUseCpu = 1;
#ifdef CUDA
        // Below nGpuMinParts actives gravity runs on the CPU; above, on the
        // path that has been faster on this rung
        bool bGpuOK = nActiveGrav >= param.nGpuMinParts;
#ifdef PUSH_GRAVITY
        bGpuOK = bGpuOK && !bDoPush;
#endif
        iGravPathPending = -1;
        if(bGpuOK) {
            iGravPathPending = gravPath.choose(iActiveRung, nActiveGrav);
            bUseCpu = (iGravPathPending == 0);
            CkPrintf("Gravity will be calculated on the %s (rung %d mean time CPU %g GPU %g s%s)\n",
                     bUseCpu ? "CPU" : "GPU", iActiveRung,
                     gravPath.tMean[iActiveRung][0],
                     gravPath.tMean[iActiveRung][1],
                     gravPath.bTry ? ", trying it" : "");
        }
#endif
        CkPrintf("Calculating gravity (tree bucket, theta = %f) ... ", theta);
        *startTime = CkWallTimer();
        if(param.bConcurrentSph) {
#ifdef PUSH_GRAVITY
            if(bDoPush){
                treeProxy.startPushGravity(iActiveRung, theta, cbGravity);
            }
            else{
#endif
                treeProxy.startGravity(iActiveRung, bUseCpu, theta, cbGravity);

#ifdef PUSH_GRAVITY
            }
#endif
        }
        else {
#ifdef PUSH_GRAVITY
            if(bDoPush){
              treeProxy.startPushGravity(iActiveRung, theta, CkCallbackResumeThread());
            }
            else{
#endif

                treeProxy.startGravity(iActiveRung, bUseCpu, theta, CkCallbackResumeThread());

#ifdef PUSH_GRAVITY
            }
#endif

            double tGrav = CkWallTimer() - *startTime;
            timings[iActiveRung].tGrav += tGrav;
            CkPrintf("took %g seconds\n", tGrav);
#ifdef SELECTIVE_TRACING
            turnProjectionsOff();
#endif
            if(verbosity)
                memoryStatsCache();
        }
    }
    else {
        *startTime = CkWallTimer();
        treeProxy.initAccel(iActiveRung, CkCallbackResumeThread());
        }
}

/// @brief Apply external gravitational field.
/// @param iActiveRung Rung on which to apply forces.
void Main::externalForce(int iActiveRung)
{
    CkReductionMsg *msgFrameAcc;
    treeProxy.externalForce(iActiveRung, param.externalForce, param.bKepStep,
                              CkCallbackResumeThread((void*&)msgFrameAcc));
    // External gravity may accelerate the coordinate frame
    // (e.g. heliocentric coordinates.)  Retrieve any such acceleration
    // and apply it to the coordinate frame.
    double *frameAcc = (double *)msgFrameAcc->getData();
    Vector3D<double> frameAccVec(frameAcc[0], frameAcc[1], frameAcc[2]);
    treeProxy.applyFrameAcc(iActiveRung, frameAccVec, CkCallbackResumeThread());
    delete msgFrameAcc;
}

/// @brief Generation of the cooling time (z, dTimeCool): a new one only
/// when the time differs from the last one given to the processes, so that
/// they set their cooling tables only when the time changes
/// (DataManager::coolingSetTimeGen).
int Main::coolingTimeGen(double z, double dTimeCool)
{
    if(iCoolTimeGen == 0 || z != dCoolTimeZ || dTimeCool != dCoolTimeT) {
        iCoolTimeGen++;
        dCoolTimeZ = z;
        dCoolTimeT = dTimeCool;
    }
    return iCoolTimeGen;
}

/// @brief Set the cooling time of every process now.
void Main::coolingSetTime(double z, double dTimeCool)
{
    dMProxy.CoolingSetTime(coolingTimeGen(z, dTimeCool), z, dTimeCool,
                           CkCallbackResumeThread());
}

/// @brief The cooling time at dTime, for an entry whose pieces set it
/// (iGen 0 without cooling)
CoolTimeArgs Main::coolTimeArgs()
{
    CoolTimeArgs c;
    c.z = 1.0/csmTime2Exp(param.csm,dTime) - 1.0;
    c.dTime = dTime;
    c.iGen = param.bGasCooling ? coolingTimeGen(c.z, dTime) : 0;
    return c;
}

/// @brief Arguments of an update of uDot on rung iActiveRung (and the rungs
/// above it with bAll), as Main::updateuDot()
void Main::uDotArgs(int iActiveRung, const double duKick[],
                    const double dStartTime[], int bUpdateState, int bAll,
                    UDotArgs &u)
{
    double a = csmTime2Exp(param.csm,dTime);
    u.activeRung = iActiveRung;
    u.bCool = param.bGasCooling;
    u.bUpdateState = bUpdateState;
    u.bAll = bAll;
    u.bCkLoop = param.bCoolCkLoop;
    memcpy(u.duDelta, duKick, sizeof(u.duDelta));
    memcpy(u.dStartTime, dStartTime, sizeof(u.dStartTime));
    u.gammam1 = param.dConstGamma-1;
    u.dResolveJeans = param.dResolveJeans/a;
}

/// @brief Update time derivative of thermal energy
/// @param iActiveRung Rung (and higher) which to update
/// @param duKick Array of timesteps per rung
/// @param dStartTime Array of beginning times (simulation units) per rung
/// @param bUpdateState Whether to update the ionization fractions
/// @param bAll Whether to update all rungs below iActiveRung
/// @param iListRung >= 0: the pieces list their gas on rungs >= iListRung
/// for the following uDot updates of a fused substep
/// @param dBallMaxFac > 0: the pieces first set fBallMax of their gas to
/// dBallMaxFac*fBall (TreePiece::ballMax())
void Main::updateuDot(int iActiveRung, const double duKick[],
                      const double dStartTime[], int bUpdateState, int bAll,
                      int iListRung, double dBallMaxFac)
{
    double startTime = CkWallTimer();
#ifdef SELECTIVE_TRACING
    turnProjectionsOn(iActiveRung);
#endif
    if(verbosity)
        CkPrintf("uDot update: Rung %d ... ", iActiveRung);
    double a = csmTime2Exp(param.csm,dTime);
    // The pieces set the cooling time of their process
    const CoolTimeArgs ct = coolTimeArgs();
    treeProxy.updateuDot(iActiveRung, duKick, dStartTime, ct.iGen, ct.z,
                         ct.dTime, param.bGasCooling, bUpdateState, bAll,
                         (param.dConstGamma-1),
                         param.dResolveJeans/a,
                         param.bCoolCkLoop, iListRung, dBallMaxFac,
                         CkCallbackResumeThread());
    double tuDot = CkWallTimer() - startTime;
    timings[iActiveRung].tuDot += tuDot;
#ifdef SELECTIVE_TRACING
    turnProjectionsOff();
#endif
    if(verbosity)
        CkPrintf("took %g seconds.\n", tuDot);
}

/// @brief Update velocities
/// @param bClosing Is this a closing kick?
/// @param iActiveRung Rung (and higher) which to update
/// @param nextMaxRung Rung of smallest timestep to be taken
/// @param cbGravity Callback to wait for gravity (close only)
/// @param gravStartTime Timing start for gravity
///
/// Based on bClosing the velocities of particles on rung iActiveRung
/// through nextMaxRung are either moved to a 1/2 step based
/// on their rung (open) or moved from the 1/2 step to the end of the
/// step (close).
///
/// @brief Kick factors and energy time steps (k) and start times of the
/// uDot update (dStartTime) of the rungs iActiveRung to nextMaxRung, and
/// the other kick arguments.
void Main::kickArgs(bool bClosing, int iActiveRung, int nextMaxRung,
                    KickArgs &k, double dStartTime[])
{
    if(verbosity) {
        if(bClosing)
            CkPrintf("Kick Close:\n");
        else
            CkPrintf("Kick Open:\n");
    }
    for (int iRung=0; iRung<=MAXRUNG; iRung++) {
        k.duKick[iRung]=k.dKickFac[iRung]=0;
    }
    for(int iRung = iActiveRung; iRung <= nextMaxRung; iRung++) {
        double dTimeSub = RungToDt(param.dDelta, iRung);
        if(verbosity) {
            CkPrintf(" Rung %d: %g\n", iRung, 0.5*dTimeSub);
        }
        k.duKick[iRung] = 0.5*dTimeSub;
        if(bClosing) {
            dStartTime[iRung] = dTime - 0.5*dTimeSub;
            k.dKickFac[iRung] = csmComoveKickFac(param.csm,
                                                 dTime - 0.5*dTimeSub,
                                                 0.5*dTimeSub);
        } else {
            dStartTime[iRung] = dTime;
            k.dKickFac[iRung] = csmComoveKickFac(param.csm, dTime,
                                                 0.5*dTimeSub);
        }
    }
    double a = csmTime2Exp(param.csm,dTime);
    k.iKickRung = iActiveRung;
    k.bClosing = bClosing;
    k.bNeedVPred = param.bDoGas;
    k.bGasIsothermal = param.bGasIsothermal;
    k.dMaxEnergy = param.dMaxEnergy;
    k.gammam1 = param.dConstGamma-1;
    k.dThermalCondSatCoeff = param.dThermalCondSatCoeff/a;
    k.dMultiPhaseMaxTime = param.feedback->dMultiPhaseMaxTime;
    k.dMultiPhaseMinTemp = param.feedback->dMultiPhaseMinTemp;
    k.dEvapCoeff = param.dEvapCoeffCode*a;
    k.nSmooth = param.nSmooth;
}

void Main::kick(bool bClosing, int iActiveRung, int nextMaxRung,
                const CkCallback &cbGravity, double gravStartTime)
{
    KickArgs k;
    double dStartTime[MAXRUNG+1];
    kickArgs(bClosing, iActiveRung, nextMaxRung, k, dStartTime);
    if(param.bDoGas) {
        updateuDot(iActiveRung, k.duKick, dStartTime, 1, 1);
    }
    if(bClosing) // For a closing kick, gravity may not have finished
        waitForGravity(cbGravity, gravStartTime, iActiveRung);

    double startTime = CkWallTimer();
    treeProxy.kick(k.iKickRung, k.dKickFac, k.bClosing, k.bNeedVPred,
                   k.bGasIsothermal, k.dMaxEnergy, k.duKick, k.gammam1,
                   k.dThermalCondSatCoeff, k.dMultiPhaseMaxTime,
                   k.dMultiPhaseMinTemp, k.dEvapCoeff, k.nSmooth,
                   CkCallbackResumeThread());
    double tKick = CkWallTimer() - startTime;
    timings[iActiveRung].tKick += tKick;
    if(verbosity)
        CkPrintf("Kick took %g seconds.\n", tKick);
    if(bClosing) {
        // 1/2 step uDot update to end of step
        if(iActiveRung > 0 && param.bDoGas) {
            k.duKick[iActiveRung-1] = 0.5*RungToDt(param.dDelta, iActiveRung-1);
            dStartTime[iActiveRung-1] = dTime;
            updateuDot(iActiveRung-1, k.duKick, dStartTime, 0, 0);
        }
    }
}

/// @brief Arguments of a drift by dTimeSub from dTime
void Main::driftArgs(double dTimeSub, DriftArgs &d)
{
    d.dDelta = csmComoveDriftFac(param.csm, dTime, dTimeSub);
    d.dvDelta = csmComoveKickFac(param.csm, dTime, dTimeSub);
    d.duDelta = dTimeSub;
    d.dMaxEnergy = param.dMaxEnergy;
    d.bNeedVPred = param.bDoGas;
    d.bGasIsothermal = param.bGasIsothermal;
    // Are the GrowMass particles locked in place?
    d.nGrowMass = param.bDynGrowMass ? 0 : param.nGrowMass;
    d.nSmoothCorr = 0;
    d.dBallMaxFac = 0.0;
    d.bPressure = 0;
    d.press = GasPressureArgs();
    d.bDeferWrap = 0;
}

/// @brief Whether the particle updates between the force calculations of
/// the substeps run in fused broadcasts (closeSubstepFused(),
/// openSubstepFused()): not when Main has other work between them (frames,
/// growing masses, sinks, AGORA feedback, memory
/// statistics), nor with collisions.
bool Main::fusedSubsteps()
{
#if defined(COLLISION) || COSMO_STATS > 0
    return false;
#else
    return param.bFuseSubsteps && !param.bStaticTest && !bDumpFrame
        && param.dDumpFrameTime <= 0 && param.dDumpFrameStep <= 0
        && param.nGrowMass == 0 && verbosity <= 1
        && !param.sinks.bDoSinks && !param.sinks.bSinkForm
        && !param.feedback->bAGORAFeedback;
#endif
}

/// @brief The opening kick and the drift of a substep in two broadcasts
/// (one without gas) of TreePiece::openSubstep(): truncation of the top
/// rung (iTruncRung >= 0), opening uDot, kick and drift to the half step
/// of the gas on the top rung; then uDot of that gas at the half step,
/// count of the particles active in the next force calculation (nActive)
/// and drift to the end, of the other particles by both halves in one
/// sweep.  The values are those of the two drifts of the drift loop of
/// advanceBigStep(); dTime and currentStep advance as there.
void Main::openSubstepFused(int activeRung, int nextMaxRung, int iTruncRung,
                            int &currentStep, int64_t nActive[2],
                            CkReductionMsg *&msgBox)
{
    // No frames (fusedSubsteps()): with gas two drifts on the rung above
    // the top rung, else one on the top rung
    int driftRung = nextMaxRung;
    int driftSteps = 1;
    if(param.bDoGas) {
        driftRung++;
        driftSteps = 2;
    }
    const double dTimeSub = RungToDt(param.dDelta, driftRung);
    // The rung of the next force calculation, as in advanceBigStep()
    int nextActiveRung = 0;
    int tmpRung = currentStep + driftSteps*RungToSubsteps(driftRung);
    while (tmpRung &= ~MAXSUBSTEPS) {
        nextActiveRung++;
        tmpRung <<= 1;
    }

    double startTime = CkWallTimer();
    KickArgs k;
    double dStartTime[MAXRUNG+1];
    kickArgs(false, activeRung, nextMaxRung, k, dStartTime);
    UDotArgs u = {};
    u.activeRung = -1;
    CoolTimeArgs ct = {0, 0.0, 0.0};
    if(param.bDoGas) {
        ct = coolTimeArgs();
        uDotArgs(activeRung, k.duKick, dStartTime, 1, 1, u);
    }
    DriftArgs d;
    driftArgs(dTimeSub, d);
    CkCallback cbCount(CkCallback::resumeThread);
    const int bLast = (driftSteps == 1);
    // With nMaxStaleKeys the last drift reduces its bounding box to Main
    // (msgBox), which assigns the keys or keeps the old ones once the
    // active count is known (advanceBigStep()).  When the last substep on
    // nextActiveRung says the keys will likely be kept, the drift itself
    // waits for the tree build (3).
    int bTree = 1;
    if(param.nMaxStaleKeys > 0) {
        const int64_t nGuess = nActiveGravLast[nextActiveRung];
        bTree = (nGuess >= 0 && staleKeysOK(nextActiveRung, nGuess)) ? 3 : 2;
    }
    // Main may keep the keys: the drifts leave the wrap to the new keys
    d.bDeferWrap = (bTree >= 2);
    msgBox = NULL;
    if(bLast && bTree >= 2)
        treeProxy.openSubstep(iTruncRung, ct, u, 1, k, d, 0, nextMaxRung, d,
                              bTree, nextActiveRung,
                              CkCallbackResumeThread((void*&)msgBox), cbCount);
    else
        treeProxy.openSubstep(iTruncRung, ct, u, 1, k, d, bLast ? 0 : 1,
                              nextMaxRung, d, bLast ? bTree : 0,
                              bLast ? nextActiveRung : -1,
                              CkCallbackResumeThread(), cbCount);
    dTime += dTimeSub;
    currentStep += RungToSubsteps(driftRung);
    if(param.bDoGas)
        timings[activeRung].tuDot += CkWallTimer() - startTime;
    else
        timings[activeRung].tDrift += CkWallTimer() - startTime;

    if(driftSteps == 2) {
        startTime = CkWallTimer();
        double duKick[MAXRUNG+1] = {};
        double dStartHalf[MAXRUNG+1] = {};
        duKick[nextMaxRung] = 0.5*RungToDt(param.dDelta, nextMaxRung);
        dStartHalf[nextMaxRung] = dTime; // only updating this rung
        ct = coolTimeArgs();
        uDotArgs(nextMaxRung, duKick, dStartHalf, 0, 0, u);
        DriftArgs d2;
        driftArgs(dTimeSub, d2);
        d2.bDeferWrap = d.bDeferWrap;
#ifdef CORR_NO_DENSITY_PASS
        // This sweep moves all gas: it also ends the last SPH step for
        // the gas outside its centres, and does the all-gas part of
        // corrStartSph() for the SPH step of this substep.  Not the
        // latter before star formation and feedback, which read fBall as
        // the last SPH step left it.
        d2.dBallMaxFac = 1.0 + param.ddHonHLimit;
        bCorrBallMaxPending = false;
        if(!((param.bStarForm || param.bFeedback)
             && param.stfm->isStarFormRung(nextActiveRung))) {
            d2.nSmoothCorr = param.nSmooth;
            bCorrStartDrifted = true;
#ifndef COOLING_GRACKLE
            // and the gas pressure of that SPH step, at the time the
            // drift ends (the sweep may run on several PEs at once, which
            // Grackle's calls may not)
            d2.bPressure = 1;
            gasPressureArgs(dTime + dTimeSub, d2.press);
            bGasPressureDrifted = true;
#endif
        }
#endif
        if(bTree >= 2)
            treeProxy.openSubstep(-1, ct, u, 0, k, d, 2, nextMaxRung, d2,
                                  bTree, nextActiveRung,
                                  CkCallbackResumeThread((void*&)msgBox),
                                  cbCount);
        else
            treeProxy.openSubstep(-1, ct, u, 0, k, d, 2, nextMaxRung, d2, 1,
                                  nextActiveRung, CkCallbackResumeThread(),
                                  cbCount);
        dTime += dTimeSub;
        currentStep += RungToSubsteps(driftRung);
        timings[activeRung].tDrift += CkWallTimer() - startTime;
    }
    CkReductionMsg *msg = (CkReductionMsg *)cbCount.thread_delay();
    memcpy(nActive, msg->getData(), 2*sizeof(int64_t));
    delete msg;
}

/// @brief The closing kick of a substep that is not the last of the big
/// step, and the adjust of the next substep, in one broadcast of
/// TreePiece::closeSubstep() after the closing uDot and the wait for
/// gravity.  bBallMax: the closing uDot also does the ballMax() that
/// doSph() left out (2: only for the gas whose fBall changed).  Returns the maximum rung of the next substep (as
/// adjust()), and in iTruncRung the rung that its opening truncates the
/// top rung to (-1: none).
int Main::closeSubstepFused(int activeRung, int nextMaxRung,
                            const CkCallback &cbGravity, double gravStartTime,
                            int bBallMax, int &iTruncRung)
{
    CkAssert(activeRung > 0);
    KickArgs k;
    double dStartTime[MAXRUNG+1];
    kickArgs(true, activeRung, nextMaxRung, k, dStartTime);
    // The pieces list their gas on rungs >= activeRung - 1: it holds all
    // the gas of the following uDot updates (TreePiece::closeSubstep())
    if(param.bDoGas)
        updateuDot(activeRung, k.duKick, dStartTime, 1, 1, activeRung - 1,
                   bBallMax == 2 ? -(1.0+param.ddHonHLimit)
                   : bBallMax ? 1.0+param.ddHonHLimit : 0.0);
    waitForGravity(cbGravity, gravStartTime, activeRung);

    double startTime = CkWallTimer();
    UDotArgs u = {};
    u.activeRung = -1;
    CoolTimeArgs ct = {0, 0.0, 0.0};
    if(param.bDoGas) {
        // 1/2 step uDot update to end of step
        double duKick[MAXRUNG+1];
        memcpy(duKick, k.duKick, sizeof(duKick));
        duKick[activeRung-1] = 0.5*RungToDt(param.dDelta, activeRung-1);
        dStartTime[activeRung-1] = dTime;
        ct = coolTimeArgs();
        uDotArgs(activeRung-1, duKick, dStartTime, 0, 0, u);
    }
    // Emergency adjust as emergencyAdjust()
    int iEmergRung = 0;
    double dEmergThresh = 0.0;
    if(param.bDtAdjust) {
        iEmergRung = activeRung;
        dEmergThresh = 0.5*RungToDt(param.dDelta, activeRung);
    }
    AdjustArgs aa;
    adjustArgs(activeRung, aa);
    CkCallback cbEmerg(CkCallback::resumeThread);
    CkReductionMsg *msg;
    treeProxy.closeSubstep(k, u, ct, iEmergRung, param.dDelta, dEmergThresh,
                           aa, CkCallbackResumeThread((void*&)msg), cbEmerg);
    if(iEmergRung > 0) {
        CkReductionMsg *msgUn = (CkReductionMsg *)cbEmerg.thread_delay();
        int nUnKicked = *(int *)msgUn->getData();
        if(nUnKicked)
            CkPrintf("WARNING, %d particles needed emergency rung changes\n",
                     nUnKicked);
        delete msgUn;
    }
    int iCurrMaxRung = adjustResult(activeRung, msg, iTruncRung);
    delete msg;
    timings[activeRung].tKick += CkWallTimer() - startTime;
    return iCurrMaxRung;
}

///
/// @brief Take one base timestep of the simulation.
/// @param iStep The current step number.
///
/// This method implements the standard "Kick Drift Kick" (Quinn et al
/// 1997) hierarchical timestepping algorithm.  It assumes that the
/// forces for the first opening kick have already been calculated.
///

void Main::advanceBigStep(int iStep) {
  int currentStep = 0; // the current timestep within the big step
  int activeRung = 0;  // the minimum rung that is active
  int nextMaxRung = 0; // the rung that determines the smallest time for advancing
  // The particle updates between the force calculations in few broadcasts
  const bool bFuse = fusedSubsteps();
  // The closing kick of the previous substep also adjusted the rungs
  // (closeSubstepFused()): the maximum rung found, and the rung the top
  // rung is truncated to (-1: none)
  bool bAdjusted = false;
  int nextMaxRungAdjusted = 0;
  int iTruncRung = -1;
  int64_t nActiveFused[2] = {0, 0};
  CkReductionMsg *msgDriftBox = NULL;  // bounding box of a deferred-key drift

#ifdef OUTURBDRIVER
  // Refresh the stored driving sample.
  outurbBeginStep(1);
#endif
  while (currentStep < MAXSUBSTEPS) {

    if(!param.bStaticTest) {
      CkAssert(param.dDelta != 0.0);
      timings[activeRung].count++;
      if(bAdjusted)
          nextMaxRung = nextMaxRungAdjusted;
      else {
          emergencyAdjust(activeRung);
          // Find new rung for active particles
          nextMaxRung = adjust(activeRung);
      }
#ifdef DTADJUST
      if(currentStep == 0 && iStep == param.iStartStep && param.bDtLimitInit
         && param.bDtAdjust && param.bDoGas)
          limitInitialRungs(nextMaxRung);
#endif
      if((param.bStarForm || param.bFeedback)
         && param.stfm->iStarFormRung > nextMaxRung)
          nextMaxRung = param.stfm->iStarFormRung; // Force stepping at star
                                                  // formation/feedback
                                                  // interval.
      if(currentStep == 0) rungStats();
      if(verbosity) ckout << "MaxRung: " << nextMaxRung << endl;

      CkAssert(nextMaxRung <= MAXRUNG); // timesteps WAY too short
 
      // Once per big step: a global round, which would hold up every
      // substep.
      if(verbosity > 1 || (verbosity && currentStep == 0))
	  memoryStats();
      if(bFuse) {
          openSubstepFused(activeRung, nextMaxRung, iTruncRung, currentStep,
                           nActiveFused, msgDriftBox);
          bAdjusted = false;
          iTruncRung = -1;
      }
      else {
      // Opening Kick
      CkCallback cbNull(CkCallback::invalid); // Nothing to wait for
                                              // in opening Kick
      kick(false, activeRung, nextMaxRung, cbNull, 0.0);

      if(verbosity > 1)
	  memoryStats();
      // Dump frame may require a smaller step
      int driftRung = nextMaxRungIncDF(nextMaxRung);
      // Get number of drift steps from driftRung
      int driftSteps = 1;
      while(driftRung > nextMaxRung) {
	  driftRung--;
	  driftSteps <<= 1;
	  }
      driftRung = nextMaxRungIncDF(nextMaxRung);
      if(param.bDoGas && (driftRung == nextMaxRung)) {
	  driftRung++;
	  driftSteps <<=1;
	  }

      double dTimeSub = RungToDt(param.dDelta, driftRung);
      double startTime;
      // Drift of smallest step
      for(int iSub = 0; iSub < driftSteps; iSub++) 
	  {
	      if(verbosity)
		  CkPrintf("Drift: Rung %d Delta %g\n", driftRung, dTimeSub);

#ifdef COLLISION
          if (param.collision.bDelEjected) {
              treeProxy.delEjected(param.collision.dDelDist, CkCallbackResumeThread());
              //addDelParticles();
              }
          // Collision detection and response handling
          if (param.bCollision) {
              CkPrintf("Starting collision detection and response\n");

              treeProxy.buildTree(bucketSize, CkCallbackResumeThread());
              startTime = CkWallTimer();
              doCollisions(dTime, param.dDelta, activeRung, iStep, param.externalForce.dCentMass);
              double tColl = CkWallTimer() - startTime;
              timings[activeRung].tColl += tColl;
              treeProxy.finishNodeCache(CkCallbackResumeThread());
              }
#endif

          startTime = CkWallTimer();
	      // Only effective if growmass parameters have been set.
	      growMass(dTime, dTimeSub);
	      // Are the GrowMass particles locked in place?
	      int nGrowMassDrift = param.nGrowMass;
	      if(param.bDynGrowMass) nGrowMassDrift = 0;
	      
	      double dDriftFac = csmComoveDriftFac(param.csm, dTime, dTimeSub);
	      double dKickFac = csmComoveKickFac(param.csm, dTime, dTimeSub);
	      bool bBuildTree = (iSub + 1 == driftSteps);
	      treeProxy.drift(dDriftFac, param.bDoGas, param.bGasIsothermal,
			      dKickFac, dTimeSub, nGrowMassDrift, bBuildTree,
                              param.dMaxEnergy,
			      CkCallbackResumeThread());
              double tDrift = CkWallTimer() - startTime;
              timings[activeRung].tDrift += tDrift;
              if(verbosity)
                  CkPrintf("Drift took %g seconds.\n", tDrift);

	      // Advance time to end of smallest step
	      dTime += dTimeSub;
	      currentStep += RungToSubsteps(driftRung);
	      /* 
	       ** Dump Frame
	       */
	      double dStep = iStep + ((double) currentStep)/MAXSUBSTEPS;
	      if (param.dDumpFrameTime > 0 && dTime >= df[0]->dTime)
		  DumpFrame(dTime, dStep );
	      else if(param.dDumpFrameStep > 0 && dStep >= df[0]->dStep) 
		  DumpFrame(dTime, dStep );
	      // Update uDot at the 1/2 way point.
	      if(param.bDoGas && (iSub+1 == driftSteps >> 1)) {
                  double duKick[MAXRUNG+1] = {};
                  double dStartTime[MAXRUNG+1] = {};

                  duKick[nextMaxRung] = 0.5*RungToDt(param.dDelta, nextMaxRung);
                  dStartTime[nextMaxRung] = dTime; // only updating this rung
                  updateuDot(nextMaxRung, duKick, dStartTime, 0, 0);
              }
          }
      }
    }

    // determine largest timestep that needs a kick
    activeRung = 0;
    int tmpRung = currentStep;
    while (tmpRung &= ~MAXSUBSTEPS) {
      activeRung++;
      tmpRung <<= 1;
    }
    ckout << "\nStep: " << (iStep + ((double) currentStep)/MAXSUBSTEPS)
          << " Time: " << dTime
          << " Rungs " << activeRung << " to "
          << nextMaxRung << ". ";

    if(bFuse) {  // counted by openSubstepFused()
        nActiveGrav = nActiveFused[0];
        nActiveSPH = nActiveFused[1];
        ckout << "Gravity Active: " << nActiveGrav
              << ", Gas Active: " << nActiveSPH << endl ;
    }
    else
        countActive(activeRung);

    // The drift left the keys to Main: new keys from its bounding box, or
    // the old keys and order kept for this substep (staleKeysOK()).  The
    // Oct-tree pieces left the drift itself to the tree build (an empty
    // message): it runs now if the keys are new.
    bool bStaleKeys = false;
    nActiveGravLast[activeRung] = nActiveGrav;
    if(msgDriftBox != NULL) {
        double startTime = CkWallTimer();
        bStaleKeys = staleKeysOK(activeRung, nActiveGrav);
        if(bStaleKeys)
            nStaleKeys++;
        else {
            if(msgDriftBox->getSize() == 0) {
                delete msgDriftBox;
                treeProxy.driftDeferred(
                    CkCallbackResumeThread((void *&)msgDriftBox));
            }
            treeProxy.assignKeysBox(
                *(OrientedBox<float> *)msgDriftBox->getData(),
                CkCallbackResumeThread());
            nStaleKeys = 0;
        }
        delete msgDriftBox;
        msgDriftBox = NULL;
        timings[activeRung].tDrift += CkWallTimer() - startTime;
    }
    
    if(verbosity > 1)
	memoryStats();

    CkPrintf("Elapsed time: %g\n", CkWallTimer() - dSimStartTime);
    /***** Resorting of particles and Domain Decomposition *****/
    // One decomposition per step: star formation and feedback run on the
    // domains of the forces.
    if(bStaleKeys)
        keepKeys(activeRung);
    else
        domainDecomp(activeRung, false, nextMaxRung);

    /*
     * Form stars at user defined intervals
     */
    if((param.bStarForm || param.bFeedback)
       && param.stfm->isStarFormRung(activeRung)) {
        timings[PHASE_FEEDBACK].count++;
        loadBalance(PHASE_FEEDBACK);
#ifdef CORR_NO_DENSITY_PASS
        // Masses and fBall of gas change after the drift
        bCorrStartDrifted = false;
        bGasPressureDrifted = false;
#endif
        if(param.bStarForm)
            FormStars(dTime, param.stfm->dDeltaStarForm);
        if(param.bFeedback) 
            StellarFeedback(dTime, param.stfm->dDeltaStarForm);
        // addDelParticles() gave all particles new keys (a new bounding
        // box) and split gas particles moved: re-sort into the domains.
        domainDecomp(PHASE_FEEDBACK, true);
        countActive(activeRung, false);
        }
    if(param.sinks.bDoSinks) {
	CkReductionMsg *msgCnt;
	treeProxy.countType(TYPE_SINK,
			    CkCallbackResumeThread((void *&)msgCnt));
	nSink = *(int *) msgCnt->getData();
	delete msgCnt;
	if(nSink != 0)
	    CkPrintf("Sink number of Sinks: nSink = %ld\n", nSink);
	}

    if(verbosity > 1)
	memoryStats();
    CkPrintf("Elapsed time: %g\n", CkWallTimer() - dSimStartTime);
    /********* Load balancer ********/
    loadBalance(activeRung);

    if(verbosity > 1)
	memoryStats();

    CkPrintf("Elapsed time: %g\n", CkWallTimer() - dSimStartTime);
    /******** Tree Build *******/
#ifdef FDM
    // bFDMSoftH rebuilds the tree after the FDM density pass, and only
    // that tree serves gravity: replicate only the rebuilt one.
    const int bFDMSoftH = param.bFDM && param.bFDMSoftH;
    buildTree(activeRung, !bFDMSoftH);
#else
    buildTree(activeRung);
#endif


    CkCallback cbGravity(CkCallback::resumeThread);

#ifdef COOLING_MOLECULARH
    // XXX should this go inside buildTree()?
    treeProxy.distribLymanWerner(CkCallbackResumeThread());
#endif /*COOLING_MOLECULARH*/

    if(verbosity > 1)
	memoryStats();
    CkPrintf("Elapsed time: %g\n", CkWallTimer() - dSimStartTime);
#ifdef FDM
    // bFDMSoftH: the FDM density first, so gravity sees eps = h.
    if(bFDMSoftH)
        fdmDensitySoftH(activeRung);
#endif
    double gravStartTime;
    startGravity(cbGravity, activeRung, &gravStartTime);
    if(param.bDoExternalForce)
        externalForce(activeRung);

    if(verbosity > 1)
	memoryStats();
    // A fused closing kick sets fBallMax in its uDot broadcast, unless
    // the FDM passes come between
    int bBallMaxInUDot = bFuse && currentStep < MAXSUBSTEPS
        && !param.bStaticTest;
#ifdef FDM
    if(param.bFDM)
        bBallMaxInUDot = 0;
#endif
    if(param.bDoGas) {
        doSph(activeRung, 1, !bBallMaxInUDot);
#ifdef OUTURBDRIVER
        outurbAccel(activeRung);
#endif
        if(verbosity && !param.bConcurrentSph)
            memoryStatsCache();
        }
    
#ifdef FDM
    // Smooth passes like SPH, so they overlap gravity with bConcurrentSph.
    if(param.bFDM)
        doFDM(activeRung, bFDMSoftH);
#endif
    if(!param.bStaticTest) {
        if(bFuse && currentStep < MAXSUBSTEPS) {
            // Closing kick, and the adjust of the next substep
            // Star formation (before the tree build) may have set fBall
            // of other gas
            const bool bSFRung = (param.bStarForm || param.bFeedback)
                && param.stfm->isStarFormRung(activeRung);
            nextMaxRungAdjusted = closeSubstepFused(activeRung, nextMaxRung,
                                                    cbGravity, gravStartTime,
                                                    bBallMaxInUDot
                                                    && bDensityActivesOnly
                                                    && !bSFRung
                                                    ? 2 : bBallMaxInUDot,
                                                    iTruncRung);
            bAdjusted = true;
        }
        else {
        // Closing Kick
        kick(true, activeRung, nextMaxRung, cbGravity, gravStartTime);
        //SIDM needs to check that it is on on active rung?
        if (activeRung == 0 ) {
            doSIDM(dTime,RungToDt(param.dDelta, activeRung), activeRung);
	}
        doSinks(dTime, RungToDt(param.dDelta, activeRung), activeRung);
        }
    }
    else
        waitForGravity(cbGravity, gravStartTime, activeRung);

#if COSMO_STATS > 0
    /********* TreePiece Statistics ********/
    ckerr << "Total statistics iteration " << iStep << "/";
    int printingStep = currentStep;
    while (printingStep) {
      ckerr << ((printingStep & MAXSUBSTEPS) ? "1" : "0");
      printingStep = (printingStep & ~MAXSUBSTEPS) << 1;
    }
    //ckerr << " (rungs " << activeRung << "-" << nextMaxRung << ")" << ":" << endl;
    CkReductionMsg *tps;
    treeProxy.collectStatistics(CkCallbackResumeThread((void*&)tps));
    ((TreePieceStatistics*)tps->getData())->printTo(ckerr);

    /********* Cache Statistics ********/
    CkReductionMsg *cs;
    cacheNode.collectStatistics(CkCallbackResumeThread((void*&)cs));
    ((CkCacheStatistics*)cs->getData())->printTo(ckerr);
    cacheGravPart.collectStatistics(CkCallbackResumeThread((void*&)cs));
    ((CkCacheStatistics*)cs->getData())->printTo(ckerr);
    cacheSmoothPart.collectStatistics(CkCallbackResumeThread((void*&)cs));
    ((CkCacheStatistics*)cs->getData())->printTo(ckerr);
#endif

    if(param.feedback->bAGORAFeedback) {
        // Reduce the time step size for AGORA feedback-receiving particles
        int SFsubsteps = RungToSubsteps(activeRung);
        int lastSFstep = ~(SFsubsteps - 1) & currentStep;
        int nextSFstep = lastSFstep + SFsubsteps;
        double dTimeToSF = (nextSFstep - currentStep)*(param.dDelta/MAXSUBSTEPS);
        double dTimeSub = RungToDt(param.dDelta, activeRung);
        if (dTimeToSF <= dTimeSub) {
            if (verbosity) {
                CkPrintf("AGORA feedback event occuring in next timestep...running pre-check\n");
                }
            AGORAfeedbackPreCheck(dTime+dTimeSub, dTimeSub, dTimeToSF);
            }
        }

    double startTime = CkWallTimer();
    CkPrintf("Elapsed time: %g\n", startTime - dSimStartTime);
    if(!bAdjusted) {  // else closeSubstepFused() finished the cache
    treeProxy.finishNodeCache(CkCallbackResumeThread());
    double tCache = CkWallTimer() - startTime;
    timings[activeRung].tCache += tCache;
    if(verbosity)
        CkPrintf("Finish NodeCache took %g seconds.\n", tCache);
    }
    flushMainOutput(false);

#ifdef CHECK_TIME_WITHIN_BIGSTEP
    if(param.iWallRunTime > 0 && ((CkWallTimer()-wallTimeStart) > param.iWallRunTime*60.)){
      CkPrintf("wall time %g exceeded limit %g within advancestep\n", CkWallTimer()-wallTimeStart, param.iWallRunTime*60.);
      CkExit();
    }
#endif
  }
}
    
/// Particle types of the "total densities" pass behind the .den output. With
/// FDM the dark density is already the FDM density (fdmDensity, also written
/// as .fdmrho) and the dark fBall is where the next FDM h pass starts, so the
/// dark particles keep both: .den gets their FDM density, and the gas and star
/// .den leave out the dark mass.
#ifdef FDM
static int iTypeTotalDensity(const Parameters &p)
{
    return p.bFDM ? (TYPE_GAS|TYPE_STAR) : (TYPE_GAS|TYPE_DARK|TYPE_STAR);
}
#else
static int iTypeTotalDensity(const Parameters &)
{
    return TYPE_GAS|TYPE_DARK|TYPE_STAR;
}
#endif

///
/// @brief Load particles into pieces
///
/// Reads the particle data in from a file.  Since the full
/// information about the run (including starting time) isn't known
/// until the particles are loaded, this routine also completes the
/// specification of the run details and writes out the log file
/// entry.  It concludes by calling initialForces()

void Main::setupICs() {
  double startTime;

#ifdef CUDA
  dMProxy.createStream(CkCallbackResumeThread());
#endif

  treeProxy.setPeriodic(param.nReplicas, param.vPeriod, param.bEwald,
			param.dEwCut, param.dEwhCut, param.bPeriodic,
                        param.csm->bComove,
                        0.5*param.csm->dHubble0*param.csm->dHubble0*param.csm->dOmega0);

  /******** Particles Loading ********/
  CkPrintf("Loading particles ...");
  startTime = CkWallTimer();

  try {
      struct stat s;
      int err = stat(basefilename.c_str(), &s);
      if(err == -1) {
          char *achErr = strerror(errno);
          ckerr << "File error: " << basefilename.c_str() << ": " << achErr
                << endl;
          CkExit();
          return;
          }
      double dTuFac = param.dGasConst/(param.dConstGamma-1)/param.dMeanMolWeight;
      if(S_ISDIR(s.st_mode)) {
          // Assume its an NChilada directory
          treeProxy.loadNChilada(basefilename, dTuFac,
              CkCallbackResumeThread());
          }
      else {
          // Assume Tipsy format
          // Try loading Tipsy format; first just grab the header.
          CkPrintf(" trying Tipsy ...");
	    
          bool bInDPos = false;
          bool bInDVel = false;
  
          Tipsy::PartialTipsyFile ptf(basefilename, 0, 0);
          if(!ptf.loadedSuccessfully()) {
              ckerr << endl << "Couldn't load the tipsy file \""
                    << basefilename.c_str()
                    << "\". Maybe it's not a tipsy file?" << endl;
              CkExit();
              return;
              }
          bInDPos = ptf.isDoublePos();
          bInDVel = ptf.isDoubleVel();
          if(bInDPos) CkPrintf("assumed double positions...");
          if(bInDVel) CkPrintf("assumed double velocities...");

          treeProxy.loadTipsy(basefilename, dTuFac, bInDPos, bInDVel,
              CkCallbackResumeThread());
#ifdef MHD
	  nTotalParticles = treeProxy[0].ckLocal()->nTotalParticles;
	  initBField();
#endif
          }
  }
  catch (std::ios_base::failure e) {
    ckerr << "File read: " << basefilename.c_str() << ": " << e.what()
          << endl;
    CkExit();
    return;
  }

  ckout << " took " << (CkWallTimer() - startTime) << " seconds."
        << endl;
	    
  nTotalParticles = treeProxy[0].ckLocal()->nTotalParticles;
  nTotalSPH = treeProxy[0].ckLocal()->nTotalSPH;
  nTotalDark = treeProxy[0].ckLocal()->nTotalDark;
  nTotalStar = treeProxy[0].ckLocal()->nTotalStar;
  // Pieces that did not load particles did not read the header.
  treeProxy.setNParts(nTotalSPH, nTotalDark, nTotalStar,
                      CkCallbackResumeThread());
  nMaxOrderGas = nTotalSPH - 1;
  nMaxOrderDark = nTotalSPH + nTotalDark - 1;
  nMaxOrder = nTotalParticles - 1;
#ifdef SPLITGAS
  nMaxOrder += nTotalSPH; 
  nMaxOrderDark += nTotalSPH; 
#endif
  nActiveGrav = nTotalParticles;
  nActiveSPH = nTotalSPH;
  ckout << "N: " << nTotalParticles << endl;
  if(particlesPerChare == 0)
      particlesPerChare = nTotalParticles/numTreePieces;
  
  if(nTotalSPH == 0 && param.bDoGas) {
      ckerr << "WARNING: no SPH particles and bDoGas is set\n";
      param.bDoGas = 0;
      }
  if(nTotalSPH > 0 && !param.bDoGas) {
      if(prmSpecified(prm, "bDoGas"))
	  ckerr << "WARNING: SPH particles present and bDoGas is set off\n";
      else {
	  param.bDoGas = 1;
          if(!prmSpecified(prm, "bSphStep"))
              param.bSphStep = 1;
          if(!prmSpecified(prm, "bDtAdjust"))
              param.bDtAdjust = 1;
          }
      }
  getStartTime();
  /* The following is used to help restart DumpFrame. */
  dTime0 = dTime - param.dDelta*param.iStartStep;
  if(param.nSteps > 0) getOutTimes();
  for(iOut = 0; iOut < vdOutTime.size(); iOut++) {
      if(dTime < vdOutTime[iOut]) break;
      }
	
  if(param.bGasCooling || param.bStarForm) {
      initCooling();
      if(param.iStartStep) restartGas();
      }
  
  if(param.iStartStep) bIsRestarting = true;

  if(param.bStarForm || param.bFeedback) {
      param.stfm->CheckParams(prm, param);
      if(param.sinks.bBHSink)
	  param.sinks.dDeltaStarForm = param.stfm->dDeltaStarForm;
      }
  else
      param.stfm->NullStarForm();
  if(param.bStarForm || param.bFeedback || param.iSIDMSelect) {
      treeProxy.initRand(param.iRandomSeed, CkCallbackResumeThread());
  }

#ifdef CUDA
  if(param.bGpuMemLogger)
      initMemLog(); // Initialize GPU memory logging
  if(param.bCpuMemLogger)
      initCpuMemLog(); // Initialize CPU memory logging
#endif

  if(param.bStarForm) {
      initStarLog();
      if(param.feedback->sn.bUseStoch)
        initHMStarLog();
  }
	
  if(param.bFeedback) {
    param.feedback->CheckParams(prm, param);
#ifdef COOLING_MOLECULARH
    if(param.feedback->sn.bUseStoch)
      initLWData();
#endif
  }
  else
      param.feedback->NullFeedback();

  param.sinks.CheckParams(prm, param);
  SetSink();
 
  //SIDM
  if (param.iSIDMSelect!=0){
      CkAssert (prmSpecified(prm, "dMsolUnit") &&
                prmSpecified(prm, "dKpcUnit"));
      param.dSIDMSigma=param.dSIDMSigma*param.dMsolUnit*MSOLG/(param.dKpcUnit*KPCCM*param.dKpcUnit*KPCCM); //converts input cross section in cm^2 g^-1 to simulation units in len_unit^2 / mass_unit
      if (param.iSIDMSelect==2){ //only for classical regime do this
          param.dSIDMVariable=param.dSIDMVariable/(pow(param.dMsolUnit*MSOLG*GCGS/(KPCCM*param.dKpcUnit),.5)/100000.0) ; //converts from km/s to sim units
      }
      // iStartStep != 0 indicates we are restarting from an output:
      // read in extra information.
      if(param.iStartStep) restartNSIDM();
  }
#ifdef FDM
  if (param.bFDM) {
      if (!(prmSpecified(prm, "dMsolUnit") && prmSpecified(prm, "dKpcUnit")))
          CkAbort("bFDM needs dMsolUnit and dKpcUnit for hbar/m\n");
      if (param.iFDMHMode < 0 || param.iFDMHMode > 2)
          CkAbort("bFDM: iFDMHMode must be 0 to 2\n");
#ifdef COLLISION
      if (param.collision.bCollStep)
          CkAbort("bFDM is not built into the collision stepper (bCollStep)\n");
#endif
      if (param.bFDMSoftH && param.iFDMHMode == 0)
          CkAbort("bFDMSoftH needs iFDMHMode 1 or 2 (h from rho h^3, not KNN)\n");
      if (param.nSmoothFDM < 0)
          CkAbort("nSmoothFDM must be >= 0 (0 = nSmooth)\n");
      if (param.dFDMDissAlpha < 0.0 || param.dFDMDissCap < 0.0)
          CkAbort("dFDMDissAlpha and dFDMDissCap must be >= 0\n");
      if (param.nSmoothFDM == 0)
          param.nSmoothFDM = param.nSmooth;
      // hbar/m = hbar c^2/(m c^2), cgs, then code units L^2/T
      const double dHbarCGS = 1.054571817e-27, dErgPerEV = 1.602176634e-12;
      const double dCCGS = 2.99792458e10;
      double dHbarOverMCGS = dHbarCGS*dCCGS*dCCGS/(param.dFDMMass_eV*dErgPerEV);
      double dLenCM = param.dKpcUnit*KPCCM;
      param.dFDMHbarOverM = dHbarOverMCGS*param.dSecUnit/(dLenCM*dLenCM);
      CkPrintf("FDM: m = %g eV, hbar/m = %g cm^2/s = %g code units; nSmoothFDM %d, dFDMFacQf %g, dEtaFDM %g, iFDMHMode %d, bFDMDiss %d (alpha %g, cap %g), bFDMSoftH %d\n",
               param.dFDMMass_eV, dHbarOverMCGS, param.dFDMHbarOverM,
               param.nSmoothFDM, param.dFDMFacQf, param.dEtaFDM,
               param.iFDMHMode, param.bFDMDiss, param.dFDMDissAlpha,
               param.dFDMDissCap, param.bFDMSoftH);
  }
#endif
#ifdef MHD
  // Every path through setupICs loads B from file in physical units,
  // whether from the tipsy .BField array or from an output dump.
  bBFieldFromFile = 1;
#endif
  
  param.externalForce.CheckParams(prm, param);
#ifdef OUTURBDRIVER
  initOuturb();
#endif
#ifdef COLLISION
  if(param.bCollision)
      param.collision.CheckParams(prm, param);
#endif

  string achLogFileName = string(param.achOutName) + ".log";
  ofstream ofsLog;
  if(bIsRestarting)
      ofsLog.open(achLogFileName.c_str(), ios_base::app);
  else
      ofsLog.open(achLogFileName.c_str(), ios_base::trunc);
  CkMustAssert(bool(ofsLog), "Error opening log file.");
      
#define xstr(s) str(s)
#define str(s) #s
  ofsLog << "# Starting ChaNGa version " << xstr(NBODY_PACKAGE_VERSION)
         << " commit " << Cha_CommitID << endl;
#undef str
#undef xstr
  ofsLog << "#";		// Output command line
  for (int i = 0; i < args->argc; i++)
      ofsLog << " " << args->argv[i];
  ofsLog << endl;
  ofsLog << "# Running on " << CkNumPes() << " processors/ "
         << CkNumNodes() << " nodes" << endl;
#ifdef __DATE__
#ifdef __TIME__
  ofsLog <<"# Code compiled: " << __DATE__ << " " << __TIME__ << endl;
#endif
#endif
  ofsLog << "# Charm defines:";
#if CMK_ERROR_CHECKING
  ofsLog << " CMK_ERROR_CHECKING";
#endif
#if CMK_WITH_STATS
  ofsLog << " CMK_WITH_STATS";
#endif
#if CMK_TRACE_ENABLED
  ofsLog << " CMK_TRACE_ENABLED";
#endif
#if CMK_CHARMDEBUG
  ofsLog << " CMK_CHARMDEBUG";
#endif
  ofsLog << endl << "# Preprocessor macros:";
#ifdef COLLISION
  ofsLog << " COLLISION";
#endif
  ofsLog << " SIMD_WIDTH=" << simdCosmoWidth;  // gravity lanes (SimdUtils.h)
#ifdef COSMO_FLOAT
  ofsLog << " COSMO_FLOAT";
#endif
#ifdef CHANGESOFT
  ofsLog << " CHANGESOFT";
#endif
#ifdef COOLING_NONE
  ofsLog << " COOLING_NONE";
#endif
#ifdef COOLING_COSMO
  ofsLog << " COOLING_COSMO";
#endif
#ifdef COOLING_PLANET
  ofsLog << " COOLING_PLANET";
#endif
#ifdef COOLING_METAL
  ofsLog << " COOLING_METAL";
#endif
#ifdef NO_LOWT_METAL
  ofsLog << " NO_LOWT_METAL";
#endif
#ifdef COOLING_MOLECULARH
  ofsLog << " COOLING_MOLECULARH";
#endif
#ifdef COOLING_GRACKLE
  ofsLog << " COOLING_GRACKLE";
#endif
#ifdef DIFFUSION
  ofsLog << " DIFFUSION";
#endif
#ifdef NODIFFUSIONTHERMAL
  ofsLog " NODIFFUSIONTHERMAL";
#endif
#ifdef DIFFUSIONHARMONIC
  ofsLog << " DIFFUSIONHARMONIC";
#endif
#ifdef FEEDBACKDIFFLIMIT
  ofsLog << " FEEDBACKDIFFLIMIT";
#endif
#ifdef GDFORCE
  ofsLog << " GDFORCE";
#endif
#ifdef CULLENALPHA
  ofsLog << " CULLENALPHA";
#endif
#ifdef PUSH_GRAVITY
  ofsLog << " PUSH_GRAVITY";
#endif
#ifdef MHD
  ofsLog << " MHD";
  ofsLog << " MHD_B_VAR=" << mhdBVarName();
#endif
#ifdef OUTURBDRIVER
  ofsLog << " OUTURBDRIVER";
#endif
#ifdef CORRPARTITION
  ofsLog << " CORRPARTITION";
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
  ofsLog << " CORRPARTITION_ENTROPY_CLEANING";
#endif
#ifdef SPIN
  ofsLog << " SPIN";
#endif
#ifdef ISPH
  ofsLog << " ISPH";
#endif
#ifdef RECONSTRUCTION
  ofsLog << " RECONSTRUCTION";
#endif
#ifdef PHYSVISC
  ofsLog << " PHYSVISC";
#endif
#ifdef PHYSALPHA
  ofsLog << " PHYSALPHA";
#endif
#ifdef BAROTROPIC
  ofsLog << " BAROTROPIC";
#endif
#ifdef VSIGVISC
  ofsLog << " VSIGVISC";
#endif
#ifdef HEXADECAPOLE
  ofsLog << " HEXADECAPOLE";
#endif
#ifdef INTERLIST_VER
  ofsLog << " INTERLIST_VER:" << INTERLIST_VER;
#endif
#ifdef BIGKEYS
  ofsLog << " BIGKEYS";
#endif
#ifdef DTADJUST
  ofsLog << " DTADJUST";
#endif
#if OPTIMIZEDKERNEL == 1
  ofsLog << " OPTIMIZEDKERNEL";
#endif
#if WENDLAND == 1
  ofsLog << " WENDLAND";
#endif
#if WENDLANDC2 == 1
  ofsLog << " WENDLANDC2";
#endif
#if M4KERNEL == 1
  ofsLog << " M4KERNEL";
#endif
#if M6KERNEL == 1
  ofsLog << " M6KERNEL";
#endif
#ifdef SPLITGAS
  ofsLog << " SPLITGAS";
#endif
#ifdef SUPERBUBBLE
  ofsLog << " SUPERBUBBLE";
#endif
#ifdef HYPCOND
  ofsLog << " HYPCOND";
#endif
#ifdef JEANSSOFT
  ofsLog << " JEANSSOFT";
#endif
#ifdef JEANSSOFTONLY
  ofsLog << " JEANSSOFTONLY";
#endif
#ifdef DAMPING
  ofsLog << " DAMPING";
#endif
  ofsLog << endl;
  ofsLog << "# Key sizes: " << sizeof(KeyType) << " bytes particle "
         << sizeof(NodeKey) << " bytes node" << endl;

  // Print out load balance information
#ifdef LB_MANAGER_VERSION
  LBManager *lbMgr = LBManagerObj();
#else
  LBDatabase *lbMgr = LBDatabaseObj();
#endif

  int nlbs = lbMgr->getNLoadBalancers();
  if(nlbs == 0) {
      ofsLog << "# No load balancer in use" << endl;
      }
  else {
      int ilb;
      BaseLB **lbs = lbMgr->getLoadBalancers();
      ofsLog << "# Load balancers:";
      for(ilb = 0; ilb < nlbs; ilb++){
	  ofsLog << " " << lbs[ilb]->lbName();
	  }
      ofsLog << endl;
      }
  
  ofsLog.close();
	
  prmLogParam(prm, achLogFileName.c_str());
	
  ofsLog.open(achLogFileName.c_str(), ios_base::app);
  if(param.bStarForm)
      StarLog::logMetaData(ofsLog);
  if(param.csm->bComove) {
      ofsLog << "# RedOut:";
      if(vdOutTime.size() == 0) ofsLog << " none";
      for(int i = 0; i < vdOutTime.size(); i++) {
	  double z = 1.0/csmTime2Exp(param.csm, vdOutTime[i]) - 1.0;
	  ofsLog << " " << z;
	  }
    }
  else {
      ofsLog << "# TimeOut:";
      if(vdOutTime.size() == 0) ofsLog << " none";
      for(int i = 0; i < vdOutTime.size(); i++) {
	  ofsLog << " " << vdOutTime[i];
	  }
    }
  ofsLog << endl;
  ofsLog << "# dTuFac: "
	 << param.dGasConst/(param.dConstGamma-1)/param.dMeanMolWeight << endl;
  if(prmSpecified(prm, "dMsolUnit") && prmSpecified(prm, "dKpcUnit")) {
      // Code units to cgs; "(z=0)": comoving quantities at a = 1.
      ofsLog << "# dErgPerGmUnit: " << param.dErgPerGmUnit << endl;
      ofsLog << "# dGmPerCcUnit (z=0): " << param.dGmPerCcUnit << endl;
      ofsLog << "# dSecUnit: " << param.dSecUnit << " ("
             << param.dSecUnit/SECONDSPERYEAR/1e6 << " Myr)" << endl;
      ofsLog << "# dKmPerSecUnit (z=0): "
             << sqrt(GCGS*param.dMsolUnit*MSOLG/(param.dKpcUnit*KPCCM))/1e5
             << endl;
      // B to Gauss: the magnetic pressure is B^2/2 in code units and
      // B^2/(8 pi) in Gauss, so B_G = B sqrt(4 pi rho_unit u_unit).
      ofsLog << "# dGaussUnit (z=0): "
             << sqrt(4.0*M_PI*param.dGmPerCcUnit*param.dErgPerGmUnit) << endl;
#ifdef MHD
      if(param.csm->bComove)
          ofsLog << "# B in Gauss: B dGaussUnit a^-3/2" << endl;
#endif
      }
  ofsLog.close();
  CkMustAssert(bool(ofsLog), "Error closing log file");

  if(prmSpecified(prm,"dSoft")) {
    ckout << "Set Softening...\n";
    treeProxy.setSoft(param.dSoft, CkCallbackResumeThread());
    if(param.dSoft <= 0.0 && param.bEpsAccStep) {
        ckerr << "WARNING: bEpsAccStep does not work with dSoft == 0; disabling\n";
        param.bEpsAccStep = 0;
    }
  }
	
// for periodic, puts all particles within the boundary
// Also assigns keys and sorts.
  treeProxy.drift(0.0, 0, 0, 0.0, 0.0, 0, true, param.dMaxEnergy,
                  CkCallbackResumeThread());

  initialForces();
}

int CheckForStop()
{
	/*
	 ** Checks for existence of STOPFILE in run directory. If
	 ** found, the file is removed and the return status is set
	 ** to 1, otherwise 0. 
	 */

	FILE *fp = NULL;
	const char *achFile = "STOP";

	if ((fp = fopen(achFile,"r")) != NULL) {
		(void) printf("User interrupt detected.\n");
		(void) fclose(fp);
		(void) unlink(achFile);
		return 1;
		}
	return 0;
	}

/// @brief Callback to restart simulation after a checkpoint or after writing
/// a checkpoint.
///
/// A restart looks like we've just finished writing a checkpoint.  We
/// can tell the difference by the bIsRestarting flag set in the Main
/// CkMigrate constructor.  In that case we do some simple parameter
/// parsing and go to InitialForces.  Otherwise we return to the
/// doSimulation() loop.

void
Main::restart(CkCheckpointStatusMsg *msg)
{
    if(bIsRestarting) {
	dSimStartTime = CkWallTimer();
#define xstr(s) str(s)
#define str(s) #s
	ckout << "ChaNGa version " << xstr(NBODY_PACKAGE_VERSION)
              << ", commit " << Cha_CommitID << endl;
#undef str
#undef xstr
	ckout << "Restarting at " << param.iStartStep << endl;
	string achLogFileName = string(param.achOutName) + ".log";
	ofstream ofsLog(achLogFileName.c_str(), ios_base::app);
	ofsLog << "# ReStarting ChaNGa commit " << Cha_CommitID << endl;
	ofsLog << "#";
	for (int i = 0; i < CmiGetArgc(args->argv); i++)
	    ofsLog << " " << args->argv[i];
	ofsLog << endl;
        ofsLog << "# Running on " << CkNumPes() << " processors/ "
               << CkNumNodes() << " nodes" << endl;
	ofsLog.close();
	/*
	 * Parse command line parameters
	 */
	prmInitialize(&prm,_Leader,_Trailer);
	/*
	 * Add a subset of the parameters.
	 */
	prmAddParam(prm, "dDelta", paramDouble, &param.dDelta,
		    sizeof(double),"dt", "Base Timestep for integration");
	prmAddParam(prm, "nSteps", paramInt, &param.nSteps,
		    sizeof(int),"n", "Number of Timesteps");
	prmAddParam(prm,"iWallRunTime",paramInt,&param.iWallRunTime,
		    sizeof(int),"wall",
		    "<Maximum Wallclock time (in minutes) to run> = 0 = infinite");
        prmAddParam(prm, "killAt", paramInt, &killAt,
		    sizeof(int),"killat", "Stop the simulation after this step");
	prmAddParam(prm, "dTheta", paramDouble, &param.dTheta,
		    sizeof(double), "theta", "Opening angle");
	prmAddParam(prm, "dTheta2", paramDouble, &param.dTheta2,
		    sizeof(double),"theta2",
		    "Opening angle after switchTheta");
        prmAddParam(prm, "dEta", paramDouble, &param.dEta,
                    sizeof(double),"eta", "Time integration accuracy");
	prmAddParam(prm,"dEtaCourant",paramDouble,&param.dEtaCourant,
		    sizeof(double),"etaC", "<Courant criterion> = 0.4");
	prmAddParam(prm,"dEtaStiff",paramDouble,&param.dEtaStiff,
		    sizeof(double),"etaStiff",
		    "<ISPH stiffness step: dt <= dEtaStiff/omega of a particle's own faces, 0 = off> = 1.0");
	prmAddParam(prm,"dEtauDot",paramDouble,&param.dEtauDot,
		    sizeof(double),"etau", "<uDot criterion> = 0.25");
	prmAddParam(prm,"dEtaDiffusion",paramDouble,&param.dEtaDiffusion,sizeof(double),
                    "etadiff", "<Diffusion dt criterion> = 0.1");
	prmAddParam(prm,"nIOProcessor",paramInt,&param.nIOProcessor,
		    sizeof(int), "npio",
		    "number of simultaneous I/O processors = 0 (one per process)");
	prmAddParam(prm, "nBucket", paramInt, &bucketSize,
		    sizeof(int),"b", "Particles per Bucket (default: 24)");
	prmAddParam(prm, "nCacheDepth", paramInt, &param.cacheLineDepth,
		    sizeof(int),"d", "Cache Line Depth (default: 4)");
	prmAddParam(prm, "bConcurrentSph", paramBool, &param.bConcurrentSph,
		    sizeof(int),"consph",
		    "Enable SPH running concurrently with Gravity");
	prmAddParam(prm, "bNodeShuffle", paramBool, &param.bNodeShuffle,
		    sizeof(int),"nodeshuffle",
		    "Aggregate domain decomposition particle exchange per node");
	prmAddParam(prm, "bFastGas", paramBool, &param.bFastGas,
		    sizeof(int),"Fgas", "Fast Gas Method");
	prmAddParam(prm,"dFracFastGas",paramDouble,&param.dFracFastGas,
		    sizeof(double),"ffg",
		    "<Fraction of Active Particles for Fast Gas>");
	prmAddParam(prm,"ddHonHLimit",paramDouble,&param.ddHonHLimit,
		    sizeof(double),"dhonh", "<|dH|/H Limiter> = 0.1");
	prmAddParam(prm, "iOutInterval", paramInt, &param.iOutInterval,
		    sizeof(int),"oi", "Output Interval");
	prmAddParam(prm, "iBinaryOutput", paramInt, &param.iBinaryOut,
		    sizeof(int), "binout",
		    "<array outputs 0 ascii, 1 float, 2 double, 3 FLOAT(internal)> = 0");
	prmAddParam(prm, "iCheckInterval", paramInt, &param.iCheckInterval,
		    sizeof(int),"oc", "Checkpoint Interval");
	prmAddParam(prm, "iVerbosity", paramInt, &param.iVerbosity,
		    sizeof(int),"v", "Verbosity");
	prmAddParam(prm,"dExtraStore",paramDouble,&param.dExtraStore,
		    sizeof(double), "estore",
		    "Extra memory for new particles");
	prmAddParam(prm,"dMaxBalance",paramDouble,&param.dMaxBalance,
		    sizeof(double), "maxbal",
		    "Maximum piece ratio for load balancing");
	prmAddParam(prm,"dFracLoadBalance",paramDouble,&param.dFracLoadBalance,
		    sizeof(double), "fraclb",
		    "Minimum active particles for load balancing");
	prmAddParam(prm, "dFracNoDomainDecomp", paramDouble,
		    &param.dFracNoDomainDecomp, sizeof(double),"fndd",
		    "Fraction of active particles for no new DD = 0.2");
	prmAddParam(prm, "dFracNoTPReplication", paramDouble,
		    &param.dFracNoTPReplication, sizeof(double),"fntpr",
		    "Fraction of active particles below which TP replication is skipped = 0.05");
	prmAddParam(prm, "bUseCkLoopPar", paramBool, &param.bUseCkLoopPar, sizeof(int),
		    "useckloop", "enable CkLoop to parallelize within node");
	param.bCoolCkLoop = 1;
	prmAddParam(prm, "bCoolCkLoop", paramBool, &param.bCoolCkLoop,
		    sizeof(int), "coolckloop",
		    "<Share each piece's cooling among the PEs of its process with CkLoop (needs +useckloop)> = 1");
	param.bFuseSubsteps = 1;
	prmAddParam(prm, "bFuseSubsteps", paramBool, &param.bFuseSubsteps,
		    sizeof(int), "fusesub",
		    "<Run the particle updates between the force calculations of a substep in three broadcasts> = 1");
	param.nMaxStaleKeys = 32;
	prmAddParam(prm, "nMaxStaleKeys", paramInt, &param.nMaxStaleKeys,
		    sizeof(int), "nstale",
		    "<Push-gravity substeps in a row that keep the particle keys and order (no new keys, no re-sort; the tree is rebuilt on the old keys from the current positions)> = 32");
	param.bFBCkLoop = 1;
	prmAddParam(prm, "bFBCkLoop", paramBool, &param.bFBCkLoop,
		    sizeof(int), "fbckloop",
		    "<Share each piece's stellar feedback among the PEs of its process with CkLoop (needs +useckloop)> = 1");
	param.bShareSmoothWalk = 1;
	prmAddParam(prm, "bShareSmoothWalk", paramBool, &param.bShareSmoothWalk,
		    sizeof(int), "swck",
		    "<Share the bucket walks of the density, marking and pressure (-pgather 2) passes among idle PEs of the process with CkLoop (needs +useckloop)> = 1");
	param.bCompactSph = 1;
	prmAddParam(prm, "bCompactSph", paramBool, &param.bCompactSph,
		    sizeof(int), "compactsph",
		    "<The pre-force and pressure passes send other processes and PEs only the particle fields they read and write back> = 1");
	param.nBallQueryMax = 100000;
	prmAddParam(prm, "nBallQueryMax", paramInt, &param.nBallQueryMax,
		    sizeof(int), "bqmax",
		    "<Most active gas particles for which the pre-force and gather pressure passes ask each other process once for the neighbours inside their balls, instead of fetching nodes and buckets; 0: off> = 100000");
#ifdef PUSH_GRAVITY
	param.dPushPerProcess = 500;
	prmAddParam(prm, "dPushPerProcess", paramDouble, &param.dPushPerProcess, sizeof(double), "pushpp",
		    "<Push gravity while active particles are fewer than this many per process; 0: off> = 500");
	param.dPushActives = 40000;
	prmAddParam(prm, "dPushActives", paramDouble, &param.dPushActives, sizeof(double), "pushact",
		    "<From 16 processes up, push gravity while active particles are fewer than this many (instead of -pushpp per process); 0: -pushpp at any process count> = 40000");
#endif

        int processSimfile = 0; 
	if(!prmArgProc(prm,CmiGetArgc(args->argv),args->argv,processSimfile)) {
	    CkExit();
	}
	
	dMProxy.resetReadOnly(param, CkCallbackResumeThread());
#ifdef CUDA
        dMProxy.createStream(CkCallbackResumeThread());
        if(param.bGpuMemLogger)
            initMemLog(); // Initialize GPU memory logging
        if(param.bCpuMemLogger)
            initCpuMemLog(); // Initialize CPU memory logging
#endif
        if (bUseCkLoopPar) {
            CkPrintf("Using CkLoop %d\n", param.bUseCkLoopPar);
        } else {
            CkPrintf("Not Using CkLoop %d\n", param.bUseCkLoopPar);
        }
        treeProxy.drift(0.0, 0, 0, 0.0, 0.0, 0, true, param.dMaxEnergy,
                        CkCallbackResumeThread());
    if(param.bGasCooling || param.bStarForm) 
        initCooling();
    if(param.bStarForm) {
        initStarLog();
        if(param.feedback->sn.bUseStoch)
            initHMStarLog();
    }
#ifdef COOLING_MOLECULARH
    if(param.bFeedback && param.feedback->sn.bUseStoch)
        initLWData();
#endif
#ifdef OUTURBDRIVER
        initOuturb();
#endif
        // No initRand here: each TreePiece's rndGen comes back from the
        // checkpoint, and re-seeding it would make the restarted run
        // differ from the uninterrupted one.
        DumpFrameInit(dTime0, 0.0, bIsRestarting);
        timings.resize(PHASE_FEEDBACK+1);
        nActiveGrav = nTotalParticles;
        nActiveSPH = nTotalSPH;
        treeProxy.resetObjectLoad(CkCallbackResumeThread());
        /***** Initial sorting of particles and Domain Decomposition *****/
        CkPrintf("Initial ");
        domainDecomp(0);

        doSimulation();
	}
    else {
        CkMustAssert(msg->status == CK_CHECKPOINT_SUCCESS, "Checkpoint failed! Is there a disk problem?\n");

	ofstream ofsCheck("lastcheckpoint", ios_base::trunc);
	ofsCheck << bChkFirst << endl;
	if(iStop)
	    CkExit();
	else
	    mainChare.doSimulation();
	}
    delete msg;
    }

///
/// @brief Initial calculation of forces.
///
/// This is called both when starting or restarting a run.  It
/// concludes by calling doSimulation(), the main simulation loop.
///
void
Main::initialForces()
{
  double startTime = CkWallTimer();
  timings.resize(PHASE_FEEDBACK+1);

  // DEBUGGING
  // CkStartQD(CkCallback(CkIndex_TreePiece::quiescence(),treeProxy));

  /***** Initial sorting of particles and Domain Decomposition *****/
  CkPrintf("Initial ");
  domainDecomp(0);

  
  // Balance load initially after decomposition
  loadBalance(-1);

  /******** Tree Build *******/
#ifdef FDM
  // bFDMSoftH: only the tree rebuilt after the FDM density pass is replicated
  const int bFDMSoftH = param.bFDM && param.bFDMSoftH;
  buildTree(0, !bFDMSoftH);
#else
  buildTree(0);
#endif

	
  if(verbosity)
      memoryStats();
  
  CkCallback cbGravity(CkCallback::resumeThread);  // needed below to wait for gravity

#ifdef FDM
  if(bFDMSoftH)
      fdmDensitySoftH(0);
#endif
  double gravStartTime;
  startGravity(cbGravity, 0, &gravStartTime);
#ifdef CUDA
  // This phase also sets up SPH: not a sample of the gravity phase
  iGravPathPending = -1;
#endif
  if(param.bDoExternalForce)
      externalForce(0);
  if(param.bDoGas) {
      // Get star center of mass
      starCenterOfMass();
      // Initialize SPH
      initSph();
#ifdef OUTURBDRIVER
      // Store the first driving sample and add it to the gas
      outurbBeginStep(0);
      outurbAccel(0);
#endif
      }
#ifdef FDM
  if(param.bFDM)
      doFDM(0, bFDMSoftH);
#endif

  waitForGravity(cbGravity, gravStartTime, 0);

  if (param.sinks.bDoSinksAtStart) doSinks(dTime, 0.0, 0);

  treeProxy.finishNodeCache(CkCallbackResumeThread());

  // Initial Log entry
  string achLogFileName = string(param.achOutName) + ".log";
  calcEnergy(dTime, CkWallTimer() - startTime, achLogFileName.c_str());

#if COSMO_STATS > 0
  /********* TreePiece Statistics ********/
  ckerr << "Total statistics initial iteration :" << endl;
  CkReductionMsg *tps;
  treeProxy.collectStatistics(CkCallbackResumeThread((void*&)tps));
  ((TreePieceStatistics*)tps->getData())->printTo(ckerr);
  
  /********* Cache Statistics ********/
  CkReductionMsg *cs;
  cacheNode.collectStatistics(CkCallbackResumeThread((void*&)cs));
  ((CkCacheStatistics*)cs->getData())->printTo(ckerr);
  cacheGravPart.collectStatistics(CkCallbackResumeThread((void*&)cs));
  ((CkCacheStatistics*)cs->getData())->printTo(ckerr);
  cacheSmoothPart.collectStatistics(CkCallbackResumeThread((void*&)cs));
  ((CkCacheStatistics*)cs->getData())->printTo(ckerr);
#endif
  
  /* 
   ** Dump Frame Initialization
   */
  DumpFrameInit(dTime0, 0.0, param.iStartStep > 0);

  if (param.bLiveViz > 0) {
    ckout << "Initializing liveViz module..." << endl;

  /* Initialize the liveViz module */

    liveVizConfig lvConfig(true,true);
    
    int funcIndex = CkIndex_TreePiece::liveVizDumpFrameInit(NULL);
    CkCallback* lvcb = new CkCallback(funcIndex, treeProxy);

    liveVizInit(lvConfig, treeProxy, *lvcb);
  }

  doSimulation();
}

int safeMkdir(const char *achFile);

///
/// \brief Principal method which does all the coordination of the
/// simulation over timesteps.
///
/// This routine calls advanceBigStep() for each step, logs
/// statistics, determines if output is needed, and halts the
/// simulation when done.
///

void
Main::doSimulation()
{
  double startTime;
  string achLogFileName = string(param.achOutName) + ".log";

#ifdef CHECK_TIME_WITHIN_BIGSTEP
  wallTimeStart = CkWallTimer();
#endif

  for(int iStep = param.iStartStep+1; iStep <= param.nSteps; iStep++){
    if (killAt > 0 && killAt == iStep) {
      ckout << "KillAT: Stopping after " << (CkWallTimer()-dSimStartTime) << " seconds\n";
      break;
    }
    
    if (verbosity) ckout << "Starting big step " << iStep << endl;
    startTime = CkWallTimer();
    CkPrintf("Elapsed time: %g\n", startTime - dSimStartTime);
    starCenterOfMass();
    for(int iRung = 0; iRung < timings.size(); iRung++) {
        timings[iRung].clear();
        }
#ifdef COLLISION
    if (param.collision.bCollStep) advanceBigCollStep(iStep-1);
    else advanceBigStep(iStep-1);
#else
    advanceBigStep(iStep-1);
#endif
#ifdef OUTURBDRIVER
    outurbCorrectBulkMotion();
#endif

    double stepTime = CkWallTimer() - startTime;
    ckout << "Big step " << iStep << " took " << stepTime << " seconds."
	  << endl;
    if(param.nBallQueryMax > 0) {
        CkReductionMsg *msg;
        dMProxy.ballQueryStats(CkCallbackResumeThread((void*&)msg));
        const int64_t *n = (const int64_t *)msg->getData();
        // In the order of BallQueryStat (smooth.cpp)
        CkPrintf("Ball queries: %ld pieces, %ld queries + %ld to processes"
                 " that replies named (%ld times every process),"
                 " %ld particles for %ld bucket entries (%.1f MB),"
                 " %ld dtNew returned; check: %ld lists,"
                 " %ld differ; %.1f us from a piece's query to its last"
                 " reply, %.1f us to answer a query; %ld pieces with a"
                 " reply over the limit\n",
                 (long)n[0], (long)n[1], (long)n[7],
                 (long)n[6], (long)n[2], (long)n[11], n[12]/1048576.0,
                 (long)n[5], (long)n[3], (long)n[4],
                 n[0] > 0 ? 1e-3*n[8]/n[0] : 0.0,
                 n[1] + n[7] > 0 ? 1e-3*n[9]/(n[1] + n[7]) : 0.0,
                 (long)n[10]);
        delete msg;
        }
    flushMainOutput(true);
    writeTimings(iStep);

#ifdef CUDA
    
    // Host pool diagnostics and maintenance
    if (param.bHostPoolDebug) {
        auto prefix = make_formatted_string("[Step %d]", iStep);
        hostPoolReportStats(prefix.c_str(), param.dHostPoolTargetCapacityGB);
        
        // Periodic growth analysis every 10 steps
        if (iStep % 10 == 0) {
            hostPoolAnalyzeGrowth();
        }
        
        // Early warmup effectiveness check
        if (iStep == 5) {
            hostPoolAnalyzeWarmupEffectiveness();
        }
    }
    
    // Trim host pool to reclaim memory (always runs)
    dMProxy.trimHostPool(param.dHostPoolTargetCapacityGB, CkCallbackResumeThread());
    
    // Refill host pool hot buckets to prepare for next timestep
    dMProxy.refillHostPool(CkCallbackResumeThread());
    
    // Flush memory logs
    if(param.bGpuMemLogger)
        dMProxy[0].flushMemLog(CkCallbackResumeThread());
    if(param.bCpuMemLogger)
        dMProxy[0].flushCpuMemLog(CkCallbackResumeThread());
#endif

    if(iStep%param.iOrbitOutInterval == 0) {
	outputBlackHoles(dTime);
	}
    if(iStep%param.iLogInterval == 0) {
	calcEnergy(dTime, stepTime, achLogFileName.c_str());
#ifdef COLLISION
	string achCollFileName = string(param.achOutName) + ".coll";
	writeCollLog(achCollFileName.c_str());
#endif
    }
    iStop = CheckForStop();
    /*
     * Writing of intermediate outputs can be done here.
     */
    if((param.bBenchmark == 0)
       && (bOutTime() || iStep == param.nSteps || iStop
	   || iStep%param.iOutInterval == 0)) {
	writeOutput(iStep);
	treeProxy[0].flushStarLog(CkCallbackResumeThread());
    if(param.feedback->sn.bUseStoch)
        treeProxy[0].flushHMStarLog(CkCallbackResumeThread());
    }
	  
    if(!iStop && param.iWallRunTime > 0) {
	if (param.iWallRunTime*60. - (CkWallTimer()-dSimStartTime)
	    < stepTime*1.5) {
	    ckout << "RunTime limit exceeded.  Writing checkpoint and exiting.\n";
	    ckout << "    iWallRunTime(sec): " << param.iWallRunTime*60
		  << " Time running: " << CkWallTimer() - dSimStartTime
		  << " Last step: " << stepTime << endl;
	    iStop = 1;
	    }
	}
    
    if((param.bBenchmark == 0)
       && (iStop || (param.iCheckInterval && iStep%param.iCheckInterval == 0))) {
	string achCheckFileName(param.achOutName);
	if(bChkFirst) {
	    achCheckFileName += ".chk0";
	    bChkFirst = 0;
	    }
	else {
	    achCheckFileName += ".chk1";
	    bChkFirst = 1;
	    }
	// The following drift is called because it deletes the tree
	// so it won't be saved on disk.
	treeProxy.drift(0.0, 0, 0, 0.0, 0.0, 0, false, param.dMaxEnergy,
                        CkCallbackResumeThread());
	treeProxy[0].flushStarLog(CkCallbackResumeThread());
    if(param.feedback->sn.bUseStoch)
        treeProxy[0].flushHMStarLog(CkCallbackResumeThread());
	param.iStartStep = iStep; // update so that restart continues on
	bIsRestarting = 0;
        CkWaitQD(); // Be sure system is quiescent before checkpoint
	CkCallback cb(CkIndex_Main::restart(0), mainChare);
	CkStartCheckpoint(achCheckFileName.c_str(), cb, true);
	return;
    }
    if (iStop) break;

  } // End of main computation loop

  /******** Shutdown process ********/

  if(param.nSteps == 0 && param.bBenchmark == 0) {
      string achFile = string(param.achOutName) + ".000000";
      // assign each particle its domain for diagnostic.
      treeProxy.assignDomain(CkCallbackResumeThread());

      writeOutput(0);
      if(param.bDoGas) {
	  ckout << "Outputting gas properties ...";
#ifdef SUPERBUBBLE
          /* 
           * Write out additional variables when using superbubble
           * (multiphase properties and effective temperature)
           */
	      uHotOutputParams puHotOut(achFile, param.iBinaryOut, 0.0);
	      uOutputParams puOut(achFile, param.iBinaryOut, 0.0);
	      MassHotOutputParams pmHotOut(achFile, param.iBinaryOut, 0.0);
          double dTuFac = param.dGasConst/(param.dConstGamma-1)/param.dMeanMolWeight;
	      TempEffOutputParams pTeffOut(achFile, param.iBinaryOut, 0.0, param.bGasCooling, dTuFac);
#endif
	      GasDenOutputParams pDenOut(achFile, param.iBinaryOut, 0.0);
	      PresOutputParams pPresOut(achFile, param.iBinaryOut, 0.0);
	      HsmOutputParams pSphHOut(achFile, param.iBinaryOut, 0.0);
	      DivVOutputParams pDivVOut(achFile, param.iBinaryOut, 0.0);
	      PDVOutputParams pPDVOut(achFile, param.iBinaryOut, 0.0);
	      MuMaxOutputParams pMuMaxOut(achFile, param.iBinaryOut, 0.0);
	      CsOutputParams pCsOut(achFile, param.iBinaryOut, 0.0);
              if (param.iBinaryOut) {
#ifdef SUPERBUBBLE
                  outputBinary(puHotOut, param.bParaWrite,
                      CkCallbackResumeThread());
                  outputBinary(puOut, param.bParaWrite,
                      CkCallbackResumeThread());
                  outputBinary(pmHotOut, param.bParaWrite,
                      CkCallbackResumeThread());
                  outputBinary(pTeffOut, param.bParaWrite,
                      CkCallbackResumeThread());
#endif
                  outputBinary(pPresOut, param.bParaWrite,
                      CkCallbackResumeThread());
                  outputBinary(pDivVOut, param.bParaWrite,
                      CkCallbackResumeThread());
                  outputBinary(pPDVOut, param.bParaWrite,
                      CkCallbackResumeThread());
                  outputBinary(pMuMaxOut, param.bParaWrite,
                      CkCallbackResumeThread());
                  outputBinary(pCsOut, param.bParaWrite,
                      CkCallbackResumeThread());
#ifndef COOLING_NONE
                  if(param.bGasCooling) {
                      EDotOutputParams pEDotOut(achFile, param.iBinaryOut, 0.0);
                      outputBinary(pEDotOut, param.bParaWrite,
                          CkCallbackResumeThread());
                      }
#endif
                  }
              else {
#ifdef SUPERBUBBLE
                  writeProxy[0].outputASCII(pmHotOut, param.bParaWrite, CkCallbackResumeThread());
                  writeProxy[0].outputASCII(puHotOut, param.bParaWrite, CkCallbackResumeThread());
                  writeProxy[0].outputASCII(puOut, param.bParaWrite, CkCallbackResumeThread());
                  writeProxy[0].outputASCII(pTeffOut, param.bParaWrite,CkCallbackResumeThread());
#endif
                  writeProxy[0].outputASCII(pDenOut, param.bParaWrite, CkCallbackResumeThread());
                  writeProxy[0].outputASCII(pPresOut, param.bParaWrite, CkCallbackResumeThread());
                  writeProxy[0].outputASCII(pSphHOut, param.bParaWrite, CkCallbackResumeThread());
                  writeProxy[0].outputASCII(pDivVOut, param.bParaWrite, CkCallbackResumeThread());
                  writeProxy[0].outputASCII(pPDVOut, param.bParaWrite, CkCallbackResumeThread());
                  writeProxy[0].outputASCII(pMuMaxOut, param.bParaWrite, CkCallbackResumeThread());
                  writeProxy[0].outputASCII(pCsOut, param.bParaWrite, CkCallbackResumeThread());
#ifndef COOLING_NONE
                  if(param.bGasCooling) {
                      EDotOutputParams pEDotOut(achFile, 0, 0.0);
                      writeProxy[0].outputASCII(pEDotOut, param.bParaWrite,
					   CkCallbackResumeThread());
                      }
#endif
                  }
	  }
      ckout << "Outputting accelerations  ...";
      AccOutputParams pAcc(achFile, param.iBinaryOut, 0.0);
      if(param.iBinaryOut)
          outputBinary(pAcc, param.bParaWrite, CkCallbackResumeThread());
      else
          writeProxy[0].outputASCII(pAcc, param.bParaWrite, CkCallbackResumeThread());
#ifdef NEED_DT
      ckout << "Outputting dt ...";
      adjust(0);
      DtOutputParams pDt(achFile, param.iBinaryOut, 0.0);
      if(param.iBinaryOut)
          outputBinary(pDt, param.bParaWrite, CkCallbackResumeThread());
      else
          writeProxy[0].outputASCII(pDt, param.bParaWrite, CkCallbackResumeThread());
#endif
      RungOutputParams pRung(achFile, param.iBinaryOut, 0.0);
      KeyOutputParams pKey(achFile, param.iBinaryOut, 0.0);
      DomainOutputParams pDomain(achFile, param.iBinaryOut, 0.0);
      if(param.iBinaryOut) {
          outputBinary(pRung, param.bParaWrite, CkCallbackResumeThread());
          outputBinary(pKey, param.bParaWrite, CkCallbackResumeThread());
          outputBinary(pDomain, param.bParaWrite, CkCallbackResumeThread());
          }
      else {
          writeProxy[0].outputASCII(pRung, param.bParaWrite, CkCallbackResumeThread());
          writeProxy[0].outputASCII(pKey, param.bParaWrite, CkCallbackResumeThread());
          writeProxy[0].outputASCII(pDomain, param.bParaWrite, CkCallbackResumeThread());
          }
      if(param.bDoDensity) {
	  // The following call is to get the particles in key order
	  // before the sort.
	  treeProxy.drift(0.0, 0, 0, 0.0, 0.0, 0, true, param.dMaxEnergy,
                          CkCallbackResumeThread());
          domainDecomp(0);
          buildTree(0);
	  
	  ckout << "Calculating total densities ...";
	  DensitySmoothParams pDen(iTypeTotalDensity(param), 0);
	  startTime = CkWallTimer();
	  double dfBall2OverSoft2 = 0.0;
	  treeProxy.startSmooth(prepareSmoothParams(&pDen), 1, param.nSmooth, dfBall2OverSoft2,
					 CkCallbackResumeThread());
	  ckout << " took " << (CkWallTimer() - startTime) << " seconds."
		<< endl;
#if 0
	  // For testing concurrent Sph; we don't want to do the
	  // resmooth.

          ckout << "Recalculating densities ...";
          startTime = CkWallTimer();
	  treeProxy.startReSmooth(prepareSmoothParams(&pDen), CkCallbackResumeThread());
          ckout << " took " << (CkWallTimer() - startTime) << " seconds." << endl;
#endif
	  treeProxy.finishNodeCache(CkCallbackResumeThread());
          reOrder();
	  ckout << "Outputting densities ...";
	  startTime = CkWallTimer();
	  DenOutputParams pDenOut(achFile, param.iBinaryOut, 0.0);
          if(param.iBinaryOut)
              outputBinary(pDenOut, param.bParaWrite, CkCallbackResumeThread());
          else
              writeProxy[0].outputASCII(pDenOut, param.bParaWrite, CkCallbackResumeThread());
	  ckout << " took " << (CkWallTimer() - startTime) << " seconds."
		<< endl;
	  ckout << "Outputting hsmooth ...";
	  HsmOutputParams pHsmOut(achFile, param.iBinaryOut, 0.0);
          if(param.iBinaryOut)
              outputBinary(pHsmOut, param.bParaWrite, CkCallbackResumeThread());
          else
              writeProxy[0].outputASCII(pHsmOut, param.bParaWrite, CkCallbackResumeThread());
	  }
  }

  if(param.bBenchmark == 0) {
      treeProxy[0].flushStarLog(CkCallbackResumeThread());
      if(param.feedback->sn.bUseStoch)
          treeProxy[0].flushHMStarLog(CkCallbackResumeThread());
  }
	
#if COSMO_STATS > 0
  ckerr << "Outputting statistics ...";
  startTime = CkWallTimer();
  //Interval<unsigned int> dummy;
	
  treeProxy[0].outputStatistics(CkCallbackResumeThread());

  ckerr << " took " << (CkWallTimer() - startTime) << " seconds." << endl;
#endif

  ckout << "Done." << endl;
	
#ifdef HPM_COUNTER
  cacheNode.stopHPM(CkCallbackResumeThread());
  cacheGravPart.stopHPM(CkCallbackResumeThread());
  cacheSmoothPart.stopHPM(CkCallbackResumeThread());
#endif
  ckout << endl << "******************" << endl << endl; 
  // Some memory cleanup
  // This is just for debugging memory problems, so comment it out for
  // now to avoid tickling QD bugs.
  // delete param.stfm;
  // treeProxy.ckDestroy();
  // CkWaitQD();
  CkExit();
}
/**
 * @brief Main::starCenterOfMass Calculates the total mass and center of mass
 * of all the star particles and saves them to all the available COOL structs.
 *
 * Requires that cooling for planets be enabled at compile time.
 */
void Main::starCenterOfMass()
{
#ifndef COOLING_NONE
#ifdef COOLING_PLANET
    CkReductionMsg *msg;
    // Get the sums of (mass * pos) and (mass) of all the star particles
    treeProxy.starCenterOfMass(CkCallbackResumeThread((void*&)msg));
    double *dMassPos = (double *) msg->getData();

    // Calculate the center of mass
    double dCenterOfMass[4];
    for (int i=0; i<3; ++i) {
        dCenterOfMass[i] = dMassPos[i]/dMassPos[3];
    }
    // Record the total mass
    dCenterOfMass[3] = dMassPos[3];
    // Clean up
    delete msg;
    // Send center of mass to everyone
    dMProxy.SetStarCM(dCenterOfMass, CkCallbackResumeThread());
#endif
#endif
}

///
/// @brief Write out the timing information
/// @param iStep Step number
///
void
Main::writeTimings(int iStep)
{
    string achTimeFileName = string(param.achOutName) + ".timings";
    timing_fields tTotal;
    tTotal.clear();
    
    FILE *fpTime = fopen(achTimeFileName.c_str(), "a");
    CkAssert(fpTime != NULL);
    
    fprintf(fpTime, "# Timings for step %d\n", iStep);
    fprintf(fpTime, "# Rung Count Grav     uDot     DD       LoadB    TBuild   Adjust   EAdjust  Kick     Drift    Cache    Collision\n");
    for(int i = 0; i < timings.size(); i++) {
        if(timings[i].count) {
            if(i == PHASE_FEEDBACK) {
                fprintf(fpTime, "# SF/Feedback: count StarForm, FeedB, DistFeedB,  DD,      LoadB,  TBuild\n");
                fprintf(fpTime, "               %d   %f  %f %f %f %f %f\n", timings[i].count,
                        timings[i].tGrav, timings[i].tAdjust, timings[i].tuDot,
                        timings[i].tDD, timings[i].tLoadB, timings[i].tTBuild);
                }
            else {
                fprintf(fpTime, "    %d  %d    %f %f %f %f %f %f %f %f %f %f %f\n", i,
                        timings[i].count, timings[i].tGrav,
                        timings[i].tuDot, timings[i].tDD,
                        timings[i].tLoadB, timings[i].tTBuild,
                        timings[i].tAdjust, timings[i].tEmergAdjust,
                        timings[i].tKick, timings[i].tDrift,
                        timings[i].tCache, timings[i].tColl);
                tTotal.tGrav += timings[i].tGrav;
                tTotal.tColl += timings[i].tColl;
                tTotal.tuDot += timings[i].tuDot;
                tTotal.tDD += timings[i].tDD;
                tTotal.tLoadB += timings[i].tLoadB;
                tTotal.tTBuild += timings[i].tTBuild;
                tTotal.tAdjust += timings[i].tAdjust;
                tTotal.tEmergAdjust += timings[i].tEmergAdjust;
                tTotal.tKick += timings[i].tKick;
                tTotal.tDrift += timings[i].tDrift;
                tTotal.tCache += timings[i].tCache;
                }
            }
        }
    fprintf(fpTime, "Totals:     %f %f %f %f %f %f %f %f %f %f %f\n",
                        tTotal.tGrav,
                        tTotal.tuDot, tTotal.tDD,
                        tTotal.tLoadB, tTotal.tTBuild,
                        tTotal.tAdjust, tTotal.tEmergAdjust,
                        tTotal.tKick, tTotal.tDrift,
                        tTotal.tCache, tTotal.tColl);
    fclose(fpTime);
}
///
/// @brief Write collision events in buffer to log file and clear the buffer
///

void Main::writeCollLog(const char *achLogFileName)
{
#ifdef COLLISION
    static int first = 1;
    FILE *fpLog = fopen(achLogFileName, "a");
    if(first && (!bIsRestarting || dTimeOld == 0.0)) {
	fprintf(fpLog, "time collType iorder1 iorder2 m1 m2 r1 r2 x1x x1y x1z x2x x2y x2z v1x v1y v1z v2x v2y v2z w1x w1y w1z w2x w2y w2z\n");
	first = 0;
    }

    for (size_t i = 0; i < param.collision.collBuffer.size(); ++i) {
        fprintf(fpLog, "%s", param.collision.collBuffer[i].c_str());
    }
    param.collision.collBuffer.clear();

    fclose(fpLog);
#endif
}

///
/// \brief Calculate various energy and momentum quantities, and output them
/// to a log file.
///

void
Main::calcEnergy(double dTime, double wallTime, const char *achLogFileName)
{
    CkReductionMsg *msg;
    CkReductionMsg *msg2;
    CkReductionMsg *msg3;
    treeProxy.calcEnergy(CkCallbackResumeThread((void*&)msg));
    treeProxy.calcMaxVals(CkCallbackResumeThread((void*&)msg2));
    treeProxy.calcMinVals(CkCallbackResumeThread((void*&)msg3));
    double *dSum = (double *) msg->getData();
    double *dMax = (double *) msg2->getData();
    double *dMin = (double *) msg3->getData();
    static int first = 1;

    FILE *fpLog = fopen(achLogFileName, "a");

    double a = csmTime2Exp(param.csm, dTime);
    double T = dSum[ES_T];
    double U = dSum[ES_U];
    if(!param.bDoGravity) U *= 2.0;
    double Eth = dSum[ES_ETH];
    double Emag = dSum[ES_EMAG];
    double EClean = dSum[ES_ECLEAN];
    // Expansion work, as in gasoline's msrCalcEandL
    double dWexp = (5.0 - 3.0*param.dConstGamma)*Eth + Emag + EClean;

    if(first && (!bIsRestarting || dTimeOld == 0.0)) {
	// Columns 1-56 are gasoline's log line (main.c, msrCalcEandL) in the
	// same order and with the same definitions; quantities ChaNGa does not
	// compute are written as 0.  ChaNGa-only diagnostics follow from 57.
	fprintf(fpLog, "# [dTime] [z] [E] [T] [U] [Eth] [Emag] [EClean] [S] [Se] [Lx] [Ly] [Lz] [Llinx] [Lliny] [Llinz] [cmx] [cmy] [cmz] [MWxy] [MWyz] [MWzx] [RSx] [RSy] [RSz] [VdivBsum] [Vsys] [divBerrAvg] [divBerrMax] [alphaAvg] [alphaMax] [betaMax] [betaAvg] [betaMin] [etaresAvg] [kinviscAvg] [Prandtl] [rmsmach] [vrms] [rhogasAvg] [rhogasMax] [Q1Avg] [Q1Max] [Q2Avg] [Q2Max] [E0Avg] [E0Max] [Q4Avg] [Q4Max] [WallTime] [dWMax] [dIMax] [dEMax] [dMultiEff] [nMerged] [Hcross] [Brms] [TotalEVir] [Evir] [TotalECosmo] [Lerrx] [Lerry] [Lerrz]"
#ifdef MHD_ENERGYDEBUG
		" [EDebug]"
#endif
		"\n");
	dEcosmo = 0.0;
	}
    else if(param.csm->bComove) {
	/*
	 * Estimate integral (\dot a*U*dt) over the interval.
	 * Note that this is equal to integral (W*da) and the latter
	 * is more accurate when a is changing rapidly.
	 */
	double aOld = csmTime2Exp(param.csm, dTimeOld);
	dEcosmo += 0.5*(a - aOld)*(U + dUOld);
	dEcosmo += 0.5*(a*dWexp + aOld*dWexpOld)*(a - aOld);
	}
    first = 0;
    dUOld = U;
    dWexpOld = dWexp;
    dTimeOld = dTime;
    U *= a;
    double Evir = a*dSum[ES_EVIR];

    double vrms = sqrt(dSum[ES_VRMS]/nTotalParticles);
    double rmsmach = 0.0, divBerrAvg = 0.0, alphaAvg = 0.0, rhogasAvg = 0.0;
    double Q1Avg = 0.0, Q2Avg = 0.0, E0Avg = 0.0, Q4Avg = 0.0, Brms = 0.0;
    if(nTotalSPH > 0) {
	rmsmach = sqrt(dSum[ES_RMSMACH]/nTotalSPH);
	divBerrAvg = dSum[ES_DIVBERR]/nTotalSPH;
	alphaAvg = dSum[ES_ALPHA]/nTotalSPH;
	rhogasAvg = dSum[ES_RHOGAS]/nTotalSPH;
	Q1Avg = dSum[ES_Q1]/nTotalSPH;
	Q2Avg = dSum[ES_Q2]/nTotalSPH;
	E0Avg = dSum[ES_E0]/nTotalSPH;
	Q4Avg = dSum[ES_Q4]/nTotalSPH;
	Brms = sqrt(dSum[ES_B2]/nTotalSPH);
	}
    double betaAvg = (dSum[ES_B2] > 0.0 ? dSum[ES_BETA]/dSum[ES_B2] : 0.0);

    double z = 1.0/a - 1.0;
    double E = T + U - dEcosmo + a*a*(Eth + Emag + EClean);
    // Energy using the virial of Clausius
    double EVirTot = T + Evir - dEcosmo + a*a*(Eth + Emag + EClean);
    fprintf(fpLog, "%.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e"
	    " %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e"
	    " %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e"
	    " %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e"
	    " %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e"
	    " %.4e %.4e %.4e %.4e %.4e %.4e %.12e"
	    " %.12e %.12e %.12e %.12e %.12e %.12e %.12e",
	    dTime, z, E, T, U, Eth, Emag, EClean, dSum[ES_S], dSum[ES_SE],
	    dSum[ES_LX], dSum[ES_LY], dSum[ES_LZ],
	    dSum[ES_LLINX], dSum[ES_LLINY], dSum[ES_LLINZ],
	    dSum[ES_CMX]/dSum[ES_MASS], dSum[ES_CMY]/dSum[ES_MASS],
	    dSum[ES_CMZ]/dSum[ES_MASS],
	    dSum[ES_MWX], dSum[ES_MWY], dSum[ES_MWZ],
	    dSum[ES_RSX], dSum[ES_RSY], dSum[ES_RSZ],
	    dSum[ES_VDIVB], dSum[ES_VSYS], divBerrAvg, dMax[EM_DIVBERR],
	    alphaAvg, dMax[EM_ALPHA], dMax[EM_BETA], betaAvg, dMin[0],
	    0.0, 0.0, 0.0,	// [etaresAvg] [kinviscAvg] [Prandtl]: no PRANDTL
	    rmsmach, vrms, rhogasAvg, dMax[EM_RHOGAS],
	    Q1Avg, dMax[EM_Q1], Q2Avg, dMax[EM_Q2],
	    E0Avg, dMax[EM_E0], Q4Avg, dMax[EM_Q4],
	    wallTime,
	    0.0, 0.0, 0.0, 0.0, 0.0,	// [dWMax] [dIMax] [dEMax] [dMultiEff] [nMerged]
	    dSum[ES_HCROSS],
	    Brms, EVirTot, Evir, dEcosmo,
	    dSum[ES_LERRX], dSum[ES_LERRY], dSum[ES_LERRZ]);
#ifdef MHD_ENERGYDEBUG
    // the energy the divergence cleaning removed so far: E + EDebug is conserved
    fprintf(fpLog, " %.12e", dSum[ES_EDEBUG]);
#endif
    fprintf(fpLog, "\n");
    fclose(fpLog);
    delete msg;
    delete msg2;
    delete msg3;
}

#include <errno.h>
/// @brief mkdir with error checking
inline int safeMkdir(const char *achFile) {
    struct stat buf;
    int ret = stat(achFile, &buf);
    if(ret != 0 && errno == ENOENT)
        return mkdir(achFile, 0755);
    CkError("WARNING: overwriting existing directory or file\n");
    if(S_ISDIR(buf.st_mode))
        return 0;
    unlink(achFile);
    return mkdir(achFile, 0755);
    }

/// @brief determine if directory
int path_is_directory (const char* path) {
    struct stat s_buf;

    if (stat(path, &s_buf))
        return 0;

    return S_ISDIR(s_buf.st_mode);
}

#include <dirent.h>
/// @brief function to remove directory tree on Unix
void delete_dir_tree (const char* achDir) {
    DIR*            dp;
    struct dirent*  ep;

    dp = opendir(achDir);

    while ((ep = readdir(dp)) != NULL) {
        if(strcmp(ep->d_name, ".") == 0 || strcmp(ep->d_name, "..") == 0)
            continue;
        auto file_name = make_formatted_string("%s/%s", achDir, ep->d_name);
        char const* p_buf = file_name.c_str();
        if (path_is_directory(p_buf))
            delete_dir_tree(p_buf);
        else
            unlink(p_buf);
        }

    closedir(dp);
    rmdir(achDir);
}

///
/// @brief Output a snapshot
/// @param iStep Timestep we are outputting, used for file name.
///

void Main::writeOutput(int iStep) 
{
    double dOutTime;
    double dvFac;
    double startTime = 0.0;

    auto file_name = make_formatted_string("%s.%06i",param.achOutName,iStep);
    char const* achFile = file_name.c_str();
    if(param.csm->bComove) {
	dOutTime = csmTime2Exp(param.csm, dTime);
	dvFac = 1.0/(dOutTime*dOutTime);
	}
    else {
	dOutTime = dTime;
	dvFac = 1.0;
	}
    
    reOrder();

    double duTFac = (param.dConstGamma-1)*param.dMeanMolWeight/param.dGasConst;
    
    if(verbosity) {
        ckout << "Writing binary file ...";
        startTime = CkWallTimer();
        }
    if(param.iBinaryOut != 6)
        {
        if(path_is_directory(achFile)) {
            CkError("WARNING: overwriting existing directory\n");
            delete_dir_tree(achFile);
            }

        if(param.bParaWrite)
            writeProxy.setupWrite(0, 0, achFile, dOutTime, dvFac, duTFac,
                                 param.bDoublePos, param.bDoubleVel,
                                 param.bGasCooling, CkCallbackResumeThread());
        else
            writeProxy[0].serialWrite(0, achFile, dOutTime, dvFac, duTFac,
                                     param.bDoublePos, param.bDoubleVel,
                                     param.bGasCooling, CkCallbackResumeThread());
        }
    else { // N-Chilada output
        // Set up N-Chilada directory structure
        CkMustAssert(safeMkdir(achFile) == 0, "Can't create N-Chilada directories\n");
        if(nTotalSPH > 0) {
            string dirname(string(achFile) + "/gas");
            CkMustAssert(safeMkdir(dirname.c_str()) == 0, "Can't create N-Chilada directories\n");
            }
        if(nTotalDark > 0) {
            string dirname(string(achFile) + "/dark");
            CkMustAssert(safeMkdir(dirname.c_str()) == 0, "Can't create N-Chilada directories\n");
            }
        if(nTotalStar > 0) {
            string dirname(string(achFile) + "/star");
            CkMustAssert(safeMkdir(dirname.c_str()) == 0, "Can't create N-Chilada directories\n");
            }
        MassOutputParams pMassOut(achFile, param.iBinaryOut, dOutTime);
        outputBinary(pMassOut, param.bParaWrite, CkCallbackResumeThread());
        PosOutputParams pPosOut(achFile, param.iBinaryOut, dOutTime);
        outputBinary(pPosOut, param.bParaWrite, CkCallbackResumeThread());
        VelOutputParams pVelOut(achFile, param.iBinaryOut, dOutTime, dvFac);
        outputBinary(pVelOut, param.bParaWrite, CkCallbackResumeThread());
        SoftOutputParams pSoftOut(achFile, param.iBinaryOut, dOutTime);
        outputBinary(pSoftOut, param.bParaWrite, CkCallbackResumeThread());
        PotOutputParams pPotOut(achFile, param.iBinaryOut, dOutTime);
        outputBinary(pPotOut, param.bParaWrite, CkCallbackResumeThread());

#ifdef COLLISION
        if (nTotalDark > 0) {
            SpinOutputParams wOut(achFile, param.iBinaryOut, dOutTime);
            outputBinary(wOut, param.bParaWrite, CkCallbackResumeThread());
            }
#endif

        if(nTotalSPH > 0) {
            GasDenOutputParams pGasDenOut(achFile, param.iBinaryOut, dOutTime);
            outputBinary(pGasDenOut, param.bParaWrite,
                CkCallbackResumeThread());
            TempOutputParams pTempOut(achFile, param.iBinaryOut, dOutTime,
                param.bGasCooling, duTFac);
            outputBinary(pTempOut, param.bParaWrite, CkCallbackResumeThread());
            HsmOutputParams pHsmOut(achFile, param.iBinaryOut, dOutTime);
            outputBinary(pHsmOut, param.bParaWrite, CkCallbackResumeThread());
            }
        if(nTotalSPH > 0 || nTotalStar > 0) {
            MetalsOutputParams pMetalsOut(achFile, param.iBinaryOut, dOutTime);
            outputBinary(pMetalsOut, param.bParaWrite, CkCallbackResumeThread());
            }
        if(nTotalStar > 0) {
            TimeFormOutputParams pTimeFormOut(achFile, param.iBinaryOut, dOutTime);
            outputBinary(pTimeFormOut, param.bParaWrite, CkCallbackResumeThread());
            }
        }
    if(verbosity)
        ckout << " took " << (CkWallTimer() - startTime) << " seconds."
              << endl;
    
    if(verbosity) {
	ckout << "Writing arrays ...";
	startTime = CkWallTimer();
	}

    OxOutputParams pOxOut(achFile, param.iBinaryOut, dOutTime);
    FeOutputParams pFeOut(achFile, param.iBinaryOut, dOutTime);
    MFormOutputParams pMFormOut(achFile, param.iBinaryOut, dOutTime);
    coolontimeOutputParams pcoolontimeOut(achFile, param.iBinaryOut, dOutTime);
    ESNRateOutputParams pESNRateOut(achFile, param.iBinaryOut, dOutTime);
#if defined (CULLENALPHA) || defined (CORRPARTITION)
    AlphaOutputParams pAlphaOut(achFile, param.iBinaryOut, dOutTime);
#endif
    AccOutputParams pAcc(achFile, param.iBinaryOut, dOutTime);

#ifdef CULLENALPHA 
    DvDsOutputParams pDvDsOut(achFile, param.iBinaryOut, dOutTime);
#endif
#ifdef MHD
    BFieldOutputParams pBFieldOut(achFile, param.iBinaryOut, dOutTime);
    CurlBFieldOutputParams pCurlBFieldOut(achFile, param.iBinaryOut, dOutTime);
    DivBFieldOutputParams pDivBFieldOut(achFile, param.iBinaryOut, dOutTime);
    BCleanFieldOutputParams pBCleanFieldOut(achFile, param.iBinaryOut, dOutTime);
#endif
#ifdef HYPCOND
    QCondOutputParams pQCondOut(achFile, param.iBinaryOut, dOutTime);
#endif
#ifndef COOLING_NONE
    Cool0OutputParams pCool0Out(achFile, param.iBinaryOut, dOutTime);
    Cool1OutputParams pCool1Out(achFile, param.iBinaryOut, dOutTime);
    Cool2OutputParams pCool2Out(achFile, param.iBinaryOut, dOutTime);
#ifdef COOLING_MOLECULARH
    Cool3OutputParams pCool3Out(achFile, param.iBinaryOut, dOutTime); 
    LWOutputParams pLWOut(achFile, param.iBinaryOut, dOutTime);
#ifdef SHIELDSF
    ShieldOutputParams pShieldOut(achFile, param.iBinaryOut, dOutTime);
#endif
#endif /*COOLING_MOLECULARH*/
#endif
#ifdef SUPERBUBBLE
          /* 
           * Write out additional variables when using superbubble
           * (multiphase properties and effective temperature)
           */
	      MassHotOutputParams pmHotOut(achFile, param.iBinaryOut, 0.0);
	      uHotOutputParams puHotOut(achFile, param.iBinaryOut, 0.0);
	      uOutputParams puOut(achFile, param.iBinaryOut, 0.0);
          double dTuFac = param.dGasConst/(param.dConstGamma-1)/param.dMeanMolWeight;
	      TempEffOutputParams pTeffOut(achFile, param.iBinaryOut, 0.0, param.bGasCooling, dTuFac);
#endif
#ifdef DIFFUSION
    MetalsDotOutputParams pMetalsDotOut(achFile, param.iBinaryOut, dOutTime);
    OxygenMassFracDotOutputParams pOxDotOut(achFile, param.iBinaryOut, dOutTime);
    IronMassFracDotOutputParams pFeDotOut(achFile, param.iBinaryOut, dOutTime);
#endif
    SoftOutputParams pSoftOut(achFile, param.iBinaryOut, dOutTime);
    HsmOutputParams pHsmOut(achFile, param.iBinaryOut, dOutTime);
    CsOutputParams pCSOut(achFile, param.iBinaryOut, dOutTime);
    RungOutputParams pRung(achFile, param.iBinaryOut, dOutTime);

    if (param.iBinaryOut) {
        outputBinary(pRung, param.bParaWrite, CkCallbackResumeThread());
	outputBinary(pAcc, param.bParaWrite, CkCallbackResumeThread());
#if defined (CULLENALPHA) || defined (CORRPARTITION)
        outputBinary(pAlphaOut, param.bParaWrite, CkCallbackResumeThread());
#endif
#ifdef CULLENALPHA
	outputBinary(pDvDsOut, param.bParaWrite, CkCallbackResumeThread());
#endif
#ifdef MHD
	outputBinary(pBFieldOut, param.bParaWrite, CkCallbackResumeThread());
  outputBinary(pCurlBFieldOut, param.bParaWrite, CkCallbackResumeThread());
  outputBinary(pDivBFieldOut, param.bParaWrite, CkCallbackResumeThread());
  outputBinary(pBCleanFieldOut, param.bParaWrite, CkCallbackResumeThread());
#endif
#ifdef HYPCOND
        outputBinary(pQCondOut, param.bParaWrite, CkCallbackResumeThread());
#endif
        if (param.bStarForm || param.bFeedback) {
#ifdef SUPERBUBBLE
      outputBinary(puHotOut, param.bParaWrite, CkCallbackResumeThread());
      outputBinary(puOut, param.bParaWrite, CkCallbackResumeThread());
      outputBinary(pmHotOut, param.bParaWrite, CkCallbackResumeThread());
      outputBinary(pTeffOut, param.bParaWrite, CkCallbackResumeThread());
#endif
        outputBinary(pOxOut, param.bParaWrite, CkCallbackResumeThread());
        outputBinary(pFeOut, param.bParaWrite, CkCallbackResumeThread());
        outputBinary(pMFormOut, param.bParaWrite, CkCallbackResumeThread());
        outputBinary(pcoolontimeOut, param.bParaWrite, CkCallbackResumeThread());
        outputBinary(pESNRateOut, param.bParaWrite, CkCallbackResumeThread());
            }
#ifndef COOLING_NONE
	if(param.bGasCooling) {
	    outputBinary(pCool0Out, param.bParaWrite, CkCallbackResumeThread());
	    outputBinary(pCool1Out, param.bParaWrite, CkCallbackResumeThread());
	    outputBinary(pCool2Out, param.bParaWrite, CkCallbackResumeThread());
#ifdef COOLING_MOLECULARH
	    outputBinary(pCool3Out, param.bParaWrite, CkCallbackResumeThread());
#endif /*COOLING_MOLECULARH*/
            }
#ifdef COOLING_MOLECULARH
        if(param.bDoStellarLW)
            outputBinary(pLWOut, param.bParaWrite, CkCallbackResumeThread());
#ifdef SHIELDSF
        outputBinary(pShieldOut, param.bParaWrite, CkCallbackResumeThread());
#endif
#endif /*COOLING_MOLECULARH*/
#endif
	if(param.bDoSoftOutput && param.iBinaryOut != 6) {
	    outputBinary(pSoftOut, param.bParaWrite, CkCallbackResumeThread());
            }
	    
	if(param.bDohOutput && param.iBinaryOut != 6) {
	    outputBinary(pHsmOut, param.bParaWrite, CkCallbackResumeThread());
            }
	if(param.bDoCSound)
	    outputBinary(pCSOut, param.bParaWrite, CkCallbackResumeThread());
#ifdef DIFFUSION
        if(param.bDoGas)
            outputBinary(pMetalsDotOut, param.bParaWrite,
                CkCallbackResumeThread());
        if (param.bStarForm || param.bFeedback) {
            outputBinary(pOxDotOut, param.bParaWrite, CkCallbackResumeThread());
            outputBinary(pFeDotOut, param.bParaWrite, CkCallbackResumeThread());
            }
#endif
	if(param.bDoIOrderOutput || param.bStarForm || param.bFeedback) {
	    IOrderOutputParams pIOrdOut(achFile, param.iBinaryOut, dOutTime);
	    outputBinary(pIOrdOut, param.bParaWrite, CkCallbackResumeThread());
        if(param.bDoGas 
#ifndef SPLITGAS
	   && param.bStarForm
#endif
           )
        {
		IGasOrderOutputParams pIGasOrdOut(achFile, param.iBinaryOut,
                    dOutTime);
		outputBinary(pIGasOrdOut, param.bParaWrite,
                                             CkCallbackResumeThread());
                }
            }
        //SIDM
        if(param.iSIDMSelect!=0) {
#ifdef SIDMINTERACT
            iNSIDMOutputParams pNSIDMOut(achFile, param.iBinaryOut, dOutTime);
            outputBinary(pNSIDMOut, param.bParaWrite,
                         CkCallbackResumeThread());
#endif
            }
	} else {
#ifdef CULLENALPHA
        writeProxy[0].outputASCII(pAlphaOut, param.bParaWrite,
                               CkCallbackResumeThread());
        writeProxy[0].outputASCII(pDvDsOut, param.bParaWrite,
                               CkCallbackResumeThread());
#endif
#ifdef MHD
        writeProxy[0].outputASCII(pBFieldOut, param.bParaWrite,
				 CkCallbackResumeThread());
        writeProxy[0].outputASCII(pCurlBFieldOut, param.bParaWrite,
          CkCallbackResumeThread());
        writeProxy[0].outputASCII(pDivBFieldOut, param.bParaWrite,
          CkCallbackResumeThread());
        writeProxy[0].outputASCII(pBCleanFieldOut, param.bParaWrite,
          CkCallbackResumeThread());
#endif
#ifdef HYPCOND
        writeProxy[0].outputASCII(pQCondOut, param.bParaWrite,
                                  CkCallbackResumeThread());
#endif
	if (param.bStarForm || param.bFeedback) {
#ifdef SUPERBUBBLE
      writeProxy[0].outputASCII(pmHotOut, param.bParaWrite, CkCallbackResumeThread());
      writeProxy[0].outputASCII(puHotOut, param.bParaWrite, CkCallbackResumeThread());
      writeProxy[0].outputASCII(puOut, param.bParaWrite, CkCallbackResumeThread());
      writeProxy[0].outputASCII(pTeffOut, param.bParaWrite,CkCallbackResumeThread());
#endif
        writeProxy[0].outputASCII(pRung, param.bParaWrite,
                                 CkCallbackResumeThread());
	    writeProxy[0].outputASCII(pOxOut, param.bParaWrite,
				     CkCallbackResumeThread());
	    writeProxy[0].outputASCII(pFeOut, param.bParaWrite,
				     CkCallbackResumeThread());
	    writeProxy[0].outputASCII(pMFormOut, param.bParaWrite,
				      CkCallbackResumeThread());
	    writeProxy[0].outputASCII(pcoolontimeOut, param.bParaWrite,
				     CkCallbackResumeThread());
	    writeProxy[0].outputASCII(pESNRateOut, param.bParaWrite,
				      CkCallbackResumeThread());
    }
#ifndef COOLING_NONE
	if(param.bGasCooling) {
	    writeProxy[0].outputASCII(pCool0Out, param.bParaWrite,
				     CkCallbackResumeThread());
	    writeProxy[0].outputASCII(pCool1Out, param.bParaWrite,
				     CkCallbackResumeThread());
	    writeProxy[0].outputASCII(pCool2Out, param.bParaWrite,
				     CkCallbackResumeThread());
#ifdef COOLING_MOLECULARH
	    writeProxy[0].outputASCII(pCool3Out, param.bParaWrite,
				     CkCallbackResumeThread());
#endif /*COOLING_MOLECULARH*/
	}
#ifdef COOLING_MOLECULARH
	if(param.bDoStellarLW)
	  writeProxy[0].outputASCII(pLWOut, param.bParaWrite,
				   CkCallbackResumeThread());  
#ifdef SHIELDSF
        writeProxy[0].outputASCII(pShieldOut, param.bParaWrite,
                                 CkCallbackResumeThread());  
#endif
#endif /*COOLING_MOLECULARH*/
#endif
#ifdef DIFFUSION
        if (param.bStarForm || param.bFeedback) {
            writeProxy[0].outputASCII(pMetalsDotOut, param.bParaWrite,
                                     CkCallbackResumeThread());
	    writeProxy[0].outputASCII(pOxDotOut, param.bParaWrite,
				     CkCallbackResumeThread());
	    writeProxy[0].outputASCII(pFeDotOut, param.bParaWrite,
				     CkCallbackResumeThread());
	    }
#endif
	if(param.bDoSoftOutput)
	    writeProxy[0].outputASCII(pSoftOut, param.bParaWrite,
				      CkCallbackResumeThread());
	if(param.bDohOutput)
	    writeProxy[0].outputASCII(pHsmOut, param.bParaWrite,
				     CkCallbackResumeThread());
	if(param.bDoCSound)
	    writeProxy[0].outputASCII(pCSOut, param.bParaWrite,
				      CkCallbackResumeThread());
	if(param.bDoIOrderOutput || param.bStarForm || param.bFeedback) {
	    IOrderOutputParams pIOrdOut(achFile, param.iBinaryOut, dOutTime);
	    writeProxy[0].outputASCII(pIOrdOut, param.bParaWrite,
					CkCallbackResumeThread());
        if(param.bDoGas 
#ifndef SPLITGAS
	   && param.bStarForm
#endif
           )
        {
		IGasOrderOutputParams pIGasOrdOut(achFile, param.iBinaryOut,
                    dOutTime);
		writeProxy[0].outputASCII(pIGasOrdOut, param.bParaWrite,
					    CkCallbackResumeThread());
	      }
	  }
        //SIDM
        if(param.iSIDMSelect!=0) {
#ifdef SIDMINTERACT
            iNSIDMOutputParams pNSIDMOut(achFile, param.iBinaryOut, dOutTime);
            writeProxy[0].outputASCII(pNSIDMOut, param.bParaWrite,
                                          CkCallbackResumeThread());
#endif
            }
	}
      
#ifdef FDM
    if(param.bFDM) {
        // Dark-particle density (gather), Q, -grad Q and grad ln rho
        // (comoving)
        FDMRhoOutputParams pFDMRho(achFile, param.iBinaryOut, dOutTime);
        FDMQOutputParams pFDMQ(achFile, param.iBinaryOut, dOutTime);
#ifdef FDM_DEBUG
        FDMAccOutputParams pFDMAcc(achFile, param.iBinaryOut, dOutTime);
#endif
        FDMGradOutputParams pFDMGrad(achFile, param.iBinaryOut, dOutTime);
        FDMEOutputParams pFDME(achFile, param.iBinaryOut, dOutTime);
        if(param.iBinaryOut) {
            outputBinary(pFDMRho, param.bParaWrite, CkCallbackResumeThread());
            outputBinary(pFDMQ, param.bParaWrite, CkCallbackResumeThread());
#ifdef FDM_DEBUG
            outputBinary(pFDMAcc, param.bParaWrite, CkCallbackResumeThread());
#endif
            outputBinary(pFDMGrad, param.bParaWrite, CkCallbackResumeThread());
            if(param.bFDMDiss)
                outputBinary(pFDME, param.bParaWrite, CkCallbackResumeThread());
            }
        else {
            writeProxy[0].outputASCII(pFDMRho, param.bParaWrite,
                                      CkCallbackResumeThread());
            writeProxy[0].outputASCII(pFDMQ, param.bParaWrite,
                                      CkCallbackResumeThread());
#ifdef FDM_DEBUG
            writeProxy[0].outputASCII(pFDMAcc, param.bParaWrite,
                                      CkCallbackResumeThread());
#endif
            writeProxy[0].outputASCII(pFDMGrad, param.bParaWrite,
                                      CkCallbackResumeThread());
            if(param.bFDMDiss)
                writeProxy[0].outputASCII(pFDME, param.bParaWrite,
                                          CkCallbackResumeThread());
            }
        }
#endif

    if(verbosity)
	ckout << " took " << (CkWallTimer() - startTime) << " seconds."
	      << endl;
    if(param.nSteps != 0 && param.bDoDensity) {
        // The following call is to get the particles in key order
        // before the sort.
        treeProxy.drift(0.0, 0, 0, 0.0, 0.0, 0, true, param.dMaxEnergy,
                        CkCallbackResumeThread());
        domainDecomp(0);
        buildTree(0);

	if(verbosity)
	    ckout << "Calculating total densities ...";
	DensitySmoothParams pDen(iTypeTotalDensity(param), 0);
	startTime = CkWallTimer();
	double dfBall2OverSoft2 = 0.0;
	treeProxy.startSmooth(prepareSmoothParams(&pDen), 1, param.nSmooth, dfBall2OverSoft2,
			      CkCallbackResumeThread());
	treeProxy.finishNodeCache(CkCallbackResumeThread());

        reOrder();
        
	if(verbosity) {
	    ckout << "Outputting densities ...";
	    }
	startTime = CkWallTimer();
	DenOutputParams pDenOut(string(achFile), param.iBinaryOut, dOutTime);
	if (param.iBinaryOut)
	    outputBinary(pDenOut, param.bParaWrite, CkCallbackResumeThread());
	else
	    writeProxy[0].outputASCII(pDenOut, param.bParaWrite, CkCallbackResumeThread());
	ckout << " took " << (CkWallTimer() - startTime) << " seconds."
	      << endl;

	if(param.bDoGas) {	// recalculate gas densities for timestep
#ifdef CORRPARTITION
	    // fDensity and fBall carry the gas state from step to step: put
	    // back the values the total densities overwrote.
	    treeProxy.restoreCorrDensity(param.nSmooth, CkCallbackResumeThread());
#else
	    if(verbosity)
		ckout << "Recalculating gas densities ...";
	    startTime = CkWallTimer();
	    // The following call is to get the particles in key order
	    // before the sort.
	    treeProxy.drift(0.0, 0, 0, 0.0, 0.0, 0, true, param.dMaxEnergy,
                            CkCallbackResumeThread());
            domainDecomp(0);
            buildTree(0);
	    DensitySmoothParams pDenGas(TYPE_GAS, 0);
	    dfBall2OverSoft2 = 4.0*param.dhMinOverSoft*param.dhMinOverSoft;
	    treeProxy.startSmooth(prepareSmoothParams(&pDenGas), 1, param.nSmooth, dfBall2OverSoft2,
				  CkCallbackResumeThread());
	    treeProxy.finishNodeCache(CkCallbackResumeThread());
	    if(verbosity)
		ckout << " took " << (CkWallTimer() - startTime) << " seconds."
		      << endl;
#endif
        }
    }
    if(param.nSteps != 0) {     // Get particles back to home
                                // processors for continuing the simulation.
        // The following call is to get the particles in key order
        // before the sort.
        treeProxy.drift(0.0, 0, 0, 0.0, 0.0, 0, true, param.dMaxEnergy,
                        CkCallbackResumeThread());
        domainDecomp(0);
    }
        
    if(param.iBinaryOut == 6)
        writeNCXML(achFile);
    }

///
/// @brief Calculate timesteps of particles.
///
/// Particles on the KickRung and shorter have their timesteps
/// adjusted.  Calls TreePiece::adjust().
///
/// @param iKickRung Rung (and above) about to be kicked.
///

/// @brief Arguments of TreePiece::adjust() for rung iKickRung
void Main::adjustArgs(int iKickRung, AdjustArgs &aa)
{
    double a = csmTime2Exp(param.csm,dTime);
    double dDiffCoeff = (param.dMetalDiffusionCoeff > param.dThermalDiffusionCoeff ? 
        param.dMetalDiffusionCoeff : param.dThermalDiffusionCoeff);
#ifdef MHD
    // The turbulent resistivity channel also scales diff(), as in gasoline.
    if (param.dMagDiffTurb > dDiffCoeff) dDiffCoeff = param.dMagDiffTurb;
#endif
    // FDM: dt = dEtaFDM (a h)^2/(hbar/m) for dark particles, h = fBall/2
    // comoving; 0 switches the criterion off.
    double dFDMDtFac = 0.0;
#ifdef FDM
    if (param.bFDM && param.dEtaFDM > 0.0)
        dFDMDtFac = param.dEtaFDM*a*a/param.dFDMHbarOverM;
#endif
    aa.iKickRung = iKickRung;
    aa.bEpsAccStep = param.bEpsAccStep;
    aa.bEpsAccH = param.bEpsAccH;
    aa.bGravStep = param.bGravStep;
    aa.bSphStep = param.bSphStep;
    aa.bDoGas = param.bDoGas;
    aa.dEta = param.dEta;
    aa.dEtaCourant = param.dEtaCourant;
    aa.dEtauDot = param.dEtauDot;
    aa.dDiffCoeff = dDiffCoeff;
    aa.dEtaDiffusion = param.dEtaDiffusion;
    aa.dDelta = param.dDelta;
    aa.dAccFac = 1.0/(a*a*a);
    aa.dCosmoFac = a;
    aa.dhMinOverSoft = 0.0;  /* set to dhMinOverSoft if we implement
			        Gasoline's LowerSoundSpeed. */
    aa.dResolveJeans = param.dResolveJeans/a;
    aa.dFDMDtFac = dFDMDtFac;
}

/// @brief The maximum rung from the reduction of TreePiece::adjust().  When
/// the top rung holds at most nTruncateRung particles it is truncated:
/// iTruncRung is then the new top rung, else -1.
int Main::adjustResult(int iKickRung, CkReductionMsg *msg, int &iTruncRung)
{
    int iCurrMaxRung = ((int64_t *)msg->getData())[0];
    int64_t nMaxRung = ((int64_t *)msg->getData())[1];
    iTruncRung = -1;
    if(nMaxRung <= param.nTruncateRung && iCurrMaxRung > iKickRung) {
	if(verbosity)
	    CkPrintf("n_CurrMaxRung = %ld, iCurrMaxRung = %d: promoting particles\n", nMaxRung, iCurrMaxRung);
	iCurrMaxRung--;
	iTruncRung = iCurrMaxRung;
	}
    // Single stepping: here, not in adjust(), as the fused substeps adjust
    // in closeSubstepFused()
    if(param.bSingleStep)
        treeProxy.SingleStep(iCurrMaxRung, iKickRung, CkCallbackResumeThread());
    return iCurrMaxRung;
}

int Main::adjust(int iKickRung) 
{
    CkReductionMsg *msg;
    AdjustArgs aa;
    adjustArgs(iKickRung, aa);
    double startTime = CkWallTimer();
    
#ifdef COLLISION
    treeProxy.adjust(aa.iKickRung, param.collision.bCollStep, aa.bEpsAccStep,
             aa.bEpsAccH, aa.bGravStep, param.bKepStep, aa.bSphStep,
             aa.dEta, aa.dEtaCourant, aa.dEtauDot,
             aa.dDiffCoeff, aa.dEtaDiffusion, aa.dDelta, aa.dAccFac,
             aa.dCosmoFac, aa.dhMinOverSoft, aa.dResolveJeans, aa.dFDMDtFac,
             aa.bDoGas, CkCallbackResumeThread((void*&)msg));
#else
    treeProxy.adjust(aa.iKickRung, aa.bEpsAccStep, aa.bEpsAccH, aa.bGravStep,
             aa.bSphStep, aa.dEta, aa.dEtaCourant,
             aa.dEtauDot, aa.dDiffCoeff, aa.dEtaDiffusion, aa.dDelta,
             aa.dAccFac, aa.dCosmoFac, aa.dhMinOverSoft, aa.dResolveJeans,
             aa.dFDMDtFac, aa.bDoGas, CkCallbackResumeThread((void*&)msg));
#endif

    int iTruncRung;
    int iCurrMaxRung = adjustResult(iKickRung, msg, iTruncRung);
    if(iTruncRung >= 0)
	treeProxy.truncateRung(iTruncRung, CkCallbackResumeThread());
    if(param.sinks.bDoSinks) {
        int iCurrMaxRungGas = ((int64_t *)msg->getData())[2];
        int iCurrSinkRung = param.sinks.iSinkRung;
        if(iCurrMaxRungGas > iCurrSinkRung)
            iCurrSinkRung = iCurrMaxRungGas;
        treeProxy.SinkStep(iCurrSinkRung, iKickRung, CkCallbackResumeThread());
        }
    delete msg;
    double tAdjust = CkWallTimer() - startTime;
    timings[iKickRung].tAdjust += tAdjust;
    if(verbosity)
        CkPrintf("Adjust took %g seconds.\n", tAdjust);
    return iCurrMaxRung;
    }

/// @brief Rung limiter between SPH neighbours when the initial rungs are
/// set (bDtLimitInit).  The pressure loop's limiter compares with the
/// neighbours' current steps, which are all the big step at the start, so
/// the shells around a short-step region would start on long steps.  Each
/// sweep moves the limit one shell out (two rungs): nMaxRung/2 sweeps.
#ifdef DTADJUST
void Main::limitInitialRungs(int nMaxRung)
{
    int nSweeps = nMaxRung/2;
    if(nSweeps == 0) return;
    double startTime = CkWallTimer();
    buildTree(0);
    DtLimitSmoothParams pLim(TYPE_GAS, 0, param.dDelta);
    for(int i = 0; i < nSweeps; i++)
        treeProxy.startReSmooth(prepareSmoothParams(&pLim), CkCallbackResumeThread());
    treeProxy.finishNodeCache(CkCallbackResumeThread());
    CkPrintf("Initial rung limiter: %d sweeps took %g seconds.\n", nSweeps,
             CkWallTimer() - startTime);
    }
#endif

///
/// @brief Count and print out the number of particles in each
/// timestep bin.
///
/// This routine is for information only.
///
void Main::rungStats() 
{
    CkReductionMsg *msg;
    treeProxy.rungStats(CkCallbackResumeThread((void*&)msg));
    int64_t *nInRung = (int64_t *)msg->getData();
    
    ckout << "Rung distribution: (";
    for(int iRung = 0; iRung <= MAXRUNG; iRung++)
	ckout << " " << nInRung[iRung] << ",";
    ckout << ")" << endl;
    
    delete msg;
    }

///
/// @brief determine number of active particles in the given rung
///
/// Calls TreePiece::countActive() and sets Main::nActiveGrav and
/// Main::nActiveSPH.
///
void Main::countActive(int activeRung, bool bPrint)
{
    CkReductionMsg *msg;
    treeProxy.countActive(activeRung, CkCallbackResumeThread((void*&)msg));
    int64_t *nActive = (int64_t *)msg->getData();
    
    nActiveGrav = nActive[0];
    nActiveSPH = nActive[1];
    
    if(bPrint)
        ckout << "Gravity Active: " << nActive[0]
              << ", Gas Active: " << nActive[1] << endl ;
    
    delete msg;
    }

///
/// @brief Change timesteps of particles experiencing sudden gas
/// forces.
/// @param iRung The rung on which we are calculating forces.
///
/// For gas simulations, find particles who are are in the middle of
/// too large a timestep and adjust their velocities to a smaller
/// timestep.
///
void Main::emergencyAdjust(int iRung)
{
    if(!param.bDtAdjust || iRung == 0) return;
    double startTime = CkWallTimer();
    
    if(verbosity) CkPrintf("Check for Emergency Adjust, Rung: %d\n", iRung);
    double dDelta = RungToDt(param.dDelta, iRung);
    double dDeltaThresh = 0.5*dDelta;
    
    CkReductionMsg *msg;
    treeProxy.emergencyAdjust(iRung, param.dDelta, dDeltaThresh,
                              CkCallbackResumeThread((void*&)msg));
    int *nUnKicked = (int *)msg->getData();
    if(*nUnKicked) {
        CkPrintf("WARNING, %d particles needed emergency rung changes\n",
                 *nUnKicked);
        }
    delete msg;
    timings[iRung].tEmergAdjust += CkWallTimer() - startTime;
    }

/**
 * \brief Change the softening in comoving coordinates
 *
 * When compiled with -DCHANGESOFT, and bPhysicalSoft is set, the
 * (comoving) softening is changed so that it is constant in physical units.
 */
void Main::updateSoft()
{
#ifdef CHANGESOFT
    if (param.bPhysicalSoft) {
	 double dFac = 1./csmTime2Exp(param.csm,dTime);

	 if (param.bSoftMaxMul && dFac > param.dSoftMax) dFac = param.dSoftMax;

	 treeProxy.physicalSoft(param.dSoftMax, dFac, param.bSoftMaxMul,
				CkCallbackResumeThread());
	}
#endif
    }

///
/// @brief Slowly increase mass of a subset of particles.
///
void Main::growMass(double dTime, double dDelta)
{
    if (param.nGrowMass > 0 && dTime > param.dGrowStartT
	&& dTime <= param.dGrowEndT) {
	double dDeltaM = param.dGrowDeltaM*dDelta
			    /(param.dGrowEndT - param.dGrowStartT);
	treeProxy.growMass(param.nGrowMass, dDeltaM, CkCallbackResumeThread());
	}
    }

/*
 * Taken from PKDGRAV msrDumpFrameInit()
 */
int
Main::DumpFrameInit(double dTime, double dStep, int bRestart) {
	if (param.dDumpFrameStep > 0 || param.dDumpFrameTime > 0) {
                if(param.iDirector < 1) {
                    CkError("WARNING: DumpFrame parameters set, but iDirector is %d; DumpFrame is disabled\n", param.iDirector);
                    param.dDumpFrameStep = -1.0;
                    param.dDumpFrameTime = -1.0;
                    return 0;
                }
		bDumpFrame = 1;
		int i;

		df = (DumpFrameContext **) malloc(param.iDirector*sizeof(*df));
		for(i = 0; i < param.iDirector; i++) {
		    df[i] = NULL;
		    auto file_name = make_formatted_string("%s.director%d", param.achOutName, i+1);
			if(i == 0) {
				file_name = std::move(make_formatted_string("%s.director", param.achOutName));
			}
		    char const* achFile = file_name.c_str();
		    dfInitialize( &df[i], param.dSecUnit/SECONDSPERYEAR, 
				  dTime, param.dDumpFrameTime, dStep, 
				  param.dDumpFrameStep, param.dDelta, 
                                  param.iMaxRung, verbosity, const_cast<char*>(achFile),
                                  param.bPeriodic, param.vPeriod);
                    df[i]->duTFac = (param.dConstGamma-1)*param.dMeanMolWeight/param.dGasConst;
		    }
		    
		/* Read in photogenic particle list */
		if (df[0]->bGetPhotogenic) {
		  auto file_name = make_formatted_string("%s.photogenic", param.achOutName);
		  char const* achFile = file_name.c_str();
		  FILE *fp = fopen(achFile, "r" );
          CkMustAssert(!(fp == NULL), "DumpFrame: photogenic specified, but no photogenic file\n");
		  fclose(fp);

                  CkReductionMsg *msg;
                  treeProxy.setTypeFromFile(TYPE_PHOTOGENIC, achFile, CkCallbackResumeThread((void*&)msg));
                  int64_t *nSet = (int64_t *)msg->getData();
                  if (verbosity)
                      ckout << nSet[0] << " iOrder numbers read. " << nSet[1]
                            <<" direct iOrder photogenic particles selected."
                            << endl;
                  delete msg;
                }

		if(!bRestart)
		    DumpFrame(dTime, dStep );
                if(df[0]->dDumpFrameTime > 0) {
                    /* Bring frame count up to correct place for restart. */
                    while(df[0]->dTime + df[0]->dDumpFrameTime
                          < dTime0 + param.dDelta*param.iStartStep) {
                        df[0]->dTime += df[0]->dDumpFrameTime;
                        df[0]->nFrame++;
                        }
                    // initialize the rest of the dumpframes
                    if (param.iDirector > 1) {
                        int j;
                        for(j=0; j < param.iDirector; j++) {
                            df[j]->dStep = df[0]->dStep;
                            df[j]->dDumpFrameTime = df[0]->dDumpFrameTime;
                            df[j]->nFrame = df[0]->nFrame;
                            }
                        }
                    }
                else if(df[0]->dDumpFrameStep > 0) {
                    /* Bring frame count up to correct place for restart. */
                    while(df[0]->dStep + df[0]->dDumpFrameStep < param.iStartStep) {
                        df[0]->dStep += df[0]->dDumpFrameStep;
                        df[0]->nFrame++;
                        }
                    // initialize the rest of the dumpframes
                    if (param.iDirector > 1) {
                        int j;
                        for(j=0; j < param.iDirector; j++) {
                            df[j]->dStep = df[0]->dStep;
                            df[j]->dDumpFrameStep = df[0]->dDumpFrameStep;
                            df[j]->nFrame = df[0]->nFrame;
                            }
                        }
                    }
                return 1;
		}
	else { return 0; }
    }

#include "DumpFrameData.h"

void Main::DumpFrame(double dTime, double dStep)
{
    double dExp;
    int i;

    for(i = 0; i < param.iDirector; i++) {
	if (df[i]->iDimension == DF_3D) {
#ifdef VOXEL
	    assert(0);		// Unimplemented
		/* 3D Voxel Projection */
		struct inDumpVoxel in;
		assert(0);

		dfSetupVoxel( msr->df, dTime, dStep, &in );

		pstDumpVoxel(msr->pst, &in, sizeof(struct inDumpVoxel), NULL, NULL );
		dsec1 = msrTime() - sec;
		
		dfFinishVoxel( msr->df, dTime, dStep, &in );
		
		dsec2 = msrTime() - sec;
		
		printf("DF Dumped Voxel %i at %g (Wallclock: Render %f tot %f secs).\n",
			   df->nFrame-1,dTime,dsec1,dsec2);
#endif
		}
	else {
		/* 2D Projection */
	    struct inDumpFrame in;
		double *com = NULL;
		CkReductionMsg *msgCOM;
		CkReductionMsg *msgCOMbyType;
		
		if (df[i]->bGetCentreOfMass) {
		    treeProxy.getCOM(CkCallbackResumeThread((void*&)msgCOM), 0);
		    com = (double *)msgCOM->getData();
		    }

		if (df[i]->bGetPhotogenic) {
		    int iType = TYPE_PHOTOGENIC;
		    treeProxy.getCOMByType(iType, CkCallbackResumeThread((void*&)msgCOMbyType), 0);
		    com = (double *)msgCOMbyType->getData();
		  }

#if (0)
		if (df[i]->bGetOldestStar) {
		  pstOldestStar(msr->pst, NULL, 0, &com[0], NULL);
		  }
#endif

		dExp = csmTime2Exp(param.csm,dTime);
                in.dMinGasMass = param.stfm->dMinGasMass;
		dfSetupFrame(df[i], dTime, dStep, dExp, com, &in, 0, 0 );

        CkReductionMsg *msgDF;
	dfDataProxy.clearFrame(in, CkCallbackResumeThread());
	treeProxy.DumpFrame(in, CkCallbackResumeThread(), false);
	dfDataProxy.combineFrame(in, CkCallbackResumeThread((void*&)msgDF));
		// N.B. Beginning of message contains the DumpFrame
		// parameters needed for proper merging.
		void *Image = ((char *)msgDF->getData())
		    + sizeof(struct inDumpFrame);

		unsigned char *gray;

		dfFinishFrame(df[i], dTime, dStep, &in, Image, false, &gray);
		
		delete msgDF;

		if (df[i]->bGetCentreOfMass) {
		    delete msgCOM;
		    }
		if (df[i]->bGetPhotogenic) {
		    delete msgCOMbyType;
		    }
		}
	}
    }

/**
 * \brief Coalesce all added and deleted particles and update global
 * quantities.
 */

void Main::addDelParticles()
{
    CkReductionMsg *msg;
    
    if(verbosity)
	CkPrintf("Changing Particle number\n");
	
    treeProxy.colNParts(CkCallbackResumeThread((void*&)msg));
    // an array of one element per treepiece produced by CkReduction::concat
    // @TODO: replace this with a proper scan
    CountSetPart *counts = (CountSetPart *) msg->getData();
    CkAssert(msg->getSize() == numTreePieces*sizeof(*counts));

    int iPiece;
    /// This is large, but no larger than the counts message
    NewMaxOrder *nMaxOrders = new NewMaxOrder[numTreePieces];
    for(iPiece = 0; iPiece < numTreePieces; iPiece++) {
	nMaxOrders[counts[iPiece].index].nMaxOrderGas = nMaxOrderGas+1;
	nMaxOrders[counts[iPiece].index].nMaxOrderDark = nMaxOrderDark+1;
	nMaxOrders[counts[iPiece].index].nMaxOrder = nMaxOrder+1;

	nMaxOrderGas += counts[iPiece].nAddGas;
	nMaxOrderDark += counts[iPiece].nAddDark;

	nMaxOrder += counts[iPiece].nAddDark;
	nMaxOrder += counts[iPiece].nAddStar;
	nTotalSPH += counts[iPiece].nAddGas - counts[iPiece].nDelGas;
	nTotalDark += counts[iPiece].nAddDark - counts[iPiece].nDelDark;
	nTotalStar += counts[iPiece].nAddStar - counts[iPiece].nDelStar;
	}
    delete msg;
    treeProxy.newOrder(nMaxOrders, numTreePieces, param.feedback->sn.bUseStoch, CkCallbackResumeThread());
    delete[] nMaxOrders;

    nTotalParticles = nTotalSPH + nTotalDark + nTotalStar;
    if (verbosity)
	CkPrintf("New numbers of particles: %ld gas %ld dark %ld star\n",
		 nTotalSPH, nTotalDark, nTotalStar);
    treeProxy.setNParts(nTotalSPH, nTotalDark, nTotalStar,
			CkCallbackResumeThread());
    }

/**
 * Diagnostic function to summmarize memory usage across all
 * processors
 */
void Main::memoryStats() 
{
    CkReductionMsg *msg;
    dMProxy.memoryStats(CkCallbackResumeThread((void*&)msg));
    // simple maximum for now.
    int *memMax = (int *)msg->getData();
    CkPrintf("Maximum memory: %d MB\n", *memMax);
    delete msg;
    }

/**
 * Diagnostic function to summmarize cache memory usage across all
 * processors
 */
void Main::memoryStatsCache() 
{
    CkReductionMsg *msg;
    treeProxy.memCacheStats(CkCallbackResumeThread((void*&)msg));
    // simple maximum for now.
    int *memMax = (int *)msg->getData();
    CkPrintf("Maximum memory with cache: %d MB, after: %d MB\n", memMax[0],
	     memMax[1]);
    CkPrintf("Maximum cache entries: node: %d , particle: %d\n", memMax[2],
	     memMax[3]);
    delete msg;
    }

void registerStatistics() {
#if COSMO_STATS > 0
  // initproc runs on every PE of a process, but the reducer table is
  // process-wide and unlocked: register once per process, as
  // registerReductions() does, or the PEs race and each process ends up
  // with a different reducer index (a crash in the first reduction on
  // SMP builds).
  if (CkMyRank() == 0) {
    CkCacheStatistics::sum = CkReduction::addReducer(CkCacheStatistics::sumFn);
    TreePieceStatistics::sum = CkReduction::addReducer(TreePieceStatistics::sumFn);
  }
#endif
#ifdef HPM_COUNTER
  hpmInit(1,"ChaNGa");
#endif
}

void Main::pup(PUP::er& p) 
{
    CBase_Main::pup(p);
    p | basefilename;
    p | nTotalParticles;
    p | nTotalSPH;
    p | nTotalDark;
    p | nTotalStar;
    p | nSink;
    p | nMaxOrderGas;
    p | nMaxOrderDark;
    p | nMaxOrder;
    p | theta;
    p | dTime;
    p | dTime0;
    p | dEcosmo;
    p | dUOld;
    p | dWexpOld;
    p | dTimeOld;
#ifdef MHD
    // the flux correction's target (bMHDFluxCorrect)
    p | vFluxTarget0.x;
    p | vFluxTarget0.y;
    p | vFluxTarget0.z;
    p | dFluxTargetTime0;
    p | bFluxTargetSet;
#endif
    p | param;
    p | vdOutTime;
    p | iOut;
    p | bDumpFrame;
    p | bChkFirst;
    p | killAt;
    }


void Main::liveVizImagePrep(liveVizRequestMsg *msg) 
{
  double dExp;

  struct inDumpFrame in;
  double *com = NULL;
  CkReductionMsg *msgCOM;
  CkReductionMsg *msgCOMbyType;
  struct DumpFrameContext df_temp;

  // only do the first Director 

  df_temp = *df[0];  

  if (df_temp.bGetCentreOfMass) {
      treeProxy.getCOM(CkCallbackResumeThread((void*&)msgCOM), 1);
      com = (double *)msgCOM->getData();
      }

  if (df_temp.bGetPhotogenic) {
      int iType = TYPE_PHOTOGENIC;
      treeProxy.getCOMByType(iType,
			     CkCallbackResumeThread((void*&)msgCOMbyType), 1);
      com = (double *)msgCOMbyType->getData();
      }

#if (0)
    if (df_temp.bGetOldestStar) {
 	 pstOldestStar(msr->pst, NULL, 0, &com[0], NULL);
    }
#endif

  dExp = csmTime2Exp(param.csm,dTime);
  dfSetupFrame(&df_temp, dTime, 0.0, dExp, com, &in, 
		     msg->req.wid, msg->req.ht );
  CkCallback cb(CkCallback::ignore);
  treeProxy.DumpFrame(in, cb, true);

  if (df_temp.bGetCentreOfMass)
      delete msgCOM;
  if (df_temp.bGetPhotogenic)
      delete msgCOMbyType;
  
}

#ifdef SELECTIVE_TRACING
void Main::turnProjectionsOn(int activeRung){
  CkAssert(!projectionsOn);
  if(numMaxTrace <= 0) return;
  if(traceState == TraceNormal){
    if(activeRung != monitorRung){
    }
    else if(traceIteration < numTraceIterations){
      if(monitorStart == 0){
        prjgrp.on(CkCallbackResumeThread());
        projectionsOn = true;
        traceIteration++;
        numMaxTrace--;
      }
      else{
        monitorStart--;
      }
    }
    else{
      traceState = TraceSkip;
      traceIteration = 1;
    }
  }
  else if(traceState == TraceSkip){
    if(activeRung != monitorRung){
    }
    else if(traceIteration < numSkipIterations){
      traceIteration++;
    }
    else{
      traceState = TraceNormal;
      if(monitorStart == 0){
        prjgrp.on(CkCallbackResumeThread());
        projectionsOn = true;
        traceIteration = 1;
        numMaxTrace--;
      }
      else{
        monitorStart--;
      }
    }
  }
}


void Main::turnProjectionsOff(){
  if(projectionsOn){
    prjgrp.off(CkCallbackResumeThread());
    projectionsOn = false;
  }
}
#endif

const char *typeString(NodeType type);

void GenericTreeNode::getGraphViz(std::ostream &out){
#ifdef BIGKEYS
  uint64_t lower = getKey();
  uint64_t upper = getKey() >> 64;
  out << upper << lower
    << "[label=\"" << upper << lower
#else    
  out << getKey()
    << "[label=\"" << getKey()
#endif
    << " " 
    << typeString(getType())
    << "\\n"
    << moments.totalMass << " "
    << "(" << moments.cm.x << ","
    << moments.cm.y << ","
    << moments.cm.z << ")"
    << "\"];"
    << std::endl;

  if(getType() == Boundary){
    for(int i = 0; i < numChildren(); i++){
      GenericTreeNode *child = getChildren(i);
#ifdef BIGKEYS
      uint64_t ch_lower = getKey();
      uint64_t ch_upper = getKey() >> 64;
      out << upper << lower << "->" << ch_upper << ch_lower << ";" << std::endl;
#else
      out << getKey() << "->" << child->getKey() << ";" << std::endl;
#endif
    }
  }
}

void printTreeGraphVizRecursive(GenericTreeNode *node, ostream &out){
  node->getGraphViz(out);
  out << endl;
  if(node->getType() == Boundary){
    for(int i = 0; i < node->numChildren(); i++){
      printTreeGraphVizRecursive(node->getChildren(i),out);
    }
  }
}

/// @brief Print a visualization of a tree.
void printTreeGraphViz(GenericTreeNode *node, ostream &out, const string &name){
  out << "digraph " << name << " {" << endl;
  printTreeGraphVizRecursive(node,out);
  out << "}" << endl;
}


#include "Writer.h"

#include "ParallelGravity.def.h"

/*
#define CK_TEMPLATES_ONLY
#include "CacheManager.def.h"
#undef CK_TEMPLATES_ONLY
#include "CacheManager.def.h"
*/
