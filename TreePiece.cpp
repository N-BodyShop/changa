/** @file TreePiece.cpp
 */

#include <cstdio>
#include <algorithm>
#include <fstream>
#include <assert.h>
#include <float.h>
// jetley
#include "limits.h"

#include "ParallelGravity.h"
#include "DataManager.h"
#include "Reductions.h"
#include <set>
#include "MHDVariable.h"
// jetley
#include "MultistepLB.h"
#include "MultistepLB_SFC.h"
#include "MultistepLB_notopo.h"
#include "MultistepNodeLB_notopo.h"
#include "Orb3dLB.h"
#include "Orb3dLB_notopo.h"
#include "HierarchOrbLB.h"
// jetley - refactoring
//#include "codes.h"
#include "Opt.h"
#include "Compute.h"
#include "TreeWalk.h"
//#include "State.h"

#include "Space.h"
#include "gravity.h"
#include "smooth.h"

#include "PETreeMerger.h"
#include "IntraNodeLBManager.h"
#include "CkLoopAPI.h"
#include "formatted_string.h"

#if !CMK_LB_USER_DATA
#error "Please recompile charm with --enable-lbuserdata"
#endif

#ifdef CUDA
#include "PEList.h"
#endif

using namespace std;
using namespace SFC;
using namespace TreeStuff;
using namespace TypeHandling;

int TreeStuff::maxBucketSize;

CkpvExtern(int, _lb_obj_index);

//forward declaration
string getColor(GenericTreeNode*);

const char *typeString(NodeType type);

/**
 * @brief glassDamping applies a damping force to a particle's velocity.
 * 
 * This can be useful for generating glasses.  It is mean to model a damping
 * term vdot = -damping * v
 * @param v Particle velocity (v or vPred), a Vector3D
 * @param dDelta Time step to apply damping over
 * @param damping Inverse timescale of the damping
 */
inline void glassDamping(Vector3D<cosmoType> &v, double dDelta, double damping) {
#ifdef DAMPING
    v *= exp(-dDelta * damping);
#endif
}

/*
 * set periodic information in all the TreePieces
 */
void TreePiece::setPeriodic(int nRepsPar, // Number of replicas in
					  // each direction
			    Vector3D<cosmoType> fPeriodPar, // Size of periodic box
			    int bEwaldPar,     // Use Ewald summation
			    double fEwCutPar,  // Cutoff on real summation
			    double dEwhCutPar, // Cutoff on Fourier summation
			    int bPeriodPar,    // Periodic boundaries
			    int bComovePar,    // Comoving coordinates
			    double dRhoFacPar  // Background density
			    )
{
    nReplicas = nRepsPar;
    fPeriod = fPeriodPar;
    bEwald = bEwaldPar;
    fEwCut  = fEwCutPar;
    dEwhCut = dEwhCutPar;
    bPeriodic = bPeriodPar;
    bComove = bComovePar;
    dRhoFac = dRhoFacPar;
}

// Scale velocities (needed to convert to canonical momenta for
// comoving coordinates.
void TreePiece::velScale(double dScale, const CkCallback& cb)
{
    for(unsigned int i = 0; i < myNumParticles; ++i) 
	{
	    myParticles[i+1].velocity *= dScale;
	    if(TYPETest(&myParticles[i+1], TYPE_GAS)
#ifdef COLLISION
	       || TYPETest(&myParticles[i+1], TYPE_DARK)
#endif
	        ) {
	        myParticles[i+1].vPred() *= dScale;
	        }
	    }
    contribute(cb);
    }

#if !defined(BIGKEYS) && !defined(PEANO)
/// Spread the low 21 bits of x so that bit k lands on bit 3k.
static inline SFC::Key spreadKeyBits(SFC::Key x) {
    x &= 0x1fffffULL;
    x = (x | x << 32) & 0x1f00000000ffffULL;
    x = (x | x << 16) & 0x1f0000ff0000ffULL;
    x = (x | x << 8) & 0x100f00f00f00f00fULL;
    x = (x | x << 4) & 0x10c30c30c30c30c3ULL;
    x = (x | x << 2) & 0x1249249249249249ULL;
    return x;
}

/// The key of SFC::generateKey() (Morton order, 21 bits per axis), with the
/// bits interleaved by shifts and masks instead of a loop over the bits.
static inline SFC::Key particleKey(const Vector3D<float>& v,
                                   const OrientedBox<float>& box) {
    Vector3D<float> d = (v - box.lesser_corner)
        / (box.greater_corner - box.lesser_corner);
    unsigned int ix = (unsigned int)(d.x*(1<<21) - d.x);
    unsigned int iy = (unsigned int)(d.y*(1<<21) - d.y);
    unsigned int iz = (unsigned int)(d.z*(1<<21) - d.z);
    return (spreadKeyBits(ix) << 2) | (spreadKeyBits(iy) << 1)
        | spreadKeyBits(iz);
}
#else
static inline SFC::Key particleKey(const Vector3D<cosmoType>& v,
                                   const OrientedBox<float>& box) {
    return generateKey(v, box);
}
#endif

/// Sort myParticles[1..myNumParticles] by key.  Sorts (key, index) pairs
/// and moves each particle out of place once: after a drift few are.  With
/// distinct keys the order is the one sorting the particles gives; with
/// equal keys the particles are sorted as such, so it stays that order.
void TreePiece::sortParticlesByKey() {
    const int n = myNumParticles;
    std::vector<std::pair<SFC::Key, int> > ki(n);
    for(int i = 0; i < n; ++i)
        ki[i] = std::make_pair(myParticles[i+1].key, i+1);
    std::sort(ki.begin(), ki.end());
    for(int i = 1; i < n; ++i)
        if(ki[i].first == ki[i-1].first) {
            std::sort(&myParticles[1], &myParticles[n+1]);
            return;
        }
    // src[j]: index of the particle that goes to j; j once it is there
    std::vector<int> src(n+1);
    for(int i = 0; i < n; ++i)
        src[i+1] = ki[i].second;
    for(int t = 1; t <= n; ++t) {
        if(src[t] == t)
            continue;
        GravityParticle tmp = myParticles[t];
        int j = t;
        while(src[j] != t) {
            const int k = src[j];
            myParticles[j] = myParticles[k];
            src[j] = j;
            j = k;
        }
        myParticles[j] = tmp;
        src[j] = j;
    }
}

/// After the bounding box has been found, we can assign keys to the particles
void TreePiece::assignKeys(CkReductionMsg* m) {
	if(m->getSize() != sizeof(OrientedBox<float>)) {
		ckerr << thisIndex << ": TreePiece: Fatal: Wrong size reduction message received!" << endl;
		CkAssert(0);
		callback.send(0);
		delete m;
		return;
	}

	boundingBox = *static_cast<OrientedBox<float> *>(m->getData());
	delete m;
	if(thisIndex == 0 && verbosity > 1)
		ckout << "TreePiece: Bounding box originally: "
		     << boundingBox << endl;
	//give particles keys, using bounding box to scale
	if((domainDecomposition!=ORB_dec)
            && (domainDecomposition!=ORB_space_dec)){
	      // get longest axis
	      Vector3D<float> bsize = boundingBox.size();
	      float max = (bsize.x > bsize.y) ? bsize.x : bsize.y;
	      max = (max > bsize.z) ? max : bsize.z;
	      //
	      // Make the bounding box cubical.
	      //
	      Vector3D<float> bcenter = boundingBox.center();
              // The magic number below is approximately 2^(-19)
              const float fEps = 1.0 + 1.91e-2;  // slop to ensure keys fall
                                                 // between 0 and 1.
	      bsize = Vector3D<float>(fEps*0.5*max);
	      boundingBox = OrientedBox<float>(bcenter-bsize, bcenter+bsize);
	      if(thisIndex == 0 && verbosity > 1)
		      ckout << "TreePiece: Bounding box now: "
			   << boundingBox << endl;

              if(myNumParticles > 0) {
                  myParticles[0].key = firstPossibleKey;
                  myParticles[myNumParticles+1].key = lastPossibleKey;
                  // After a small drift the particles are mostly still in
                  // key order: note while assigning whether they are.
                  bool bSorted = true;
                  SFC::Key prevKey = 0;
                  for(unsigned int i = 1; i <= myNumParticles; ++i) {
                    const SFC::Key k = particleKey(myParticles[i].position,
                                                   boundingBox);
                    myParticles[i].key = k;
                    if(i > 1 && k < prevKey) bSorted = false;
                    prevKey = k;
                  }
                  if(!bSorted)
                      sortParticlesByKey();
              }
	}

#if COSMO_DEBUG > 1
  auto file_name = make_formatted_string("tree.%d.%d.before",thisIndex,iterationNo);
  char const* fout = file_name.c_str();
  ofstream ofs(fout);
  for (int i=1; i<=myNumParticles; ++i)
    ofs << keyBits(myParticles[i].key,KeyBits) << " " << myParticles[i].position[0] << " "
        << myParticles[i].position[1] << " " << myParticles[i].position[2] << endl;
  ofs.close();
#endif

	if(verbosity >= 5)
		cout << thisIndex << ": TreePiece: Assigned keys to all my particles" << endl;

  contribute(callback);

}



/// @brief assignKeys() for a bounding box that a drift with deferred keys
/// (driftAll() buildTree 2) reduced to Main.  In a periodic box that drift
/// also deferred the wrap (DriftArgs::bDeferWrap): wrapDeferred() first.
void TreePiece::assignKeysBox(const OrientedBox<float> &box,
                              const CkCallback &cb) {
  callback = cb;
  if(bPeriodic)
    wrapDeferred();
  assignKeys(CkReductionMsg::buildNew(sizeof(OrientedBox<float>), &box));
}

/// @brief The wrap that a drift deferred (DriftArgs::bDeferWrap): every
/// particle into the periodic box.  The drift has grown the bounding box
/// with the wrapped positions.
void TreePiece::wrapDeferred()
{
  for(unsigned int i = 1; i <= myNumParticles; ++i)
    wrapIntoBox(myParticles[i].position);
}

/// @brief This substep keeps the keys, order and pieces of the particles
/// (Main::keepKeys()): save the load of the phase that ended, as
/// unshuffleParticlesWoDD() does before a re-sort.
void TreePiece::keepKeysNoSort(const CkCallback &cb) {
  bKeysKept = true;
  if (dm == NULL)
    dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
  populateSavedPhaseData(iPrevRungLB, getObjTime(), nPrevActiveParts);
  contribute(cb);
}

/**************ORB Decomposition***************/

/// Three comparison routines used in sort and upper_bound
/// to order particles in each of three dimensions, respectively
bool comp_dim0(GravityParticle p1, GravityParticle p2) {
    return p1.position[0] < p2.position[0];
}
bool comp_dim1(GravityParticle p1, GravityParticle p2) {
    return p1.position[1] < p2.position[1];
}
bool comp_dim2(GravityParticle p1, GravityParticle p2) {
    return p1.position[2] < p2.position[2];
}

///Initialize stuff before doing ORB decomposition
void TreePiece::initORBPieces(const CkCallback& cb){

  OrientedBox<float> box = boundingBox;
  orbBoundaries.clear();
  orbBoundaries.push_back(myParticles+1);
  orbBoundaries.push_back(myParticles+myNumParticles+1);
  firstTime=true;

  phase=0;

  //Initialize function pointers
  compFuncPtr[0]= &comp_dim0;
  compFuncPtr[1]= &comp_dim1;
  compFuncPtr[2]= &comp_dim2;

	myBinCountsORB.clear();
	myBinCountsORB.push_back(myNumParticles);

  //Find out how many levels will be there before we go into the tree owned
  //completely by the TreePiece
  chunkRootLevel=0;
  unsigned int tmp = numTreePieces;
  while(tmp){
    tmp >>= 1;
    chunkRootLevel++;
  }
  chunkRootLevel--;

  boxes = new OrientedBox<float>[chunkRootLevel+1];
  splitDims = new char[chunkRootLevel+1];

  boxes[0] = boundingBox;

  contribute(sizeof(OrientedBox<float>), &box, boxReduction, cb);
}

/// Allocate memory for sorted particles.
/// @param cb callback after everything is sorted.
/// @param cback callback to perform now.
void TreePiece::initBeforeORBSend(unsigned int myCount,
				  unsigned int myCountGas,
				  unsigned int myCountStar,
				  const CkCallback& cb,
				  const CkCallback& cback){

  callback = cb;
  CkCallback nextCallback = cback;
  if(numTreePieces == 1) {
      myCount = myNumParticles;
      myCountGas = myNumSPH;
      myCountStar = myNumStar;
      }
  myExpectedCount = myCount;
  myExpectedCountSPH = myCountGas;
  myExpectedCountStar = myCountStar;

  mySortedParticles.clear();
  mySortedParticles.reserve(myExpectedCount);
  mySortedParticlesSPH.clear();
  mySortedParticlesSPH.reserve(myExpectedCountSPH);
  mySortedParticlesStar.clear();
  mySortedParticlesStar.reserve(myExpectedCountStar);

  contribute(nextCallback);
}

void TreePiece::sendORBParticles(){

  std::list<GravityParticle *>::iterator iter;
  std::list<GravityParticle *>::iterator iter2;

  int i=0;
  int nCounts = myBinCountsORB.size()/3; // Gas counts are in second
					 // half and star counts are
					 // in third half
  
  for(iter=orbBoundaries.begin();iter!=orbBoundaries.end();iter++,i++){
	iter2=iter;
	iter2++;
	if(iter2==orbBoundaries.end())
		break;
	if(myBinCountsORB[i]>0) {
	    extraSPHData *pGasOut = NULL;
	    if(myBinCountsORB[nCounts+i] > 0) {
		pGasOut = new extraSPHData[myBinCountsORB[nCounts+i]];
		if (verbosity>=3)
		  CkPrintf("me:%d to:%d nPart :%ld, nGas:%d\n", thisIndex, i,
			   *iter2 - *iter, myBinCountsORB[nCounts+i]);
		int iGasOut = 0;
		for(GravityParticle *pPart = *iter; pPart < *iter2; pPart++) {
		    if(TYPETest(pPart, TYPE_GAS)) {
			pGasOut[iGasOut] = *(extraSPHData *)pPart->extraData;
			iGasOut++;
			}
		    }
		}
	    extraStarData *pStarOut = NULL;
	    if(myBinCountsORB[2*nCounts+i] > 0) {
		pStarOut = new extraStarData[myBinCountsORB[2*nCounts+i]];
		int iStarOut = 0;
		for(GravityParticle *pPart = *iter; pPart < *iter2; pPart++) {
		    if(pPart->isStar()) {
			pStarOut[iStarOut] = *(extraStarData *)pPart->extraData;
			iStarOut++;
			}
		    }
		}
	
	    if(i==thisIndex){
		acceptORBParticles(*iter,myBinCountsORB[i], pGasOut,
				   myBinCountsORB[nCounts+i], pStarOut,
				   myBinCountsORB[2*nCounts+i]);
		}
	    else{
		pieces[i].acceptORBParticles(*iter,myBinCountsORB[i], pGasOut,
					     myBinCountsORB[nCounts+i],
					     pStarOut,
					     myBinCountsORB[2*nCounts+i]);
		}
	    if(pGasOut != NULL)
		delete[] pGasOut;
	    if(pStarOut != NULL)
		delete[] pStarOut;
	    }
      }

  if(myExpectedCount > (int) myNumParticles){
    delete [] myParticles;
    nStore = (int)((myExpectedCount + 2)*(1.0 + dExtraStore));
    myParticles = new GravityParticle[nStore];
  }
  myNumParticles = myExpectedCount;

  if(myExpectedCountSPH > (int) myNumSPH){
    if(nStoreSPH > 0) delete [] mySPHParticles;
    nStoreSPH = (int)(myExpectedCountSPH*(1.0 + dExtraStore));
    mySPHParticles = new extraSPHData[nStoreSPH];
  }
  myNumSPH = myExpectedCountSPH;

  if(myExpectedCountStar > (int) myNumStar){
    delete [] myStarParticles;
    allocateStars();
  }
  myNumStar = myExpectedCountStar;

  if(myExpectedCount == 0) // No particles.  Make sure transfer is
			   // complete
      acceptORBParticles(NULL, 0, NULL, 0, NULL, 0);
}

/// Accept particles from other TreePieces once the sorting has finished
void TreePiece::acceptORBParticles(const GravityParticle* particles,
				   const int n,
				   const extraSPHData *pGas,
				   const int nGasIn,
				   const extraStarData *pStar,
				   const int nStarIn) {

  copy(particles, particles + n, back_inserter(mySortedParticles));
  copy(pGas, pGas + nGasIn, back_inserter(mySortedParticlesSPH));
  copy(pStar, pStar + nStarIn, back_inserter(mySortedParticlesStar));

  if(myExpectedCount == mySortedParticles.size()) {
      //I've got all my particles
    //Assigning keys to particles
    for(int i=0;i<myExpectedCount;i++){
      mySortedParticles[i].key = thisIndex;
    }
    copy(mySortedParticles.begin(), mySortedParticles.end(), &myParticles[1]);
    copy(mySortedParticlesSPH.begin(), mySortedParticlesSPH.end(),
	 &mySPHParticles[0]);
    copy(mySortedParticlesStar.begin(), mySortedParticlesStar.end(),
	 &myStarParticles[0]);
    // assign gas and star data pointers
    int iGas = 0;
    int iStar = 0;
    for(int i=0;i<myExpectedCount;i++){
	if(myParticles[i+1].isGas()) {
	    myParticles[i+1].extraData
		= (extraSPHData *)&mySPHParticles[iGas];
	    iGas++;
	    }
	else if(myParticles[i+1].isStar()) {
	    myParticles[i+1].extraData
		= (extraStarData *)&myStarParticles[iStar];
	    iStar++;
	    }
	else
	    myParticles[i+1].extraData = NULL;
	}
	  //signify completion with a reduction
    if(verbosity>1)
      ckout << thisIndex <<" contributing to accept particles"<<endl;
    deleteTree();
    contribute(callback);
    }
}

/// @brief Determine my boundaries at the end of ORB decomposition
void TreePiece::finalizeBoundaries(ORBSplittersMsg *splittersMsg){

  CkCallback cback = splittersMsg->cb;

  std::list<GravityParticle *>::iterator iter;
  std::list<GravityParticle *>::iterator iter2;

  iter = orbBoundaries.begin();
  iter2 = orbBoundaries.begin();
  iter2++;

  phase++;

  int index = thisIndex >> (chunkRootLevel-phase+1);

  Key lastBit;
  lastBit = thisIndex >> (chunkRootLevel-phase);
  lastBit = lastBit & 0x1;

  boxes[phase] = boxes[phase-1];
  if(lastBit){
    boxes[phase].lesser_corner[splittersMsg->dim[index]] = splittersMsg->pos[index];
  }
  else{
    boxes[phase].greater_corner[splittersMsg->dim[index]] = splittersMsg->pos[index];
  }

  splitDims[phase-1]=splittersMsg->dim[index];

  for(int i=0;i<splittersMsg->length;i++){

    int dimen=(int)splittersMsg->dim[i];
	  //Current location of the division is stored in a variable
    //Evaluate the number of particles in each division

    GravityParticle dummy;
    Vector3D<double> divide(0.0,0.0,0.0);
    divide[dimen] = splittersMsg->pos[i];
    dummy.position = divide;
    GravityParticle* divEnd = upper_bound(*iter,*iter2,dummy,compFuncPtr[dimen]);

    orbBoundaries.insert(iter2,divEnd);
    iter = iter2;
    iter2++;
	}

  firstTime = true;

  // First part is total particles, second part is gas counts, third
  // part is star counts
  myBinCountsORB.assign(6*splittersMsg->length,0);
  copy(tempBinCounts.begin(),tempBinCounts.end(),myBinCountsORB.begin());

  delete splittersMsg;
  contribute(cback);
}

/// @brief Evaluate particle counts for ORB decomposition
/// @param m A message containing splitting dimensions and splits, and
///          the callback to contribute
/// Counts the particles of this treepiece on each side of the
/// splits.  These counts are summed in a contribution to the
/// specified callback.
///
void TreePiece::evaluateParticleCounts(ORBSplittersMsg *splittersMsg)
{

  CkCallback& cback = splittersMsg->cb;

  // For each split, BinCounts has total lower, total higher.
  // The second half of the array has the counts for gas particles.
  // The third half of the array has the counts for star particles.
  tempBinCounts.assign(6*splittersMsg->length,0);

  std::list<GravityParticle *>::iterator iter;
  std::list<GravityParticle *>::iterator iter2;

  iter = orbBoundaries.begin();
  iter2 = orbBoundaries.begin();
  iter2++;

  for(int i=0;i<splittersMsg->length;i++){

    int dimen = (int)splittersMsg->dim[i];
    if(firstTime){
      sort(*iter,*iter2,compFuncPtr[dimen]);
    }
    //Evaluate the number of particles in each division

    GravityParticle dummy;
    GravityParticle* divStart = *iter;
    Vector3D<double> divide(0.0,0.0,0.0);
    divide[dimen] = splittersMsg->pos[i];
    dummy.position = divide;
    GravityParticle* divEnd = upper_bound(*iter,*iter2,dummy,compFuncPtr[dimen]);
    tempBinCounts[2*i] = divEnd - divStart;
    tempBinCounts[2*i + 1] = myBinCountsORB[i] - (divEnd - divStart);
    int nGasLow = 0;
    int nGasHigh = 0;
    int nStarLow = 0;
    int nStarHigh = 0;
    for(GravityParticle *pPart = divStart; pPart < divEnd; pPart++) {
	// Count gas
	if(TYPETest(pPart, TYPE_GAS))
	    nGasLow++;
	// Count stars
	if(TYPETest(pPart, TYPE_STAR))
	    nStarLow++;
	}
    for(GravityParticle *pPart = divEnd; pPart < *iter2; pPart++) {
	// Count gas
	if(TYPETest(pPart, TYPE_GAS))
	    nGasHigh++;
	// Count stars
	if(TYPETest(pPart, TYPE_STAR))
	    nStarHigh++;
	}
    tempBinCounts[2*splittersMsg->length + 2*i] = nGasLow;
    tempBinCounts[2*splittersMsg->length + 2*i + 1] = nGasHigh;
    tempBinCounts[4*splittersMsg->length + 2*i] = nStarLow;
    tempBinCounts[4*splittersMsg->length + 2*i + 1] = nStarHigh;
    iter++; iter2++;
    }

  if(firstTime)
    firstTime=false;
  contribute(6*splittersMsg->length*sizeof(int), &(*tempBinCounts.begin()), CkReduction::sum_int, cback);
  delete splittersMsg;
}

#ifdef REDUCTION_HELPER
void ReductionHelper::evaluateBoundaries(SFC::Key* keys, const int n, int skipEvery, int maxRung, const CkCallback& cb){
  splitters.assign(keys, keys + n);
  if(localTreePieces.presentTreePieces.size() == 0){
    int numBins = skipEvery ? n - (n-1)/(skipEvery+1) - 1 : n - 1;
    if(bWorkDD && domainDecomposition == Oct_dec)
      numBins *= 2;     // the bin weights follow the counts
    int64_t *dummy = new int64_t[numBins];
    for(int i = 0; i < numBins; i++) dummy[i] = 0;
    contribute(sizeof(int64_t)*numBins, dummy, CkReduction::sum_long, cb);
    delete [] dummy;
    return;
  }

  for(int i = 0; i < localTreePieces.presentTreePieces.size(); i++){
    localTreePieces.presentTreePieces[i]->evaluateBoundaries(keys, n, skipEvery, maxRung, cb);
  }
}

void ReductionHelper::evaluateBoundaries(const CkBitVector &binsToSplit, const CkCallback& cb) {
  std::vector<SFC::Key> newSplitters;
  SFC::Key leftBound, rightBound;

  newSplitters.reserve(splitters.size() * 4);
  newSplitters.push_back(SFC::firstPossibleKey);
  for (int i = 0; i < binsToSplit.Length(); i++) {

    if (binsToSplit.Test(i) == true) {
      leftBound = splitters[i];
      rightBound = splitters[i + 1];
      if (newSplitters.back() != (rightBound | 7L) ) {
        if (newSplitters.back() != (leftBound | 7L)) {
          newSplitters.push_back(leftBound | 7L);
        }
        newSplitters.push_back((leftBound / 4 * 3 + rightBound / 4) | 7L);
        newSplitters.push_back((leftBound / 2 + rightBound / 2) | 7L);
        newSplitters.push_back((leftBound / 4 + rightBound / 4 * 3) | 7L);
        newSplitters.push_back(rightBound | 7L);
      }

    }
  }
  if (newSplitters.back() != lastPossibleKey) {
    newSplitters.push_back(lastPossibleKey);
  }
  evaluateBoundaries(&newSplitters[0], newSplitters.size(), 0, MAXRUNG, cb);
}

#endif

/// Determine my part of the sorting histograms by counting the number
/// of my particles in each bin.
/// This routine assumes the particles in key order.
/// The parameter skipEvery means that every "skipEvery" bins counted, one
/// must be skipped.  When skipEvery is set, the keys are in groups of
/// "skipEvery" size, and only splits within each group need to be
/// evaluated.  Hence the counts between the end of one group, and the
/// start of the next group are not evaluated.  This feature is used
/// by the Oct decomposition.
/// With bWorkDD the Oct decomposition also gets the work weight of each
/// bin (computeDDWeights()), after the counts: 2*numBins values.  The
/// first evaluation of a decomposition (skipEvery 0) computes the weights.
void TreePiece::evaluateBoundaries(SFC::Key* keys, const int n, int skipEvery, int maxRung, const CkCallback& cb){
#ifdef COSMO_EVENT
  double startTimer = CmiWallTimer();
#endif

  int numBins = skipEvery ? n - (n-1)/(skipEvery+1) - 1 : n - 1;
  const bool bWeights = bWorkDD && domainDecomposition == Oct_dec;
  const int numOut = bWeights ? 2*numBins : numBins;
  if(bWeights && skipEvery == 0)
    computeDDWeights(maxRung);

  //this array will contain the number of particles I own in each bin
  int64_t *myCounts;

#ifdef REDUCTION_HELPER
  // Count straight into the PE-wide sum: this piece touches only the bins
  // of its own key range, not all numBins.
  ReductionHelper *helper = reductionHelperProxy.ckLocalBranch();
  myCounts = helper->binCountsFor(numOut);
#else
  //myBinCounts.assign(numBins, 0);
  myBinCounts.resize(numOut);
  myCounts = myBinCounts.getVec();
  memset(myCounts, 0, numOut*sizeof(int64_t));
#endif
  int64_t *myWeights = bWeights ? myCounts + numBins : NULL;

  if (myNumParticles > 0) {
    Key* endKeys = keys+n;
    GravityParticle *binBegin = &myParticles[1];
    GravityParticle *binEnd;
    GravityParticle dummy;
    GravityParticle *interpolatedBound;
    GravityParticle *refinedLowerBound;
    GravityParticle *refinedUpperBound;
    //int binIter = 0;
    //vector<int>::iterator binIter = myBinCounts.begin();
    //vector<Key>::iterator keyIter = dm->boundaryKeys.begin();
    Key* keyIter = lower_bound(keys, keys+n, binBegin->key);
    int binIter = skipEvery ? (keyIter-keys) - (keyIter-keys-1) / (skipEvery+1) - 1: keyIter - keys - 1;
    int skip = skipEvery ? skipEvery - (keyIter-keys-1) % (skipEvery+1) : -1;
    if (binIter == -1) {
      dummy.key = keys[0];
      binBegin = upper_bound(binBegin, &myParticles[myNumParticles+1], dummy);
      keyIter++;
      binIter++;
      skip = skipEvery ? skipEvery : -1;
    }

    for( ; keyIter != endKeys; ++keyIter) {
      dummy.key = *keyIter;
      if (domainDecomposition == SFC_dec ||
          domainDecomposition == SFC_peano_dec ||
          domainDecomposition == SFC_peano_dec_3D ||
          domainDecomposition == SFC_peano_dec_2D) {
        // try to guess a better upper bound
        ptrdiff_t remainingParticles = &myParticles[myNumParticles + 1] - binBegin;
        ptrdiff_t remainingBins = endKeys - keyIter;
        ptrdiff_t interpolationInterval = remainingParticles / remainingBins;
        ptrdiff_t scaledInterval =
          (ptrdiff_t) ( (double) interpolationInterval * 1.5);
        if (remainingParticles > scaledInterval) {
        interpolatedBound = binBegin + scaledInterval;
      }
        else {
        interpolatedBound = binBegin + interpolationInterval;
      }

        if (interpolatedBound->key <= dummy.key) {
        refinedLowerBound = interpolatedBound;
        refinedUpperBound = &myParticles[myNumParticles + 1];
      }
        else {
        refinedLowerBound = binBegin;
        refinedUpperBound = interpolatedBound;
      }

        /// find the last place I could put this splitter key in
        /// my array of particles
        binEnd = upper_bound(refinedLowerBound, refinedUpperBound, dummy);
      }
        else {
        binEnd = upper_bound(binBegin, &myParticles[myNumParticles+1], dummy);
      }

      /// this tells me the number of particles between the
      /// last two splitter keys
      if (skip != 0) {
        myCounts[binIter] += ((int64_t)(binEnd - binBegin));
        if (myWeights)
          myWeights[binIter] += ddWeightPrefix[binEnd - myParticles - 1]
            - ddWeightPrefix[binBegin - myParticles - 1];
        ++binIter;
        --skip;
      } else {
        skip = skipEvery;
      }
      if(&myParticles[myNumParticles+1] <= binEnd) break;
      binBegin = binEnd;
      // Go straight to the bin of the next particle: the bins in between
      // hold none of my particles.  A piece can span many bins, e.g. after
      // one of its particles wrapped through the periodic boundary.
      Key *next = lower_bound(keyIter + 1, endKeys, binBegin->key);
      if (next != keyIter + 1) {
        ptrdiff_t ik = next - keys;
        binIter = skipEvery ? ik - (ik-1)/(skipEvery+1) - 1 : ik - 1;
        skip = skipEvery ? skipEvery - (ik-1) % (skipEvery+1) : -1;
        keyIter = next - 1;
      }
    }

#ifdef COSMO_EVENTS
    traceUserBracketEvent(boundaryEvaluationUE, startTimer, CmiWallTimer());
#endif
  }
  
  //send my bin counts back in a reduction
#ifdef REDUCTION_HELPER
  helper->reduceBinCounts(numOut, cb);
#else
  contribute(numOut * sizeof(int64_t), myCounts, CkReduction::sum_long, cb);
#endif
}

/// @brief Work weights of my particles for a work-weighted Oct
/// decomposition, into ddWeightPrefix (summed in key order).
///
/// A particle's weight is its expected work in one big step: for each
/// phase (rung) on which it is active, the measured load of this piece in
/// that phase per active particle (as the load balancer predicts it, see
/// phaseLoadsOut()), times the number of substeps of that phase in a big
/// step (1 for rung 0, 2^(r-1) for rung r > 0) up to maxRung, the top rung
/// of the big step (phases above it hold old loads).  The phase that just ended
/// has not been saved yet (populateSavedPhaseData() runs when the
/// particles move): its load is the current object time.  Weights are
/// integers (ns) so that the reduced sums do not depend on their order.
void TreePiece::computeDDWeights(int maxRung) {
  ddWeightPrefix.resize(myNumParticles + 1);
  ddWeightPrefix[0] = 0;
  if (myNumParticles == 0) return;

  std::vector<double> load(savedPhaseLoad);
  std::vector<unsigned int> parts(savedPhaseParticle);
  if (!bPhaseLoadSaved) {
    int phase = iPrevRungLB;
    unsigned int nAct = nPrevActiveParts;
    if (phase == -1) {
      phase = 0;
      nAct = myNumParticles;
    }
    if (phase >= (int)load.size()) {
      load.resize(phase + 1, -1.0);
      parts.resize(phase + 1, 0);
    }
    load[phase] = getObjTime();
    parts[phase] = nAct;
  }
  const int nPhase = load.size();
  auto have = [&](int r) { return r < nPhase && load[r] > -0.5; };

  // cumRung[r]: work of a particle active on rungs 0..r;
  // wAll: load that follows all particles (phases without actives)
  maxRung = std::min(std::max(maxRung, 0), MAXRUNG);
  double cumRung[MAXRUNG + 1];
  double wAll = 0.0;
  const double perPart0 = have(0) ? load[0] / myNumParticles : 0.0;
  double cum = 0.0;
  for (int r = 0; r <= maxRung; r++) {
    const double nSub = (r == 0) ? 1.0 : (double)(1 << (r - 1));
    if (have(r) && parts[r] != 0)
      cum += nSub * load[r] / parts[r];
    else if (bLBInactiveLoad && have(r) && load[r] > 0.0)
      wAll += nSub * load[r] / myNumParticles;
    else
      cum += nSub * perPart0;
    cumRung[r] = cum;
  }
  double wFB = 0.0;
  if (have(PHASE_FEEDBACK) && parts[PHASE_FEEDBACK] != 0)
    wFB = load[PHASE_FEEDBACK] / parts[PHASE_FEEDBACK];

  int64_t sum = 0;
  for (int i = 1; i <= myNumParticles; i++) {
    const GravityParticle &p = myParticles[i];
    const int r = std::min(std::max((int)p.rung, 0), maxRung);
    double w = wAll + cumRung[r];
    if (p.isGas() || p.isStar())
      w += wFB;
    sum += (int64_t)llround(w * 1e9);
    ddWeightPrefix[i] = sum;
  }
}

void TreePiece:: resetObjectLoad(const CkCallback& cb) {
    // We assume that a rung 0 step has just been calculated before
    // the checkpoint.  Note that the load data here is from the
    // previous rung 0 calculation.  This should not be a bad approximation.

    CkAssert(iPrevRungLB == 0);  // check that the above comment is correct
    // An empty piece has no loads
    setObjTime(havePhaseData(0) ? savedPhaseLoad[0] : 0.0);
    contribute(cb);
}

void TreePiece::unshuffleParticlesWoDD(const CkCallback& callback) {
  double tpLoad;
  keepBegin = keepEnd = keepNGas = keepNStar = 0;
  after_dd_callback = callback;

  if (dm == NULL) {
    dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
  }

  tpLoad = getObjTime();
  populateSavedPhaseData(iPrevRungLB, tpLoad, nPrevActiveParts);

  //find my responsibility
  myPlace = dm->placeOf(thisIndex);
  if (myPlace == dm->responsibleIndex.size()) {
    myPlace = -2;
  }

  setNumExpectedNeighborMsgs();
  nPartBeforeResort = myNumParticles;

  if (myNumParticles == 0) {
    incomingParticlesSelf = true;
    if (thisIndex == 0) {
      CkCallback cbqd(CkIndex_TreePiece::shuffleAfterQD(), thisProxy);
      CkStartQD(cbqd);
    }
    return;
  }

  sendParticlesDuringDD(true);

  if (thisIndex == 0) {
    CkCallback cbqd(CkIndex_TreePiece::shuffleAfterQD(), thisProxy);
    CkStartQD(cbqd);
  }
}

/// @brief Take my place from the DataManager again after domains were
/// dropped (DataManager::dropEmptyDomains), and with it the number of
/// neighbours that send me their boundary keys in the tree build.
void TreePiece::updatePlace(const CkCallback& cb) {
  if (dm == NULL) {
    dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
  }
  myPlace = dm->placeOf(thisIndex);
  if (myPlace == dm->responsibleIndex.size()) {
    myPlace = -2;
  }
  setNumExpectedNeighborMsgs();
  contribute(cb);
}

/*
* Accepts sorted particles from external TreePieces
*/
void TreePiece::acceptSortedParticlesFromOther(ParticleShuffleMsg *shuffleMsg) {
  if(shuffleMsg == NULL) {
    return;
  }

  // Copy the particles from shuffleMsg to the tmpShuffle array
  myTmpShuffleParticle.insert(myTmpShuffleParticle.end(), shuffleMsg->particles,
    shuffleMsg->particles + shuffleMsg->n);

  // Copy the SPH particles from shuffleMsg to the tmpShuffle array
  myTmpShuffleSphParticle.insert(myTmpShuffleSphParticle.end(),
    shuffleMsg->pGas, shuffleMsg->pGas + shuffleMsg->nSPH);

  // Copy the Star particles from shuffleMsg to the tmpShuffle array
  myTmpShuffleStarParticle.insert(myTmpShuffleStarParticle.end(),
    shuffleMsg->pStar, shuffleMsg->pStar + shuffleMsg->nStar);

  incomingParticlesArrived += shuffleMsg->n;
  savePhaseData(savedPhaseLoadTmp, savedPhaseParticleTmp, shuffleMsg->loads,
      shuffleMsg->parts_per_phase, shuffleMsg->nloads);

  delete shuffleMsg;
}

/*
 * When reusing the splitters, we perform the migration of particles and then
 * wait for QD. This method is called once the quiescence is detected.
 */
void TreePiece::shuffleAfterQD() {

  // The particles that stay in this TreePiece (internal transfer)
  if (keepEnd > 0) {
    incomingParticlesArrived += keepEnd - keepBegin;
    savePhaseData(savedPhaseLoadTmp, savedPhaseParticleTmp, keepLoads.data(),
        keepPartsPerPhase.data(), keepLoads.size());
  }


  // This function is called after QD which means all the particles have arrived
  // therefore set the particleCounts in the DataManager based on total external
  // particles that arrived and the ones that arrived within the TreePiece.
  if (myPlace != -2) {
    dm->particleCounts[myPlace] = incomingParticlesArrived;
  }

  if (myPlace == -2 || dm->particleCounts[myPlace] == 0) {
    // Special case where no particle is assigned to this TreePiece
    incomingParticlesSelf = false;
    incomingParticlesMsg.clear();

    savedPhaseLoad.swap(savedPhaseLoadTmp);
    savedPhaseParticle.swap(savedPhaseParticleTmp);
    savedPhaseLoadTmp.clear();
    savedPhaseParticleTmp.clear();

    if(verbosity>1) ckout << thisIndex <<" no particles assigned"<<endl;

    deleteTree();

    int isTPEmpty = 0;
    if (myPlace != -2) {
      // My domain received no particles: Main drops it
      // (DataManager::dropEmptyDomains).
      isTPEmpty = 1;
      dm->noteEmptiedPlace(myPlace, nPartBeforeResort);
    }
    contribute(sizeof(int), &isTPEmpty, CkReduction::logical_or, after_dd_callback);
    return;
  }

  myNumParticles = dm->particleCounts[myPlace];
  incomingParticlesArrived = 0;
  incomingParticlesSelf = false;

  savedPhaseLoad.swap(savedPhaseLoadTmp);
  savedPhaseParticle.swap(savedPhaseParticleTmp);
  savedPhaseLoadTmp.clear();
  savedPhaseParticleTmp.clear();

  // Merge the particles that stayed with the ones received from outside
  mergeKeptParticlesAndSaveCentroid();
  keepBegin = keepEnd = 0;

  //signify completion with a reduction
  if(verbosity>1) ckout << thisIndex <<" contributing to accept particles"
    <<endl;

  deleteTree();

  int isTPEmpty = 0;
  contribute(sizeof(int), &isTPEmpty, CkReduction::logical_or, after_dd_callback);
}

/// @brief Where the gas (or star) data of one type go when they are
/// packed into store[0, nNew), nNew being the number of such particles.
///
/// The data of particles that stayed in this TreePiece is in store
/// already; entries below nNew stay where they are.  The others (kept
/// entries at nNew or above, and the data of particles that arrived,
/// which points into the arrival buffers) move into the free slots
/// below nNew.  note() is called for the particles of the type in
/// index order, then fill() moves the data.
template <typename T>
struct ExtraDataPacker {
  T *store;
  int nNew;
  std::vector<char> used;
  std::vector<int> moved;
  ExtraDataPacker(T *s, int n) : store(s), nNew(n), used(n, 0) {}
  void note(GravityParticle *parts, int i) {
    T *e = (T *)parts[i].extraData;
    if (e >= store && e < store + nNew) used[e - store] = 1;
    else moved.push_back(i);
  }
  void fill(GravityParticle *parts) {
    int j = 0;
    for (int i : moved) {
      while (used[j]) j++;
      CkAssert(j < nNew);
      store[j] = *(T *)parts[i].extraData;
      parts[i].extraData = &store[j++];
    }
  }
};

/// @brief Pack the gas (or star) data of particles [1, n] of one type
/// into store[0, nNew) as ExtraDataPacker does.  If nStore < nNeed, all
/// entries go into a new store of nStoreNew entries instead.
template <typename T, typename IsType>
static void packExtraData(GravityParticle *parts, int n, IsType isType,
                          T *&store, int &nStore, int nNew, int nNeed,
                          int nStoreNew) {
  if (nStore < nNeed) {
    T *newStore = new T[nStoreNew];
    int j = 0;
    for (int i = 1; i <= n; i++) {
      if (isType(parts[i])) {
        newStore[j] = *(T *)parts[i].extraData;
        parts[i].extraData = &newStore[j++];
      }
    }
    if (nStore > 0) delete[] store;
    store = newStore;
    nStore = nStoreNew;
    return;
  }
  ExtraDataPacker<T> packer(store, nNew);
  for (int i = 1; i <= n; i++)
    if (isType(parts[i])) packer.note(parts, i);
  packer.fill(parts);
}

/*
 * Merge the particles that stayed in this TreePiece,
 * myParticles[keepBegin, keepEnd), with the ones received from outside into
 * myParticles[1, myNumParticles], in key order; among equal keys the
 * received particles come first.  The merge runs from the back, so kept
 * particles move only as far as the received ones push them.  The gas and
 * star data of kept particles stay where they are unless they are needed to
 * fill a gap: the data end up packed in [0, myNumSPH) and [0, myNumStar).
 * The arrays are reallocated, with the usual extra storage, only when less
 * than half of that extra storage would be left.
 * Since we are iterating over the particles, we might as well calculate the
 * centroid of the TreePiece.
 */
void TreePiece::mergeKeptParticlesAndSaveCentroid() {
  const int nKeep = keepEnd - keepBegin;
  const int nIn = myTmpShuffleParticle.size();
  CkAssert(nKeep + nIn == myNumParticles);

  // Room for the particles and the two boundary particles
  int nFresh = (int)((myNumParticles + 2)*(1.0 + dExtraStore));
  if (nStore < myNumParticles + 2 + (nFresh - myNumParticles - 2)/2) {
    GravityParticle *newParticles = new GravityParticle[nFresh];
    std::copy(myParticles + keepBegin, myParticles + keepEnd, newParticles + 1);
    if (nStore > 0) delete[] myParticles;
    myParticles = newParticles;
    nStore = nFresh;
  }
  else if (keepBegin > 1) {
    std::copy(myParticles + keepBegin, myParticles + keepEnd, myParticles + 1);
  }

  // The gas and star data of the particles that came from outside stay in
  // the arrival buffers until packExtraData() below.
  int iGas = 0;
  int iStar = 0;
  for (GravityParticle &p : myTmpShuffleParticle) {
    if (p.isGas()) {
      p.extraData = &myTmpShuffleSphParticle[iGas++];
    } else if (p.isStar()) {
      p.extraData = &myTmpShuffleStarParticle[iStar++];
    } else {
      p.extraData = NULL;
    }
  }

  // Sort the items that came from outside. Since we expect them to be a small
  // number this sort is used
  sort(myTmpShuffleParticle.begin(), myTmpShuffleParticle.end());

  int s = nKeep;
  int t = nIn - 1;
  int w = myNumParticles;
  while (t >= 0) {
    if (s >= 1 && !(myParticles[s] < myTmpShuffleParticle[t])) {
      myParticles[w--] = myParticles[s--];
    } else {
      myParticles[w--] = myTmpShuffleParticle[t--];
    }
  }

  myNumSPH = keepNGas + myTmpShuffleSphParticle.size();
  myNumStar = keepNStar + myTmpShuffleStarParticle.size();
  int nFreshSPH = (int)(myNumSPH*(1.0 + dExtraStore));
  int nNeedSPH = myNumSPH + (nFreshSPH - myNumSPH)/2;
  // As allocateStars(): room for stars that form out of the gas
  int nFreshStar = (int)(myNumStar*(1.0 + dExtraStore)) + 12
    + (int)(myNumSPH*dExtraStore);
  int nNeedStar = myNumStar + (nFreshStar - myNumStar)/2;
  Vector3D<double> vCenter(0.0, 0.0, 0.0);
  if (nStoreSPH >= nNeedSPH && nStoreStar >= nNeedStar) {
    // Both stores are kept: one pass over the particles for the gas
    // data, the star data and the centroid
    ExtraDataPacker<extraSPHData> gas(mySPHParticles, myNumSPH);
    ExtraDataPacker<extraStarData> star(myStarParticles, myNumStar);
    for (int i = 1; i <= myNumParticles; i++) {
      if (myParticles[i].isGas()) gas.note(myParticles, i);
      if (myParticles[i].isStar()) star.note(myParticles, i);
      vCenter += myParticles[i].position;
    }
    gas.fill(myParticles);
    star.fill(myParticles);
  }
  else {
    packExtraData(myParticles, myNumParticles,
                  [](const GravityParticle &p) { return p.isGas(); },
                  mySPHParticles, nStoreSPH, myNumSPH, nNeedSPH, nFreshSPH);
    packExtraData(myParticles, myNumParticles,
                  [](const GravityParticle &p) { return p.isStar(); },
                  myStarParticles, nStoreStar, myNumStar, nNeedStar,
                  nFreshStar);
    for (int i = 1; i <= myNumParticles; i++) {
      vCenter += myParticles[i].position;
    }
  }

  // Clear all the tmp datastructures which were holding the migrated particles
  myTmpShuffleParticle.clear();
  myTmpShuffleSphParticle.clear();
  myTmpShuffleStarParticle.clear();

  // Save the centroid
  savedCentroid = vCenter/(double)myNumParticles;
}

void TreePiece::setNumExpectedNeighborMsgs() {
  nbor_msgs_count_ = 2;
  // This TreePiece is out of the responsible index range
  if (myPlace == -2) {
    nbor_msgs_count_ = 0;
  }
  // This TreePiece is the first one so will get only from my right neighbor
  if (myPlace == 0) {
    nbor_msgs_count_--;
  }
  // This TreePiece is the last one so will get only from my left neighbor
  if (myPlace == (dm->responsibleIndex.size()-1)) {
    nbor_msgs_count_--;
  }
}

/// Once final splitter keys have been decided, I need to give my
/// particles out to the TreePiece responsible for them

void TreePiece::unshuffleParticles(CkReductionMsg* m){
  double tpLoad;

  if (dm == NULL) {
    dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
  }

  tpLoad = getObjTime();
  populateSavedPhaseData(iPrevRungLB, tpLoad, nPrevActiveParts);
  callback = *static_cast<CkCallback *>(m->getData());

  myPlace = dm->placeOf(thisIndex);
  if (myPlace == dm->responsibleIndex.size()) {
    myPlace = -2;
  }

  setNumExpectedNeighborMsgs();

  // CkPrintf("[%d] myplace %d\n", thisIndex, myPlace);

  /*
  if(myNumParticles > 0){
    for(int i = 0; i <= myNumParticles+1; i++){
      CkPrintf("[%d] part %d key %llx\n", thisIndex, i, myParticles[i].key);
    }
  }
  */

  if(bNodeShuffle) {
    // Node-aggregated exchange: register my outgoing bins with the
    // DataManager, then contribute my (index, node) pair.  The
    // reduction gives every node the routing table and tells it that
    // all of its pieces have registered (DataManager::startNodeShuffle).
    if(myNumParticles > 0) {
      computeShuffleBins();
      dm->registerShuffle(this);
    }
    else {
      incomingParticlesSelf = true;
    }
    int loc[2] = {thisIndex, CkMyNode()};
    contribute(sizeof(loc), loc, CkReduction::set,
               CkCallback(CkIndex_DataManager::startNodeShuffle((CkReductionMsg*)NULL),
                          dMProxy));
    if(myNumParticles == 0)
      checkNodeShuffleComplete();
    delete m;
    return;
  }

  keepBegin = keepEnd = keepNGas = keepNStar = 0;
  if (myNumParticles == 0) {
    incomingParticlesSelf = true;
    acceptSortedParticles(NULL);
    delete m;
    return;
  }

  sendParticlesDuringDD(false);
  if (keepEnd > 0) {
    // The particles that stay here count as arrived
    incomingParticlesArrived += keepEnd - keepBegin;
    savePhaseData(savedPhaseLoadTmp, savedPhaseParticleTmp, keepLoads.data(),
        keepPartsPerPhase.data(), keepLoads.size());
  }
  acceptSortedParticles(NULL);
  delete m;
}

/// @brief Count the particles [binBegin, binEnd) per phase and compute the
/// share of each phase's load that they take to another TreePiece.
/// @param parts_per_phase Zeroed array of savedPhaseLoad.size() counts.
/// @param loads Zeroed array of savedPhaseLoad.size() loads.
void TreePiece::phaseLoadsOut(GravityParticle *binBegin,
                              GravityParticle *binEnd,
                              unsigned int *parts_per_phase, double *loads) {
  int saved_phase_len = savedPhaseLoad.size();
  int nPartOut = binEnd - binBegin;

  // Calculate the number of particles leaving the treepiece per phase:
  // those with rung >= phase, from a histogram of the rungs
  unsigned int nPerRung[MAXRUNG + 1] = {0};
  unsigned int nGasStar = 0;
  for(GravityParticle *pPart = binBegin; pPart < binEnd; pPart++) {
    if (pPart->rung >= 0)
      nPerRung[std::min(pPart->rung, MAXRUNG)]++;
    if (pPart->isGas() || pPart->isStar())
      nGasStar++;
  }
  unsigned int nAtOrAbove = 0;
  for(int i = MAXRUNG; i >= 0; i--) {
    nAtOrAbove += nPerRung[i];
    if (i < saved_phase_len)
      parts_per_phase[i] += nAtOrAbove;
  }
  if(havePhaseData(PHASE_FEEDBACK))
    parts_per_phase[PHASE_FEEDBACK] += nGasStar;

  // Calculate the partial load per phase
  for (int i = 0; i < saved_phase_len; i++) {
    if (havePhaseData(i) && savedPhaseParticle[i] != 0) {
        double dLoadFrac = parts_per_phase[i]
                            / (float) savedPhaseParticle[i];
        /*
         * The following can happen if the number of particles on
         * a given rung increases significantly because of a
         * timestep adjustment.
         */
        if (dLoadFrac > 1.0) dLoadFrac = 1.0;
        loads[i] = savedPhaseLoad[i] * dLoadFrac;
    } else if (bLBInactiveLoad && havePhaseData(i)
               && savedPhaseLoad[i] > 0.0 && myNumParticles != 0) {
        // This piece had work on rung i without a particle active on
        // it (neighbours of actives, or work on all particles): that
        // load follows all of its particles.
        loads[i] = savedPhaseLoad[i] * (nPartOut / (float) myNumParticles);
    } else if (havePhaseData(0) && myNumParticles != 0) {
      loads[i] = savedPhaseLoad[0] *
        (parts_per_phase[i] / (float) myNumParticles);
    }
  }
}

void TreePiece::sendParticlesDuringDD(bool withqd) {

  GravityParticle *binBegin = &myParticles[1];
  vector<Key>::iterator iter =
    lower_bound(dm->boundaryKeys.begin(), dm->boundaryKeys.end(),
        binBegin->key);
  vector<Key>::const_iterator endKeys = dm->boundaryKeys.end();
  int offset = iter - dm->boundaryKeys.begin() - 1;
  vector<int>::iterator responsibleIter = dm->responsibleIndex.begin() + offset;

  GravityParticle *binEnd;
  GravityParticle dummy;
  for( ; iter != endKeys; ++iter, ++responsibleIter) {
    dummy.key = *iter;
    //find particles between this and the last key
    binEnd = upper_bound(binBegin, &myParticles[myNumParticles+1],
        dummy);
    // If I have any particles in this bin, send them to
    // the responsible TreePiece
    int nPartOut = binEnd - binBegin;
    int saved_phase_len = savedPhaseLoad.size();

    if(nPartOut > 0 && *responsibleIter == thisIndex) {
      // These particles stay here, in place: only their count and their
      // share of the phase loads are needed (shuffleAfterQD()).
      keepBegin = binBegin - myParticles;
      keepEnd = binEnd - myParticles;
      for(GravityParticle *pPart = binBegin; pPart < binEnd; pPart++) {
        if(pPart->isGas())
          keepNGas++;
        if(pPart->isStar())
          keepNStar++;
      }
      keepLoads.assign(saved_phase_len, 0.0);
      keepPartsPerPhase.assign(saved_phase_len, 0);
      phaseLoadsOut(binBegin, binEnd, keepPartsPerPhase.data(),
                    keepLoads.data());
      if (verbosity > 1)
        CkPrintf("TreePiece %d: keeping %d / %d particles: %d\n",
            thisIndex, nPartOut, myNumParticles,
            nPartOut*10000/myNumParticles);
    }
    else if(nPartOut > 0) {
      int nGasOut = 0;
      int nStarOut = 0;
      for(GravityParticle *pPart = binBegin; pPart < binEnd;
          pPart++) {
        if(pPart->isGas())
          nGasOut++;
        if(pPart->isStar())
          nStarOut++;
      }

      ParticleShuffleMsg *shuffleMsg
        = new (saved_phase_len, saved_phase_len, nPartOut, nGasOut, nStarOut)
        ParticleShuffleMsg(saved_phase_len, nPartOut, nGasOut, nStarOut);
      memset(shuffleMsg->parts_per_phase, 0, saved_phase_len*sizeof(unsigned int));
      memset(shuffleMsg->loads, 0.0, saved_phase_len*sizeof(double));
      phaseLoadsOut(binBegin, binEnd, shuffleMsg->parts_per_phase,
                    shuffleMsg->loads);

      if (verbosity>=3)
        CkPrintf("me:%d to:%d nPart :%d, nGas:%d, nStar: %d\n",
            thisIndex, *responsibleIter,nPartOut, nGasOut,
            nStarOut);

      int iGasOut = 0;
      int iStarOut = 0;
      GravityParticle *pPartOut = shuffleMsg->particles;
      for(GravityParticle *pPart = binBegin; pPart < binEnd;
          pPart++, pPartOut++) {
        *pPartOut = *pPart;
        if(pPart->isGas()) {
          shuffleMsg->pGas[iGasOut]
            = *(extraSPHData *)pPart->extraData;
          iGasOut++;
        }
        if(pPart->isStar()) {
          shuffleMsg->pStar[iStarOut]
            = *(extraStarData *)pPart->extraData;
          iStarOut++;
        }
      }

      if(*responsibleIter == thisIndex) {
        if (verbosity > 1)
          CkPrintf("TreePiece %d: keeping %d / %d particles: %d\n",
              thisIndex, nPartOut, myNumParticles,
              nPartOut*10000/myNumParticles);
        acceptSortedParticles(shuffleMsg);
      }
      else {
        if (withqd) {
          treeProxy[*responsibleIter].acceptSortedParticlesFromOther(shuffleMsg);
        } else {
          treeProxy[*responsibleIter].acceptSortedParticles(shuffleMsg);
        }
      }
    }
    if(&myParticles[myNumParticles + 1] <= binEnd)
      break;
    binBegin = binEnd;
    // Go straight to the bin of the next particle (the bins in between
    // hold none of my particles).
    vector<Key>::iterator next = lower_bound(iter + 1, dm->boundaryKeys.end(),
                                             binBegin->key);
    responsibleIter += next - iter - 1;
    iter = next - 1;
  }
  incomingParticlesSelf = true;
  myNumParticles = 0;
  myNumSPH = 0;
  myNumStar = 0;
  // Particles that stay here keep their memory
  if (keepEnd > 0)
    return;
  // All particles are now sent; their memory may be released
  delete[] myParticles;
  myParticles = NULL;
  nStore = 0;
  if (nStoreSPH > 0){
      delete[] mySPHParticles;
      mySPHParticles = NULL;
  }
  nStoreSPH = 0;
  if (nStoreStar > 0){
      delete[] myStarParticles;
      myStarParticles = NULL;
  }
  nStoreStar = 0;
}

/// Accept particles from other TreePieces once the sorting has finished

/// @brief Node-aggregated exchange (bNodeShuffle): split my sorted
/// particles into bins, one per destination TreePiece, with the
/// per-phase loads of phaseLoadsOut() as in sendParticlesDuringDD().
///
/// Only bins with particles are recorded.  The offsets into the node
/// message are assigned later by DataManager::startNodeShuffle().
void TreePiece::computeShuffleBins() {
  myShuffleBins.clear();
  myShuffleLoads.clear();
  myShuffleParts.clear();

  GravityParticle *binBegin = &myParticles[1];
  vector<Key>::iterator iter =
    lower_bound(dm->boundaryKeys.begin(), dm->boundaryKeys.end(),
        binBegin->key);
  vector<Key>::const_iterator endKeys = dm->boundaryKeys.end();
  int offset = iter - dm->boundaryKeys.begin() - 1;
  vector<int>::iterator responsibleIter = dm->responsibleIndex.begin() + offset;
  int saved_phase_len = savedPhaseLoad.size();

  GravityParticle *binEnd;
  GravityParticle dummy;
  for( ; iter != endKeys; ++iter, ++responsibleIter) {
    dummy.key = *iter;
    //find particles between this and the last key
    binEnd = upper_bound(binBegin, &myParticles[myNumParticles+1],
        dummy);
    int nPartOut = binEnd - binBegin;
    if(nPartOut > 0) {
      ShuffleBin b;
      memset(&b, 0, sizeof(b));
      b.destPiece = *responsibleIter;
      b.destNode = -1;
      b.srcFirst = binBegin - myParticles;
      b.nPart = nPartOut;
      for(GravityParticle *pPart = binBegin; pPart < binEnd; pPart++) {
        if(pPart->isGas())
          b.nGas++;
        if(pPart->isStar())
          b.nStar++;
      }
      b.nLoads = saved_phase_len;
      b.srcLoad = myShuffleLoads.size();
      if(saved_phase_len > 0) {
        myShuffleLoads.resize(b.srcLoad + saved_phase_len, 0.0);
        myShuffleParts.resize(b.srcLoad + saved_phase_len, 0);
        phaseLoadsOut(binBegin, binEnd, &myShuffleParts[b.srcLoad],
                      &myShuffleLoads[b.srcLoad]);
      }
      if (verbosity>=3)
        CkPrintf("me:%d to:%d nPart :%d, nGas:%d, nStar: %d (node bin)\n",
            thisIndex, b.destPiece, b.nPart, b.nGas, b.nStar);
      myShuffleBins.push_back(b);
    }
    if(&myParticles[myNumParticles + 1] <= binEnd)
      break;
    binBegin = binEnd;
    // Go straight to the bin of the next particle (the bins in between
    // hold none of my particles).
    vector<Key>::iterator next = lower_bound(iter + 1, dm->boundaryKeys.end(),
                                             binBegin->key);
    responsibleIter += next - iter - 1;
    iter = next - 1;
  }
}

/// @brief Copy my outgoing bins into the DataManager's per-node
/// messages, release my particle store, and report to the
/// DataManager; the last local piece to report sends the messages.
///
/// Runs on my own PE (local array message from
/// DataManager::startNodeShuffle), so the copies of all pieces on a
/// node proceed in parallel.
void TreePiece::fillNodeShuffle() {
  bool handedOff = false;
  for(size_t j = 0; j < myShuffleBins.size(); j++) {
    ShuffleBin &b = myShuffleBins[j];
    NodeShuffleBuf *msg = dm->outShuffleBufs[b.destNode];
    if(msg->isSelf()) {
      // Destination is in this process: no copy here.  Hand my arrays
      // to the holder (freed when the last local destination has
      // copied); the destination gathers straight from them.
      NodeShuffleBuf::SelfSource &src = msg->selfSources[b.srcIndex];
      src.particles = myParticles;
      src.pGas = nStoreSPH > 0 ? mySPHParticles : NULL;
      src.pStar = nStoreStar > 0 ? myStarParticles : NULL;
      handedOff = true;
    }
    else {
      GravityParticle *pPartOut = msg->particles + b.iPart;
      extraSPHData *pGasOut = msg->pGas + b.iGas;
      extraStarData *pStarOut = msg->pStar + b.iStar;
      GravityParticle *pEnd = &myParticles[b.srcFirst + b.nPart];
      for(GravityParticle *pPart = &myParticles[b.srcFirst]; pPart < pEnd;
          pPart++, pPartOut++) {
        *pPartOut = *pPart;
        if(pPart->isGas()) {
          *pGasOut = *(extraSPHData *)pPart->extraData;
          pGasOut++;
        }
        if(pPart->isStar()) {
          *pStarOut = *(extraStarData *)pPart->extraData;
          pStarOut++;
        }
      }
    }
    if(b.nLoads > 0) {
      memcpy(msg->loads + b.iLoad, &myShuffleLoads[b.srcLoad],
             b.nLoads*sizeof(double));
      memcpy(msg->parts_per_phase + b.iLoad, &myShuffleParts[b.srcLoad],
             b.nLoads*sizeof(unsigned int));
    }
    msg->bins[b.iBin] = b;
  }
  myShuffleBins.clear();
  myShuffleLoads.clear();
  myShuffleParts.clear();

  // All particles are copied out or handed over; release what is
  // still mine (handed-over arrays are freed with the holder).
  if(!handedOff) {
    delete[] myParticles;
    if (nStoreSPH > 0)
      delete[] mySPHParticles;
    if (nStoreStar > 0)
      delete[] myStarParticles;
  }
  myParticles = NULL;
  mySPHParticles = NULL;
  myStarParticles = NULL;
  myNumParticles = 0;
  nStore = 0;
  myNumSPH = 0;
  nStoreSPH = 0;
  myNumStar = 0;
  nStoreStar = 0;

  dm->nodeShuffleFillDone();
  incomingParticlesSelf = true;
  checkNodeShuffleComplete();
}

/// @brief One bin of a node buffer is for me (from
/// DataManager::deliverNodeShuffle).  Hold it until all my particles
/// have arrived.
///
/// Like acceptSortedParticles(), this can run before
/// unshuffleParticles() for this decomposition; nothing here depends
/// on it having run.
void TreePiece::acceptNodeShuffleBin(intptr_t bufAddr, int iBin) {
  NodeShuffleBuf *msg = (NodeShuffleBuf *)bufAddr;
  const ShuffleBin &b = msg->bins[iBin];
  CkAssert(b.destPiece == thisIndex);
  incomingNodeBins.push_back(std::make_pair(msg, iBin));
  incomingParticlesArrived += b.nPart;
  savePhaseData(savedPhaseLoadTmp, savedPhaseParticleTmp,
                msg->loads + b.iLoad, msg->parts_per_phase + b.iLoad,
                b.nLoads);
  checkNodeShuffleComplete();
}

/// @brief Node-aggregated counterpart of the completion test in
/// acceptSortedParticles(): once my own particles are sent and
/// particleCounts[myPlace] particles have arrived, build my arrays
/// from the held bins and release the node messages.
void TreePiece::checkNodeShuffleComplete() {
  if (dm == NULL)
    dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
  myPlace = dm->placeOf(thisIndex);
  if (myPlace == dm->responsibleIndex.size()) myPlace = -2;

  if (myPlace == -2 || dm->particleCounts[myPlace] == 0) {
    // No particles assigned to this TreePiece.  Only reached from the
    // self-done call: no bin is ever addressed to an empty piece.
    CkAssert(incomingNodeBins.empty());
    incomingParticlesSelf = false;
    if(verbosity>1) ckout << thisIndex <<" no particles assigned"<<endl;
    deleteTree();
    contribute(callback);
    return;
  }

  if (verbosity>=3)
    ckout << thisIndex <<" waiting for "
      << dm->particleCounts[myPlace]-incomingParticlesArrived
      << " particles ("<<dm->particleCounts[myPlace]<<"-"
      << incomingParticlesArrived<<")"
      << (incomingParticlesSelf?" self":"")<<endl;

  if(dm->particleCounts[myPlace] != incomingParticlesArrived
     || !incomingParticlesSelf)
    return;

  //I've got all my particles
  nStore = (int)((dm->particleCounts[myPlace] + 2)*(1.0 + dExtraStore));
  myParticles = new GravityParticle[nStore];
  myNumParticles = dm->particleCounts[myPlace];
  incomingParticlesArrived = 0;
  incomingParticlesSelf = false;

  savedPhaseLoad.swap(savedPhaseLoadTmp);
  savedPhaseParticle.swap(savedPhaseParticleTmp);
  savedPhaseLoadTmp.clear();
  savedPhaseParticleTmp.clear();

  int nSPH = 0;
  int nStar = 0;
  for(size_t i = 0; i < incomingNodeBins.size(); i++) {
    const ShuffleBin &b
      = incomingNodeBins[i].first->bins[incomingNodeBins[i].second];
    nSPH += b.nGas;
    nStar += b.nStar;
  }
  myNumSPH = nSPH;
  nStoreSPH = (int)(myNumSPH*(1.0 + dExtraStore));
  if(nStoreSPH > 0) mySPHParticles = new extraSPHData[nStoreSPH];
  else mySPHParticles = NULL;

  myNumStar = nStar;
  allocateStars();

  int nPart = 0;
  nSPH = 0;
  nStar = 0;
  for(size_t i = 0; i < incomingNodeBins.size(); i++) {
    NodeShuffleBuf *msg = incomingNodeBins[i].first;
    const ShuffleBin &b = msg->bins[incomingNodeBins[i].second];
    if(msg->isSelf()) {
      // gather straight from the source piece's arrays
      const GravityParticle *src
        = msg->selfSources[b.srcIndex].particles + b.srcFirst;
      memcpy(&myParticles[nPart+1], src, b.nPart*sizeof(GravityParticle));
      for(int k = 0; k < b.nPart; k++) {
        const GravityParticle *pPart = src + k;
        if(pPart->isGas()) {
          mySPHParticles[nSPH] = *(extraSPHData *)pPart->extraData;
          nSPH++;
        }
        if(pPart->isStar()) {
          myStarParticles[nStar] = *(extraStarData *)pPart->extraData;
          nStar++;
        }
      }
      nPart += b.nPart;
    }
    else {
      memcpy(&myParticles[nPart+1], msg->particles + b.iPart,
             b.nPart*sizeof(GravityParticle));
      nPart += b.nPart;
      if(b.nGas > 0)
        memcpy(&mySPHParticles[nSPH], msg->pGas + b.iGas,
               b.nGas*sizeof(extraSPHData));
      nSPH += b.nGas;
      if(b.nStar > 0)
        memcpy(&myStarParticles[nStar], msg->pStar + b.iStar,
               b.nStar*sizeof(extraStarData));
      nStar += b.nStar;
    }
    dm->releaseNodeShuffle(msg);
  }
  incomingNodeBins.clear();
  finishSortedParticles();
}

/// @brief Common tail of the particle exchange: point gas and star
/// particles at their extra data, compute the centroid, sort, and
/// report completion.
void TreePiece::finishSortedParticles() {
  // assign gas data pointers and determine centroid
  int iGas = 0;
  int iStar = 0;
  Vector3D<double> vCenter(0.0, 0.0, 0.0);
  for(int iPart = 0; iPart < myNumParticles; iPart++) {
    vCenter += myParticles[iPart+1].position;
    if(myParticles[iPart+1].isGas()) {
      myParticles[iPart+1].extraData
        = (extraSPHData *)&mySPHParticles[iGas];
      iGas++;
    }
    else if(myParticles[iPart+1].isStar()) {
      myParticles[iPart+1].extraData
        = (extraStarData *)&myStarParticles[iStar];
      iStar++;
    }
    else
      myParticles[iPart+1].extraData = NULL;
  }

  sort(myParticles+1, myParticles+myNumParticles+1);
  savedCentroid = vCenter/(double)myNumParticles;
  //signify completion with a reduction
  if(verbosity>1) ckout << thisIndex <<" contributing to accept particles"
    <<endl;

  deleteTree();
  contribute(callback);
}

void TreePiece::acceptSortedParticles(ParticleShuffleMsg *shuffleMsg) {
  //Need to get the place here again.  Getting the place in
  //unshuffleParticles and using it here results in a race condition.
  if (dm == NULL)
    dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
  myPlace = dm->placeOf(thisIndex);
  if (myPlace == dm->responsibleIndex.size()) myPlace = -2;

  // The following assert does not work anymore when TreePieces can
  //have 0 particles assigned
  //assert(myPlace >= 0 && myPlace < dm->particleCounts.size());
  if (myPlace == -2 || dm->particleCounts[myPlace] == 0) {
    // Special case where no particle is assigned to this TreePiece
    incomingParticlesSelf = false;
    incomingParticlesMsg.clear();
    if(verbosity>1) ckout << thisIndex <<" no particles assigned"<<endl;

    deleteTree();
    // We better not have a message with particles for us
    CkAssert(shuffleMsg == NULL);
    contribute(callback);
    return;
  }

  if(shuffleMsg != NULL) {
    incomingParticlesMsg.push_back(shuffleMsg);
    incomingParticlesArrived += shuffleMsg->n;
    savePhaseData(savedPhaseLoadTmp, savedPhaseParticleTmp, shuffleMsg->loads,
      shuffleMsg->parts_per_phase, shuffleMsg->nloads);
  }

  if (verbosity>=3)
    ckout << thisIndex <<" waiting for "
      << dm->particleCounts[myPlace]-incomingParticlesArrived
      << " particles ("<<dm->particleCounts[myPlace]<<"-"
      << incomingParticlesArrived<<")"
      << (incomingParticlesSelf?" self":"")<<endl;


  if(dm->particleCounts[myPlace] == incomingParticlesArrived && incomingParticlesSelf
     && keepEnd > 0) {
    // I've got all my particles; merge the arrivals into the ones that stayed
    myNumParticles = dm->particleCounts[myPlace];
    incomingParticlesArrived = 0;
    incomingParticlesSelf = false;
    savedPhaseLoad.swap(savedPhaseLoadTmp);
    savedPhaseParticle.swap(savedPhaseParticleTmp);
    savedPhaseLoadTmp.clear();
    savedPhaseParticleTmp.clear();
    for(size_t iMsg = 0; iMsg < incomingParticlesMsg.size(); iMsg++) {
      ParticleShuffleMsg *msg = incomingParticlesMsg[iMsg];
      myTmpShuffleParticle.insert(myTmpShuffleParticle.end(), msg->particles,
                                  msg->particles + msg->n);
      myTmpShuffleSphParticle.insert(myTmpShuffleSphParticle.end(), msg->pGas,
                                     msg->pGas + msg->nSPH);
      myTmpShuffleStarParticle.insert(myTmpShuffleStarParticle.end(), msg->pStar,
                                      msg->pStar + msg->nStar);
      delete msg;
    }
    incomingParticlesMsg.clear();
    mergeKeptParticlesAndSaveCentroid();
    keepBegin = keepEnd = 0;
    if(verbosity>1) ckout << thisIndex <<" contributing to accept particles"
      <<endl;
    deleteTree();
    contribute(callback);
  }
  else if(dm->particleCounts[myPlace] == incomingParticlesArrived && incomingParticlesSelf) {
    //I've got all my particles

    nStore = (int)((dm->particleCounts[myPlace] + 2)*(1.0 + dExtraStore));
    myParticles = new GravityParticle[nStore];
    myNumParticles = dm->particleCounts[myPlace];
    incomingParticlesArrived = 0;
    incomingParticlesSelf = false;

    savedPhaseLoad.swap(savedPhaseLoadTmp);
    savedPhaseParticle.swap(savedPhaseParticleTmp);
    savedPhaseLoadTmp.clear();
    savedPhaseParticleTmp.clear();

    int nSPH = 0;
    int nStar = 0;
    int iMsg;
    for(iMsg = 0; iMsg < incomingParticlesMsg.size(); iMsg++) {
      nSPH += incomingParticlesMsg[iMsg]->nSPH;
      nStar += incomingParticlesMsg[iMsg]->nStar;
    }
    myNumSPH = nSPH;
    nStoreSPH = (int)(myNumSPH*(1.0 + dExtraStore));
    if(nStoreSPH > 0) mySPHParticles = new extraSPHData[nStoreSPH];
    else mySPHParticles = NULL;

    myNumStar = nStar;
    allocateStars();

    int nPart = 0;
    nSPH = 0;
    nStar = 0;
    for(iMsg = 0; iMsg < incomingParticlesMsg.size(); iMsg++) {
      memcpy(&myParticles[nPart+1], incomingParticlesMsg[iMsg]->particles,
          incomingParticlesMsg[iMsg]->n*sizeof(GravityParticle));
      nPart += incomingParticlesMsg[iMsg]->n;
      memcpy(&mySPHParticles[nSPH], incomingParticlesMsg[iMsg]->pGas,
          incomingParticlesMsg[iMsg]->nSPH*sizeof(extraSPHData));
      nSPH += incomingParticlesMsg[iMsg]->nSPH;
      memcpy(&myStarParticles[nStar], incomingParticlesMsg[iMsg]->pStar,
          incomingParticlesMsg[iMsg]->nStar*sizeof(extraStarData));
      nStar += incomingParticlesMsg[iMsg]->nStar;
      delete incomingParticlesMsg[iMsg];
    }

    incomingParticlesMsg.clear();
    finishSortedParticles();
  }
}

void TreePiece::savePhaseData(std::vector<double> &loads, std::vector<unsigned int>
  &parts_per_phase, double* shuffleloads, unsigned int *shuffleparts, int
  shufflelen) {
  int len = 0;
  int num_additional;

  for (int i = 0; i < shufflelen; i++) {
    len = loads.size();
    if (i >= len) {
      num_additional = i - len + 1;
      while (num_additional > 0) {
        loads.push_back(-1.0);
        parts_per_phase.push_back(0);
        num_additional--;
      }
    }
    if (loads[i] == -1) {
      loads[i] = 0.0;
    }
    loads[i] += shuffleloads[i];
    parts_per_phase[i] += shuffleparts[i];
  }
}

void TreePiece::populateSavedPhaseData(int phase, double tp_load,
    unsigned int activeparts) {
  int len = savedPhaseLoad.size();
  int num_additional;
  if (phase == -1) {
    phase = 0;
    activeparts = myNumParticles;
    //return;
  }

  if (phase > len-1) {
    num_additional = phase - len + 1;
    while (num_additional > 0) {
      savedPhaseLoad.push_back(-1.0);
      savedPhaseParticle.push_back(0);
      num_additional--;
    }
    len = savedPhaseLoad.size();
  }
  savedPhaseLoad[phase] = tp_load;
  savedPhaseParticle[phase] = activeparts;
  bPhaseLoadSaved = true;
}

bool TreePiece::havePhaseData(int phase) {
  return (savedPhaseLoad.size() > phase && savedPhaseLoad[phase] > -0.5);
}

#if 0
void TreePiece::checkin(){
  if(myDecomposer == NULL){
    myDecomposer = decomposerProxy.ckLocalBranch();
  }
  CkPrintf("[%d] checkin\n", thisIndex);
  myDecomposer->checkin();
}

void Decomposer::checkin(){
  numTreePiecesCheckedIn++;
  // +1 for self checkin(), since Decomposer::unshuffleParticles
  // (in which myNumTreePieces is set) may be called
  // after all local TreePieces have called Decomposer::checkin()
  // through TreePiece::acceptSortedParticles();
  CkPrintf("decomposer %d checked in %d/%d\n", CkMyPe(),
  numTreePiecesCheckedIn, myNumTreePieces);
  if(numTreePiecesCheckedIn == myNumTreePieces){
    numTreePiecesCheckedIn = 0;
    myNumTreePieces = -1;

    // return control to mainchare
    //contribute(callback);
  }
}
#endif

// Find the center of mass of the star particles.  This is needed for
// cooling_planet, so that gas particles know how far they are from the central
// star
void TreePiece::starCenterOfMass(const CkCallback& cb) {
    // Initialize sum of mass*position and mass.  In order to just contribute
    // one variable, contain both these values in a single array.
    //      dMassPos[0,1,2] = sum(m*{x,y,z})
    //      dMassPos[3] = sum(m)
    double dMassPos[4] = {0};

    // Loop over all particles to sum mass and mass*position for only star
    // particles
    for (unsigned int i = 0; i < myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i+1];

        if (TYPETest(p, TYPE_STAR)) {
            // Loop over x,y,z
            for (int j=0; j<3; ++j) {
                dMassPos[j] += p->mass * p->position[j];
            }
            // Add particle  mass
            dMassPos[3] += p->mass;
        }
    }
    contribute(4*sizeof(double), dMassPos, CkReduction::sum_double, cb);
}

// Get max values for diagnostics (gasoline's pkdCalcEandL maxima)
void TreePiece::calcMaxVals(const CkCallback& cb) {
  double dMax[EM_NMAX];
  for (int k = 0; k < EM_NMAX; ++k) dMax[k] = -DBL_MAX;
  dMax[EM_ALPHA] = 0.0;

  for(unsigned int i = 1; i <= myNumParticles; ++i) {
      GravityParticle *p = &myParticles[i];
      if (!TYPETest(p, TYPE_GAS)) continue;
      dMax[EM_RHOGAS] = max(dMax[EM_RHOGAS], p->fDensity);
#ifdef MHD
      Vector3D<double> B = BFromEvolved(p->B(), p->fDensity);
      double B2 = dot(B, B);
      if (B2 > 0.0) {
          double beta = 2.0*p->PoverRho2()*p->fDensity*p->fDensity/B2;
          dMax[EM_BETA] = max(dMax[EM_BETA], beta);
          dMax[EM_DIVBERR] = max(dMax[EM_DIVBERR],
                                 0.5*p->fBall*fabs(p->divB())/sqrt(B2));
          }
#endif
#ifdef CULLENALPHA
      dMax[EM_ALPHA] = max(dMax[EM_ALPHA], p->CullenAlpha());
#endif
#ifdef CHECKQUALITY
      dMax[EM_Q1] = max(dMax[EM_Q1], fabs(1.0 - p->Q0()));
      dMax[EM_Q2] = max(dMax[EM_Q2], 0.0);
      dMax[EM_E0] = max(dMax[EM_E0], sqrt(p->E0()*p->E0()/3.0));
      dMax[EM_Q4] = max(dMax[EM_Q4], sqrt(p->E1()*p->E1()/3.0));
#endif
  }
  contribute(EM_NMAX*sizeof(double), dMax, CkReduction::max_double, cb);
}

// Get min values for diagnostics: the minimum plasma beta
void TreePiece::calcMinVals(const CkCallback& cb) {
  double dMin[1];
  dMin[0] = DBL_MAX;

  for(unsigned int i = 1; i <= myNumParticles; ++i) {
      GravityParticle *p = &myParticles[i];
      if (!TYPETest(p, TYPE_GAS)) continue;
#ifdef MHD
      Vector3D<double> B = BFromEvolved(p->B(), p->fDensity);
      double B2 = dot(B, B);
      if (B2 > 0.0)
          dMin[0] = min(dMin[0], 2.0*p->PoverRho2()*p->fDensity*p->fDensity/B2);
#endif
  }
  contribute(1*sizeof(double), dMin, CkReduction::min_double, cb);
}

// Sum energies for diagnostics, with gasoline's pkdCalcEandL definitions:
// L and Llin are over the gas only, T, U, cm and vrms over all particles.
void TreePiece::calcEnergy(const CkCallback& cb) {
    double dSum[ES_NSUM];
    for (int k = 0; k < ES_NSUM; ++k) dSum[k] = 0.0;

    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i];
        double v2 = p->velocity.lengthSquared();
        dSum[ES_VRMS] += v2;
        dSum[ES_T] += 0.5*p->mass*v2;
        dSum[ES_U] += 0.5*p->mass*p->potential;
        dSum[ES_EVIR] += p->mass*dot(p->treeAcceleration, p->position);
        dSum[ES_MASS] += p->mass;
        dSum[ES_CMX] += p->mass*p->position.x;
        dSum[ES_CMY] += p->mass*p->position.y;
        dSum[ES_CMZ] += p->mass*p->position.z;
        if (!TYPETest(p, TYPE_GAS)) continue;

        Vector3D<double> L = p->mass*cross(p->position, p->velocity);
        dSum[ES_LX] += L.x;
        dSum[ES_LY] += L.y;
        dSum[ES_LZ] += L.z;
        dSum[ES_LLINX] += p->mass*p->velocity.x;
        dSum[ES_LLINY] += p->mass*p->velocity.y;
        dSum[ES_LLINZ] += p->mass*p->velocity.z;
        if (p->fDensity > 0.0) dSum[ES_VSYS] += p->mass/p->fDensity;
#ifdef SUPERBUBBLE
        /* Include hot phase energy */
        dSum[ES_ETH] += p->massHot()*p->uHot()+(p->mass-p->massHot())*p->u();
#else
        dSum[ES_ETH] += p->mass*p->u();
#endif
        dSum[ES_RHOGAS] += p->fDensity;
#ifdef MHD
        /* Recover physical B and psi/ch from the evolved variables. */
        Vector3D<double> B = BFromEvolved(p->B(), p->fDensity);
        double BClean = cleanFromEvolved(p->BClean(), p->fDensity);
        double B2 = dot(B, B);
        dSum[ES_EMAG] += 0.5*p->mass*B2/p->fDensity;
        dSum[ES_ECLEAN] += 0.5*p->mass*BClean*BClean/p->fDensity;
#ifdef MHD_ENERGYDEBUG
        dSum[ES_EDEBUG] += p->eDebug();
#endif
        if (B2 > 0.0) {
            dSum[ES_B2] += B2;
            dSum[ES_BETA] += 2.0*p->PoverRho2()*p->fDensity*p->fDensity;
            dSum[ES_DIVBERR] += 0.5*p->fBall*fabs(p->divB())/sqrt(B2);
            }
        if (p->fDensity > 0.0) {
            double V = p->mass/p->fDensity;
            dSum[ES_VDIVB] += V*p->divB();
            dSum[ES_MWX] -= V*B.x*B.y;
            dSum[ES_MWY] -= V*B.y*B.z;
            dSum[ES_MWZ] -= V*B.z*B.x;
            dSum[ES_RSX] += V*B.x;
            dSum[ES_RSY] += V*B.y;
            dSum[ES_RSZ] += V*B.z;
            dSum[ES_HCROSS] += V*dot(B, p->velocity);
            }
#endif
#ifdef CULLENALPHA
        dSum[ES_ALPHA] += p->CullenAlpha();
#endif
#ifdef CHECKQUALITY
        dSum[ES_Q1] += fabs(1.0 - p->Q0());
        // ES_Q2 is gasoline's |1 - Q0_proxy|, and its Q0_proxy is always 1.
        dSum[ES_E0] += sqrt(p->E0()*p->E0()/3.0);
        dSum[ES_Q4] += sqrt(p->E1()*p->E1()/3.0);
#endif
        dSum[ES_S] += p->mass*log(p->PoverRho2()*pow(p->fDensity,2.0-5./3.));
        if (p->c() > 0.0) dSum[ES_RMSMACH] += v2/(p->c()*p->c());
        if (p->fDensity > 0.0)
            dSum[ES_SE] += 0.5*(p->mass/p->fDensity)*dot(p->curlv(), p->curlv());
#ifdef SPIN
        dSum[ES_LERRX] += p->mass*p->Lerr().x;
        dSum[ES_LERRY] += p->mass*p->Lerr().y;
        dSum[ES_LERRZ] += p->mass*p->Lerr().z;
#endif
    }
    contribute(ES_NSUM*sizeof(double), dSum, CkReduction::sum_double, cb);
}

#include "physconst.h"

void TreePiece::kick(int iKickRung, double dDelta[MAXRUNG+1],
		     int bClosing, int bNeedVPred, int bGasIsothermal,
		     double dMaxEnergy, double duDelta[MAXRUNG+1],
		     double gammam1, double dThermalCondSatCoeff,
		     double dMultiPhaseMaxTime, double dMultiPhaseMinTemp,
		     double dEvapCoeff, int nSmooth, const CkCallback& cb) {
  kickParticles(iKickRung, dDelta, bClosing, bNeedVPred, bGasIsothermal,
                dMaxEnergy, duDelta, gammam1, dThermalCondSatCoeff,
                dMultiPhaseMaxTime, dMultiPhaseMinTemp, dEvapCoeff, nSmooth);
  contribute(cb);
}

#ifdef HYPCOND
/// The heat flux Q after a time dt of relaxing to the target -kappa grad u
/// of p's last pressure pass in the time fTauCond, exact for that target:
/// stable for any dt, and Q is the target where fTauCond << dt.  A Q that
/// points up the temperature gradient starts again from zero.
static inline Vector3D<double> relaxQCond(GravityParticle *p,
                                          const Vector3D<double> &Q, double dt)
{
    const double f = p->fTauCond() > 0.0 ? exp(-dt/p->fTauCond()) : 0.0;
    if (dot(Q, p->QCondTarget()) < 0.0) return (1.0 - f)*p->QCondTarget();
    return p->QCondTarget() + f*(Q - p->QCondTarget());
}
#endif

/// @brief The particle loop of kick()
void TreePiece::kickParticles(int iKickRung, const double dDelta[MAXRUNG+1],
		     int bClosing, // Are we at the end of a timestep
		     int bNeedVPred, // do we need to update vpred
		     int bGasIsothermal, // Isothermal EOS
             double dMaxEnergy, // Maximum internal energy of gas.
		     const double duDelta[MAXRUNG+1], // dts for energy
             double gammam1, // Adiabatic index - 1
             double dThermalCondSatCoeff, //Saturated conduction coefficient
             double dMultiPhaseMaxTime, //Maximum time to stay multiphase
             double dMultiPhaseMinTemp, //Minimum temperature to stay multiphase
             double dEvapCoeff, //Thermal evaporation coefficient
             int nSmooth) { // CORRPARTITION: for the fBall of the closing kick
  // LBTurnInstrumentOff();
  forRungRanges(iKickRung, [&](int iFirst, int iLast, GenericTreeNode *) {
  for(int i = iFirst; i <= iLast; ++i) {
      GravityParticle *p = &myParticles[i];
      if(p->rung >= iKickRung) {

#ifdef COLLISION
      if(TYPETest(p, TYPE_DARK)) {
	      if(bClosing) { // update predicted quantities to end of step
		  p->vPred() = p->velocity
		      + dDelta[p->rung]*p->treeAcceleration;
          } else {
              p->vPred() = p->velocity;
              }
          }
#endif

	  if(bNeedVPred && TYPETest(p, TYPE_GAS)) {
	      if(bClosing) { // update predicted quantities to end of step
		  p->vPred() = p->velocity
		      + dDelta[p->rung]*p->treeAcceleration;
		  glassDamping(p->vPred(), dDelta[p->rung], dGlassDamper);
		  if(!bGasIsothermal) {
#ifndef COOLING_NONE
                      CkAssert(p->u() < LIGHTSPEED*LIGHTSPEED/dm->Cool->dErgPerGmUnit);
                      CkAssert(p->uPred() < LIGHTSPEED*LIGHTSPEED/dm->Cool->dErgPerGmUnit);
#ifdef CORRPARTITION_ENTROPY_CLEANING
                      {
                              p->sErr() +=  log(1.0 + p->duErrDot()*duDelta[p->rung]/p->u());
                              p->sErrPred() = p->sErr();
                              p->u() += p->duErrDot()*duDelta[p->rung];
			      p->uPred() = p->u();
                      }
#endif
		      p->u() = p->u() + p->uDot()*duDelta[p->rung];
		      if (p->u() < 0) {
			  double uold = p->u() - p->uDot()*duDelta[p->rung];
			  p->u() = uold*exp(p->uDot()*duDelta[p->rung]/uold);
			  }
                      CkAssert(p->u() < LIGHTSPEED*LIGHTSPEED/dm->Cool->dErgPerGmUnit);
                      CkAssert(p->uPred() < LIGHTSPEED*LIGHTSPEED/dm->Cool->dErgPerGmUnit);
#else /* COOLING_NONE */
		      p->u() += p->PdV()*duDelta[p->rung];
		      if (p->u() < 0) {
			  double uold = p->u() - p->PdV()*duDelta[p->rung];
			  p->u() = uold*exp(p->PdV()*duDelta[p->rung]/uold);
			  }
#endif /* COOLING_NONE */
                      if(p->u() > dMaxEnergy)
                          p->u() = dMaxEnergy;
		      p->uPred() = p->u();
#ifdef SUPERBUBBLE
              /*
               * Calculate the rate of internal evaporation for multiphase particles
               */
              p->uHot() = p->uHot() + p->uHotDot()*duDelta[p->rung];
              if (p->uHot() < 0) { // Update the hot phase energy
                  double uold = p->uHot() - p->uHotDot()*duDelta[p->rung];
                  p->uHot() = uold*exp(p->uHotDot()*duDelta[p->rung]/uold);
              }
              p->uHotPred() = p->uHot();
              double fDensity=0;
              double ph = p->fBall*0.5;
              double frac = p->massHot()/p->mass;
              double PoverRho = gammam1*(p->uHotPred()*frac+p->uPred()*(1-frac));
              if (p->uHot() != 0)
              {
                 fDensity = p->fDensity*PoverRho/(gammam1*p->uHot()); /* Density of bubble part of particle */
                 if (p->cpHotInit()) {
                     double E = p->uHot();
                     double TpNC = CoolCodeEnergyToTemperature(dm->Cool, &p->CoolParticle(), p->uHot(),
#ifdef COOLING_GRACKLE
                                                               fDensity, /* GRACKLE needs density */
#endif
                                                               p->fMetals());
                     CoolInitEnergyAndParticleData(dm->Cool, &p->CoolParticleHot(), &E, fDensity, TpNC, p->fMetals());
                     p->cpHotInit() = 0;
                 }
              }
              double upnc52, up52, massFlux;
              upnc52 = pow(p->uHotPred(), 2.5);
              up52 = pow(p->uPred(), 2.5);
              double fFactor = duDelta[p->rung]*dEvapCoeff*ph*3.1415;
              /* The Saturation Coefficient S is related to the evaporation Coefficient C by:
               * C_{saturation} = \frac{6}{25}S \rho c_s h
               */
              double massFluxSat = 0.24*(duDelta[p->rung]*dThermalCondSatCoeff*fDensity*sqrt((gammam1+1.0)*PoverRho)*ph*ph*3.1415);
              if (p->uHotPred() > 0) CkAssert(massFluxSat > 0);
              massFlux = fFactor*(upnc52-up52);
              massFlux = (massFlux < massFluxSat ? massFlux : massFluxSat);
              /*
               * Make sure that the flow is in the right direction
               * If all the mass becomes hot, switch to being single-phase
               */
              if(bGasCooling && (massFlux > 0)) {
                  if(dMultiPhaseMaxTime > 0 && p->massHot() < (0.5*p->mass)) {
                      double massFluxMin = duDelta[p->rung]*p->mass/dMultiPhaseMaxTime;
                      massFlux = (massFlux > massFluxMin ? massFlux : massFluxMin);
                  }
                  if(massFlux > (p->mass-p->massHot())) {
                      p->uPred() = (p->uPred()*(p->mass-p->massHot()) + p->uHotPred()*p->massHot())/p->mass;
                      p->u() = (p->u()*(p->mass-p->massHot()) + p->uHot()*p->massHot())/p->mass;
                      p->uDot() = (p->uDot()*(p->mass-p->massHot()) + p->uHotDot()*p->massHot())/p->mass;
                      p->fESNrate() *= p->massHot()/p->mass; //scaled uDot()
                      p->massHot() = 0;
                      p->uHot() = 0;
                      p->uHotDot() = 0;
                      p->uHotPred() = 0;
                      p->CoolParticle() = p->CoolParticleHot();
                      p->cpHotInit() = 0;
                  }
                  else {
                      p->uHotPred() = (p->uPred()*massFlux + p->uHotPred()*p->massHot())/(massFlux+p->massHot());
                      p->uHot() = (p->u()*massFlux + p->uHot()*p->massHot())/(massFlux+p->massHot());
                      p->fESNrate() *= p->massHot()/(p->massHot()+massFlux);
                      p->massHot() += massFlux;
                      CkAssert(p->massHot() >= 0);
                      CkAssert(p->uPred() >= 0);
                      CkAssert(p->uHotPred() >= 0);
                      CkAssert(p->u() >= 0);
                      CkAssert(p->uHot() >= 0);
                  }
              }
               /*
                * No sense in keeping the noncooling mass around if it is much colder than the regular mass
                */
              else if (p->uPred() > p->uHotPred() && p->uHotPred() > 0) { 
                      p->uPred() = (p->uPred()*(p->mass-p->massHot()) + p->uHotPred()*p->massHot())/p->mass;
                      p->u() = (p->u()*(p->mass-p->massHot()) + p->uHot()*p->massHot())/p->mass;
                      p->uDot() = (p->uDot()*(p->mass-p->massHot()) + p->uHotDot()*p->massHot())/p->mass;
                      p->fESNrate() *= p->massHot()/p->mass;
                      p->massHot() = 0;
                      p->uHot() = 0;
                      p->uHotDot() = 0;
                      p->uHotPred() = 0;
                      p->CoolParticle() = p->CoolParticleHot();
                      p->cpHotInit() = 0;
              }
              if(p->uHotPred() > 0) {
                  double TpNC = CoolCodeEnergyToTemperature(dm->Cool, &p->CoolParticleHot(), p->uHotPred(),
#ifdef COOLING_GRACKLE
                                                            fDensity, /* GRACKLE needs density */
#endif
                                                            p->fMetals());
                  if(TpNC < dMultiPhaseMinTemp)//Check to make sure the hot phase is still actually hot
                  {
                     p->uPred() = (p->uPred()*(p->mass-p->massHot()) + p->uHotPred()*p->massHot())/p->mass;
                     p->u() = (p->u()*(p->mass-p->massHot()) + p->uHot()*p->massHot())/p->mass;
                     p->uDot() = (p->uDot()*(p->mass-p->massHot()) + p->uHotDot()*p->massHot())/p->mass;
                     p->fESNrate() *= p->massHot()/p->mass;
                     p->massHot() = 0;
                     p->uHot() = 0;
                     p->uHotDot() = 0;
                     p->uHotPred() = 0;
                     p->CoolParticle() = p->CoolParticleHot();
                     p->cpHotInit() = 0;
                  }
              }
                  
#endif
		      }
#ifdef CORRPARTITION
      p->fDensity0() = densityStep(p->fDensity0(), p->fDivv_PdV(),
                                   duDelta[p->rung]);
      p->fDensity = p->fDensity0();
      // fBall follows the new fDensity, as updatefBall() sets it: the
      // timestep adjust and outputs read it before the next doSph()
      p->fBall = corrPartitionBall(p->mass, p->fDensity, nSmooth);
#endif
#ifdef MHD
      p->B() +=  p->BDot()*duDelta[p->rung];
      p->BPred() = p->B();
      p->BClean() +=  p->BCleanDot()*duDelta[p->rung];
      p->BCleanPred() = p->BClean();
#ifdef MHD_ENERGYDEBUG
      p->eDebug() += p->eDebugRate()*duDelta[p->rung];
#endif
#endif
#ifdef HYPCOND
      p->QCond() = relaxQCond(p, p->QCond(), duDelta[p->rung]);
      p->QCondPred() = p->QCond();
#endif
#ifdef SPIN
     p->Lerr() += p->LerrDot()*duDelta[p->rung];
     p->LerrPred() = p->Lerr();
#endif
#ifdef DIFFUSION
		  p->fMetals() += p->fMetalsDot()*duDelta[p->rung];
		  p->fMetalsPred() = p->fMetals();
		  p->fMFracOxygen() += p->fMFracOxygenDot()*duDelta[p->rung];
		  p->fMFracOxygenPred() = p->fMFracOxygen();
		  p->fMFracIron() += p->fMFracIronDot()*duDelta[p->rung];
		  p->fMFracIronPred() = p->fMFracIron();
#endif
		  }
	      else {	// predicted quantities are at the beginning
			// of step
		  p->vPred() = p->velocity;
		  if(!bGasIsothermal) {
		      p->uPred() = p->u();
#ifdef CORRPARTITION_ENTROPY_CLEANING
                      {
                              p->sErrPred() = p->sErr();
                              p->sErr()     +=  log(1.0 + p->duErrDot()*duDelta[p->rung]/p->u()); 
                              p->u()        += p->duErrDot()*duDelta[p->rung];
                      }
#endif
#ifndef COOLING_NONE
		      p->u() += p->uDot()*duDelta[p->rung];
		      if (p->u() < 0) {
			  double uold = p->u() - p->uDot()*duDelta[p->rung];
			  p->u() = uold*exp(p->uDot()*duDelta[p->rung]/uold);
			  }
#else /* COOLING_NONE */
		      p->u() += p->PdV()*duDelta[p->rung];
		      if (p->u() < 0) {
			  double uold = p->u() - p->PdV()*duDelta[p->rung];
			  p->u() = uold*exp(p->PdV()*duDelta[p->rung]/uold);
			  }
#endif /* COOLING_NONE */
#ifdef SUPERBUBBLE
              // update hot phase temperatures.
		      p->uHotPred() = p->uHot();
		      p->uHot() = p->uHot() + p->uHotDot()*duDelta[p->rung];
              if (p->cpHotInit()) {
	         /* The hot phase needs a minimum energy to prevent the
                  * inferred density to become very large */
                 if(p->uHot() < U_FLOOR(dm->Cool))
                     p->uHot() = U_FLOOR(dm->Cool);
                 double E = p->uHot();
                 CkAssert(E > 0.0);
                 double frac = p->massHot()/p->mass;
                 double PoverRho = gammam1*(p->uHotPred()*frac+p->uPred()*(1-frac));
                 double fDensity = p->fDensity*PoverRho/(gammam1*p->uHot()); /* Density of bubble part of particle */
                 double TpNC = CoolCodeEnergyToTemperature(dm->Cool, &p->CoolParticle(), p->uHot(),
#ifdef COOLING_GRACKLE
                                                           fDensity, /* GRACKLE needs density */
#endif
                                                           p->fMetals());
                 CoolInitEnergyAndParticleData(dm->Cool, &p->CoolParticleHot(), &E, fDensity, TpNC, p->fMetals());
                 p->cpHotInit() = 0;
              }
		      if (p->uHot() < 0) {
			  double uold = p->uHot() - p->uHotDot()*duDelta[p->rung];
			  CkAssert(uold > 0);
			  p->uHot() = uold*exp(p->uHotDot()*duDelta[p->rung]/uold);
			  }
#endif
		      }
#ifdef CORRPARTITION
        // opening kick: save predicted density, advance fDensity0 forward
        p->fDensity = p->fDensity0();
        p->fDensity0() = densityStep(p->fDensity0(), p->fDivv_PdV(),
                                     duDelta[p->rung]);
#endif
#ifdef MHD
        p->BPred() = p->B();
        p->B() +=  p->BDot()*duDelta[p->rung];
        p->BCleanPred() = p->BClean();
        p->BClean() +=  p->BCleanDot()*duDelta[p->rung];
#ifdef MHD_ENERGYDEBUG
        p->eDebug() += p->eDebugRate()*duDelta[p->rung];
#endif
#endif
#ifdef HYPCOND
        p->QCondPred() = p->QCond();
        p->QCond() = relaxQCond(p, p->QCond(), duDelta[p->rung]);
#endif
#ifdef SPIN
     p->LerrPred() = p->Lerr();
     p->Lerr() += p->LerrDot()*duDelta[p->rung];
#endif
#ifdef DIFFUSION
		  p->fMetalsPred() = p->fMetals();
		  p->fMetals() += p->fMetalsDot()*duDelta[p->rung];
		  p->fMFracOxygenPred() = p->fMFracOxygen();
		  p->fMFracOxygen() += p->fMFracOxygenDot()*duDelta[p->rung];
		  p->fMFracIronPred() = p->fMFracIron();
		  p->fMFracIron() += p->fMFracIronDot()*duDelta[p->rung];
#endif
		  }
	      CkAssert(p->u() >= 0.0);
	      CkAssert(p->uPred() >= 0.0);
#ifndef COOLING_NONE
              if(bGasCooling) {
                  CkAssert(p->u() < LIGHTSPEED*LIGHTSPEED/dm->Cool->dErgPerGmUnit);
                  CkAssert(p->uPred() < LIGHTSPEED*LIGHTSPEED/dm->Cool->dErgPerGmUnit);
              }
#endif
	      }
	  p->velocity += dDelta[p->rung]*p->treeAcceleration;
	  glassDamping(p->velocity, dDelta[p->rung], dGlassDamper);
#ifdef FDM
	  if(TYPETest(p, TYPE_DARK))   // bFDMDiss energy (0 otherwise), dt as u
	      p->fdmE += duDelta[p->rung]*p->fdmEDot;
#endif
	  }
      }
  });
}

void TreePiece::initAccel(int iKickRung, const CkCallback& cb) 
{
    forRungRanges(iKickRung, [&](int iFirst, int iLast, GenericTreeNode *) {
    for(int i = iFirst; i <= iLast; ++i) {
	if(myParticles[i].rung >= iKickRung) {
	    myParticles[i].treeAcceleration = 0;
	    myParticles[i].potential = 0;
	    myParticles[i].dtGrav = 0;
	    }
	}
    });

    bBucketsInited = true;
    contribute(cb);
    }

#ifdef COOLING_MOLECULARH
void TreePiece::distribLymanWerner(const CkCallback& cb) 
{
  /*copied more or less from startOctTreeBuild*/
  LocalTreeTraversal traversal;
  LocalLymanWernerDistributor localLymanWernerDistributor(this);
  traversal.dft(root,&localLymanWernerDistributor,0);
  contribute(cb);
}
#endif/*COOLING_MOLECULARH*/

/**
 * Adjust timesteps of active particles.
 * @param iKickRung The rung we are on.
 * @param bCollStep Check to see if particle rungs have already
 *                  been set by collider search
 * @param bEpsAccStep Use sqrt(eps/acc) timestepping
 * @param bEpsAccH Gas: use h alone instead of min(h, eps) in it
 * @param bGravStep Use sqrt(r^3/GM) timestepping
 * @param bKepStep Use stepping based on peri distance to central star
 * @param bSphStep Use Courant condition
 * @param dEta Factor to use in determing timestep
 * @param dEtaCourant Courant factor to use in determing timestep
 * @param dEtauDot Factor to use in uDot based timestep
 * @param dDiffCoeff Diffusion coefficent
 * @param dEtaDiffusion Factor to use in diffusion based timestep
 * @param dDelta Base timestep
 * @param dAccFac Acceleration scaling for cosmology
 * @param dCosmoFac Cosmo scaling for Courant
 * @param dhMinOverSoft minimum smoothing parameter.
 * @param dResolveJeans multiple of Jeans length to be resolved.
 * @param bDoGas We are calculating gas forces.
 * @param cb Callback function reduces currrent maximum rung
 */
#ifdef COLLISION
void TreePiece::adjust(int iKickRung, int bCollStep, int bEpsAccStep, int bEpsAccH,
               int bGravStep, int bKepStep, int bSphStep,
               double dEta, double dEtaCourant,
               double dEtauDot, double dDiffCoeff, double dEtaDiffusion,
		       double dDelta, double dAccFac,
		       double dCosmoFac, double dhMinOverSoft,
                       double dResolveJeans,
		       double dFDMDtFac,
		       int bDoGas,
		       const CkCallback& cb)
#else
void TreePiece::adjust(int iKickRung, int bEpsAccStep, int bEpsAccH,
               int bGravStep, int bSphStep,
               double dEta, double dEtaCourant,
               double dEtauDot, double dDiffCoeff, double dEtaDiffusion,
		       double dDelta, double dAccFac,
		       double dCosmoFac, double dhMinOverSoft,
                       double dResolveJeans,
		       double dFDMDtFac,
		       int bDoGas,
		       const CkCallback& cb)
#endif
{

  int iCurrMaxRung = 0;
  int nMaxRung = 0;  // number of particles in maximum rung
  int iCurrMaxRungGas = 0;
  
  forRungRanges(iKickRung, [&](int iFirst, int iLast, GenericTreeNode *node) {
  int iMaxNewRung = 0;
  for(int i = iFirst; i <= iLast; ++i) {
    GravityParticle *p = &myParticles[i];
    if (TYPETest(p, TYPE_DELETED)) continue;

    if(p->rung >= iKickRung) {
      double dTIdeal = dDelta;
      double dTGrav, dTCourant, dTEdot, dTCond, uTotDot, ph;
      if(bEpsAccStep) {
         CkMustAssert(p->soft > 0, "Cannot use bEpsAccStep with zero softening length particle\n");
	  double acc = dAccFac*p->treeAcceleration.length();
	  double dt;
	  // Set gas timestep based on SPH smoothing alone (bEpsAccH),
	  // or on the smaller of SPH smoothing and gravity softening.
	  if(bDoGas && p->isGas() && bEpsAccH) {
	      dt = dEta*sqrt(0.5*p->fBall/acc);
	      }
	  else if(bDoGas && p->isGas() && dhMinOverSoft < 1
	     && p->fBall < 2.0*p->soft) {
	      if(p->fBall > 2.0*dhMinOverSoft*p->soft)
		  dt = dEta*sqrt(0.5*p->fBall/acc);
	      else
		  dt = dEta*sqrt(dhMinOverSoft*p->soft/acc);
	      }
	  else
	      dt = dEta*sqrt(p->soft/acc);
          dTGrav = dt;
	  if(dt < dTIdeal)
	      dTIdeal = dt;
	  }
      if(bGravStep) {
	  double dt = dEta/sqrt(dAccFac*p->dtGrav);
	  if(dt < dTIdeal)
	      dTIdeal = dt;
	  }
#ifdef COLLISION
      if(bKepStep) {
	  double dt = dEta/sqrt(dAccFac*p->dtKep);
	  if(dt < dTIdeal)
	      dTIdeal = dt;
	  }
#endif
      if(bSphStep && TYPETest(p, TYPE_GAS)) {
	  double dt;
	  ph = 0.5*p->fBall;
#ifdef DTADJUST
	  dt = p->dtNew();
	  p->dtNew() = FLT_MAX;
#else	  
	  if (p->mumax() > 0.0)
	      dt = dEtaCourant*dCosmoFac*(ph/(p->vSig() + 0.6*(p->vSig() + 2*p->mumax())));
	  else
	      dt = dEtaCourant*dCosmoFac*(ph/(1.6*p->vSig()));
#endif
          dTCourant = dt;
	  if(dt < dTIdeal)
	      dTIdeal = dt;

#ifdef DTADJUST
          {
              double uTotDot, dtExtrap;
    
#ifndef COOLING_NONE
              uTotDot = p->uDot();
#else
              uTotDot = p->PdV();
#endif
#ifdef SUPERBUBBLE
        double x = p->massHot()/p->mass;
        uTotDot = p->uHotDot()*x+p->uDot()*(1-x);
#endif
              if (uTotDot > 0) { // Extrapolate Courant time to end of
                                 // timestep.
                  dtExtrap = (dEtaCourant*dCosmoFac*2/1.6)
                      *sqrt(p->fBall*p->fBall*0.25
                            /(4*(p->vSig()*p->vSig() + GAMMA_NONCOOL*uTotDot*dTIdeal)));
                  if (dtExtrap < dTIdeal) dTIdeal = dtExtrap;
              }
          }
#endif

	  if (dEtauDot > 0.0 && p->PdV() < 0.0) { /* Prevent rapid adiabatic cooling */
	      assert(p->PoverRho2() > 0.0);
	      // The energy of the Jeans floor plus that of the gas, as in
	      // gasoline: the floor keeps it positive when cooling drives
	      // u to 0.
              double dPoverRhoJeans = PoverRhoFloorJeans(dResolveJeans, p);
              double uEff = dPoverRhoJeans/(gammaJeans(p)-1) + p->u();
#ifdef SUPERBUBBLE
              uEff += p->massHot()/p->mass*(p->uHot() - p->u());
#endif
	      dt = dEtauDot*uEff/fabs(p->PdV());
	      if (dt < dTIdeal) 
		  dTIdeal = dt;
	      }
          dTEdot = dt;
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
          /* The density is integrated from fDivv_PdV (rho div v): keep its
           * change over one step below a quarter, as gasoline does. */
          if (fabs(p->fDivv_PdV()) > 0.0) {
              double dtRho = 0.25*p->fDensity/fabs(p->fDivv_PdV());
              if (dtRho < dTIdeal) dTIdeal = dtRho;
          }
#endif
#ifdef SUPERBUBBLE
    /* Prevent rapid overconduction */
    if (p->fThermalCond() > 0 || (p->diff() > 0 && dDiffCoeff > 0)) {
#ifdef HYPCOND
        /* the direct part's kappa/rho; for the flux, h times its signal
         * speed sqrt(kappa/(rho tau)) */
        const double kappaDir = p->fThermalCondDir(dCosmoFac);
        const double kappaFlux = p->fThermalCond() - kappaDir;
        const double dCond = std::max(kappaDir/p->fDensity,
            kappaFlux > 0.0 && p->fTauCond() > 0.0
                ? ph*sqrt(kappaFlux/(p->fDensity*p->fTauCond())) : 0.0);
#else
        const double dCond = p->fThermalCond()/p->fDensity;
#endif
        dt = dEtaDiffusion*ph*ph/(dDiffCoeff*p->diff() + dCond);
        dTCond = dt;
        if (dt < dTIdeal) dTIdeal = dt;
    }
#else
#ifdef DIFFUSION
	  /* h^2/(2.77Q) Linear stability from Brookshaw */
	  if (p->diff() > 0 && dDiffCoeff > 0) {
	      dt = dEtaDiffusion*ph*ph/(dDiffCoeff*p->diff());  
	      if (dt < dTIdeal) dTIdeal = dt;
	      }
#endif
          dTEdot = dt;
#endif
	  }
      // FDM quantum pressure: omega = hbar k^2/2m, dt = dFDMDtFac h^2
      if (dFDMDtFac > 0.0 && TYPETest(p, TYPE_DARK)) {
          double dt = dFDMDtFac*0.25*p->fBall*p->fBall;
          if (dt < dTIdeal) dTIdeal = dt;
          }

#ifdef COLLISION
      if (bCollStep) dTIdeal = RungToDt(dDelta, p->rung);
#endif

      int iNewRung = DtToRung(dDelta, dTIdeal);
      if(iNewRung > 29) {
	CkError("Small timestep dt: %g, soft: %g, accel: %g\n", dTIdeal, p->soft,
		p->treeAcceleration.length());
	if(p->isGas())
		CkError("Small gas dt: %g, dtgrav: %g, dtcourant: %g, dtEdot: %g dtCond: %g mass: %g\n",
			dTIdeal, dTGrav, dTCourant, dTEdot, dTCond, p->mass);
#ifdef SUPERBUBBLE
        CkError("Cond props dEtaDiffusion: %g ph: %g dDiffCoeff: %g diff %g fThermalCond %g fDensity: %g\n", 
                dEtaDiffusion, ph, dDiffCoeff, p->diff(), p->fThermalCond(), p->fDensity);
        CkError("Cond2 props dEtaCourant: %g dCosmoFac: %g c: %g uTotDot: %g mass: %g massHot: %g uDot: %g uHotDot: %g dt %g\n", dEtaCourant, 
                dCosmoFac, p->c(), uTotDot, p->mass, p->massHot(), p->uDot(), p->uHotDot(), p->dt);
#endif
	}
      if(iNewRung > MAXRUNG) {
	CkError("dt: %g, soft: %g, accel: %g\n", dTIdeal, p->soft,
		p->treeAcceleration.length());
	CkAbort("Timestep too small");
	}
      if(iNewRung < iKickRung) iNewRung = iKickRung;
      if(iNewRung > iCurrMaxRung) {
	  iCurrMaxRung = iNewRung;
	  nMaxRung = 1;
	  }
      else if(iNewRung == iCurrMaxRung)
	  nMaxRung++;
      if(iNewRung > iCurrMaxRungGas && myParticles[i].isGas())
          iCurrMaxRungGas = iNewRung;
      if(iNewRung > iMaxNewRung) iMaxNewRung = iNewRung;
      myParticles[i].rung = iNewRung;
#ifdef NEED_DT
      myParticles[i].dt = dTIdeal;
#endif
    }
  }
  raiseRungBounds(node, iMaxNewRung);
  });
  // Pack into array for reduction
  int64_t newcount[3];
  newcount[0] = iCurrMaxRung;
  newcount[1] = nMaxRung;
  newcount[2] = iCurrMaxRungGas;
  contribute(3*sizeof(int64_t), newcount, max_count, cb);
}

void TreePiece::truncateRung(int iCurrMaxRung, const CkCallback& cb) {
    truncateRungParticles(iCurrMaxRung);
    contribute(cb);
    }

void TreePiece::truncateRungParticles(int iCurrMaxRung) {
    forRungRanges(iCurrMaxRung + 1, [&](int iFirst, int iLast, GenericTreeNode *) {
    for(int i = iFirst; i <= iLast; ++i) {
	GravityParticle *p = &myParticles[i];
	if(p->rung > iCurrMaxRung)
	    p->rung--;
	CkAssert(p->rung <= iCurrMaxRung);
	}
    });
    }

/// @brief Set all particles to the same timestep, if appropriate
///
/// @param iCurrMaxRung The rung to set particle timesteps
/// @param iKickRung    Timesteps can only be modified when being kicked
/// @param cb           Callback when complete.
///
void TreePiece::SingleStep(int iCurrMaxRung, int iKickRung,
                           const CkCallback &cb)
{
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i];
        if(p->rung >= iKickRung)
            p->rung = iCurrMaxRung;
        }
    // The rungs went up: the bucket rung bounds as adjust() raises them
    if(bRungBounds)
        for(unsigned int j = 0; j < numBuckets; ++j)
            raiseRungBounds(bucketList[j], iCurrMaxRung);
    raiseRungBounds(NULL, iCurrMaxRung);
    contribute(cb);
}

void TreePiece::rungStats(const CkCallback& cb) {
  int64_t nInRung[MAXRUNG+1];

  for(int iRung = 0; iRung <= MAXRUNG; iRung++) nInRung[iRung] = 0;
  for(unsigned int i = 1; i <= myNumParticles; ++i) {
    nInRung[myParticles[i].rung]++;
  }
  contribute((MAXRUNG+1)*sizeof(int64_t), nInRung, CkReduction::sum_long, cb);
}

void TreePiece::countActive(int activeRung, const CkCallback& cb) {
  int64_t nActive[2];
  countActiveParticles(activeRung, nActive);
  contribute(2*sizeof(int64_t), nActive, CkReduction::sum_long, cb);
}

/// @brief Count the active particles (nActive[0]) and active gas
/// (nActive[1]) of this piece, and keep the first count.
void TreePiece::countActiveParticles(int activeRung, int64_t nActive[2]) {
  nActive[0] = nActive[1] = 0;
  if(activeRung == 0){
      nActive[0] = myNumParticles;
      nActive[1] = myNumSPH;
  }
  else if(activeRung == PHASE_FEEDBACK) {
      nActive[0] = myNumSPH + myNumStar;
  }
  else{
      forRungRanges(activeRung, [&](int iFirst, int iLast, GenericTreeNode *) {
      for(int i = iFirst; i <= iLast; ++i) {
          if(myParticles[i].rung >= activeRung) {
              nActive[0]++;
              if(TYPETest(&myParticles[i], TYPE_GAS)) {
                  nActive[1]++;
              }
          }
      }
      });
  }
  myNumActiveParticles = nActive[0];
}

void TreePiece::countType(int iType, const CkCallback& cb) {
  int nCount = 0;

  for(unsigned int i = 1; i <= myNumParticles; ++i) {
      if(TYPETest(&myParticles[i], iType)) {
	  nCount++;
	  }
      }
  contribute(sizeof(int), &nCount, CkReduction::sum_int, cb);
}

///
/// @brief Look for gas particles reporting small new timesteps and
/// move their timesteps down, appropriately adjusting
/// predicted quantities.
///
/// @param iRung        Current rung
/// @param dDelta       Base timestep for rungs.
/// @param dDeltaThresh Threshold timestep to adjust timestep.
///
void TreePiece::emergencyAdjust(int iRung, double dDelta, double dDeltaThresh,
				const CkCallback &cb)
{
    int nUn = emergencyAdjustParticles(iRung, dDelta, dDeltaThresh);
    contribute(sizeof(nUn), &nUn, CkReduction::sum_int, cb);
}

/// @brief The particle loop of emergencyAdjust(); returns the number of
/// adjusted particles.
int TreePiece::emergencyAdjustParticles(int iRung, double dDelta,
                                        double dDeltaThresh)
{
#ifdef DTADJUST
    CkAssert(dDeltaThresh < dDelta);
    int nUn = 0;        	// count of adjusted particles

    forGasRanges([&](int iFirst, int iLast, GenericTreeNode *node) {
      int iRaised = 0;
      for(int i = iFirst; i <= iLast; ++i) {
        GravityParticle *p = &myParticles[i];
        if(p->isGas() && p->rung < iRung && p->dtNew() < dDeltaThresh) {
            nUn++;
            p->dt = p->dtNew();
            int iTempRung = DtToRung(dDelta, p->dt);
            CkAssert(iTempRung > iRung);
            CkMustAssert(iTempRung <= MAXRUNG, "Timestep too small");
            p->rung = iTempRung;
            if(iTempRung > iRaised) iRaised = iTempRung;
            /* UnKick -- revert to predicted values -- low order, non
               symplectic :( */  

            p->velocity = p->vPred();
            p->u() = p->uPred();
#ifdef SUPERBUBBLE
            p->uHot() = p->uHotPred();
#endif
#ifdef CORRPARTITION
	p->fDensity0() = p->fDensity;
#endif
#ifdef MHD
        p->B() = p->BPred();
        p->BClean() = p->BCleanPred();
#endif
#ifdef HYPCOND
        p->QCond() = p->QCondPred();
#endif
#ifdef SPIN
	p->Lerr() = p->LerrPred();
#endif
#ifdef DIFFUSION
            p->fMetals() = p->fMetalsPred();
            p->fMFracOxygen() = p->fMFracOxygenPred();
            p->fMFracIron() = p->fMFracIronPred();
#endif
            }
        }
      raiseRungBounds(node, iRaised);
      });
    return nUn;
#else
    CkAbort("emergency adjust called without DTADJUST defined");
    return 0;
#endif
}

/// @brief assign domain number to each particle for diagnostic
void TreePiece::assignDomain(const CkCallback &cb)
{
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        myParticles[i].interMass = thisIndex;
	}
    contribute(cb);
    }

void TreePiece::drift(double dDelta,  // time step in x containing
				      // cosmo scaling
		      int bNeedVpred, // Update predicted velocities
		      int bGasIsothermal, // Isothermal EOS
		      double dvDelta, // time step in v containing
				      // cosmo scaling
		      double duDelta, // time step for internal energy
		      int nGrowMass,  // GrowMass particles are locked
				      // in place
		      bool buildTree, // is a treebuild happening before the
				      // next drift?
                      double dMaxEnergy, // Maximum internal energy of gas.
		      const CkCallback& cb) {
  const DriftArgs d = {dDelta, dvDelta, duDelta, dMaxEnergy, bNeedVpred,
                       bGasIsothermal, nGrowMass};
  driftAll(d, NULL, -1, buildTree, cb);
}

/// @brief Drift of particle p by d: its position, and the predicted
/// values of gas.
inline void TreePiece::driftParticle(GravityParticle *p, const DriftArgs &d)
{
  const double dDelta = d.dDelta;
  const double dvDelta = d.dvDelta;
  const double duDelta = d.duDelta;
  const double dMaxEnergy = d.dMaxEnergy;
  const int bNeedVpred = d.bNeedVPred;
  const int bGasIsothermal = d.bGasIsothermal;
  const int nGrowMass = d.nGrowMass;
  int bInBox = 1;
      // Without grown masses every particle drifts (new particles have
      // iOrder -1 only until addDelParticles() numbers them, before any
      // drift), and iOrder lies on a cache line the drift needs nowhere else
      if (nGrowMass == 0 || p->iOrder >= nGrowMass)
	  p->position += dDelta*p->velocity;
      if(bPeriodic) {
        // A deferred wrap (d.bDeferWrap) moves only the particles that are
        // more than a quarter period beyond the edge of the box
        const double fEdge = d.bDeferWrap ? 0.75 : 0.5;
        for(int j = 0; j < 3; j++) {
          if(p->position[j] >= fEdge*fPeriod[j]){
            p->position[j] -= fPeriod[j];
          }
          if(p->position[j] < -fEdge*fPeriod[j]){
            p->position[j] += fPeriod[j];
          }

          bool a = (p->position[j] >= -fEdge*fPeriod[j]);
          bool b = (p->position[j] < fEdge*fPeriod[j]);

          // Sanity Checks
          bInBox = bInBox && a; 
          bInBox = bInBox && b;
        }
        if(!bInBox){
          CkPrintf("[%d] p: %f,%f,%f\n", thisIndex, p->position[0], p->position[1], p->position[2]);
          CkAbort("binbox failed\n");
        }
      }

#ifdef COLLISION
      if (TYPETest(p, TYPE_DARK)) {
          p->vPred() += dvDelta*p->treeAcceleration;
      }
#endif

    if(bNeedVpred && TYPETest(p, TYPE_GAS)) {
	  p->vPred() += dvDelta*p->treeAcceleration;
	  glassDamping(p->vPred(), dvDelta, dGlassDamper);
	  if(!bGasIsothermal) {
#ifdef CORRPARTITION_ENTROPY_CLEANING
              p->sErrPred() += log(1.0 + p->duErrDot()*duDelta / p->uPred());
              p->uPred()    += p->duErrDot()*duDelta;
#endif
#ifndef COOLING_NONE
	      p->uPred() += p->uDot()*duDelta;
	      if (p->uPred() < 0) {
		  // Backout the update to upred
		  double uold = p->uPred() - p->uDot()*duDelta;
		  // uold could be negative because of round-off
		  // error.  If this is the case then uDot*Delta/u is
		  // large, the final uPred will be zero.
		  if(uold <= 0.0) p->uPred() = 0.0;
		  // Cooling rate is large: use an exponential decay
		  // of timescale u/uDot.
		  else p->uPred() = uold*exp(p->uDot()*duDelta/uold);
		  }
#ifdef SUPERBUBBLE
              p->uHotPred() += p->uHotDot()*duDelta;
	      if (p->uHotPred() < 0) {
		  // Backout the update to upred
                  double uold = p->uHotPred() - p->uHotDot()*duDelta;
		  // uold could be negative because of round-off
		  // error.  If this is the case then uDot*Delta/u is
		  // large, the final uHotPred will be zero.
                  if(uold <= 0.0) p->uHotPred() = 0.0;
		  // Cooling rate is large: use an exponential decay
		  // of timescale u/uDot.
                  else p->uHotPred() = uold*exp(p->uHotDot()*duDelta/uold);
		  }
              if(bGasCooling)
                  CkAssert(p->uHotPred() < LIGHTSPEED*LIGHTSPEED/dm->Cool->dErgPerGmUnit);
#endif
#else
	      p->uPred() += p->PdV()*duDelta;
	      if (p->uPred() < 0) {
		  double uold = p->uPred() - p->PdV()*duDelta;
		  p->uPred() = uold*exp(p->PdV()*duDelta/uold);
		  }
#endif
              if(p->uPred() > dMaxEnergy)
                  p->uPred() = dMaxEnergy;
              CkAssert(p->uPred() >= 0.0);
#ifndef COOLING_NONE
              if(bGasCooling)
                  CkAssert(p->uPred() < LIGHTSPEED*LIGHTSPEED/dm->Cool->dErgPerGmUnit);
#endif
	  }
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
      p->fDensity = densityStep(p->fDensity, p->fDivv_PdV(), duDelta);
#endif
#ifdef MHD
      p->BPred() += p->BDot()*duDelta;
      p->BCleanPred() += p->BCleanDot()*duDelta;
#endif
#ifdef HYPCOND
      p->QCondPred() = relaxQCond(p, p->QCondPred(), duDelta);
#endif
#ifdef SPIN
p->LerrPred() += p->LerrDot()*duDelta;
#endif
#ifdef DIFFUSION
	  p->fMetalsPred() += p->fMetalsDot()*duDelta;
	  p->fMFracOxygenPred() += p->fMFracOxygenDot()*duDelta;
	  p->fMFracIronPred() += p->fMFracIronDot()*duDelta;
#endif /* DIFFUSION */
	  }
}

/// @brief The particle loop of drift(): every particle by d, after dFirst
/// (not NULL) except the gas on rungs >= iHalfRung.  Then the tree build
/// (buildTree), else cb.
/// buildTree: 0 no tree build follows; 1 keys from the reduced bounding
/// box (assignKeys()), then cb; 2 the bounding box is reduced to cb and
/// the keys are left to Main (TreePiece::boundingBox, the box of the keys,
/// is kept); 3 as 2, but an Oct-tree piece leaves the drift to the tree
/// build (or driftDeferred()).
/// @brief The particles iFirst..iLast of driftAll(): drift, their box and
/// highest rung (grown into box and iMaxRung).
void TreePiece::driftRange(int iFirst, int iLast, const DriftArgs &d,
                           const DriftArgs *dFirst, int iHalfRung,
                           OrientedBox<float> &box, int &iMaxRung)
{
  // With the gas pressure (d.bPressure) in blocks, which it finds in the
  // cache
  const int nBlock = d.bPressure ? 64 : iLast - iFirst + 1;
  for(int iBlock = iFirst; iBlock <= iLast; iBlock += nBlock) {
  const int iBlockLast = std::min(iBlock + nBlock - 1, iLast);
  for(int i = iBlock; i <= iBlockLast; ++i) {
      GravityParticle *p = &myParticles[i];
      if (p->rung > iMaxRung)
	  iMaxRung = p->rung;
      if(dFirst != NULL && !(p->rung >= iHalfRung && TYPETest(p, TYPE_GAS)))
          driftParticle(p, *dFirst);
      driftParticle(p, d);
#ifdef CORR_NO_DENSITY_PASS
      // The end of the last SPH step for the gas that was no centre of its
      // passes (not flagged; no kick has changed its fBall since): the
      // fBallMax that the closing ballMax would give it.  Then the all-gas
      // part of corrStartSph() for the SPH step after this drift: the
      // partition iterations start from the drifted fDensity and fBall
      // follows it.
      if(d.dBallMaxFac > 0.0 && TYPETest(p, TYPE_GAS)) {
          if(TYPETest(p, TYPE_NbrOfACTIVE))
              TYPEReset(p, TYPE_NbrOfACTIVE);
          else {
#ifdef CORR_LIST_CHECK
              // corrStartSph() of the check build has set it
              if(p->fBallMax() != p->fBall*d.dBallMaxFac)
                  CkAbort("CORR_LIST_CHECK: fBallMax of unflagged gas at the drift is not fBall*dBallMaxFac");
#endif
              p->fBallMax() = p->fBall*d.dBallMaxFac;
              }
          if(d.nSmoothCorr > 0) {
              p->fDensityQ() = p->fDensity;
              p->fBall = corrPartitionBall(p->mass, p->fDensity,
                                           d.nSmoothCorr);
              }
          }
#endif
      if(bPeriodic && d.bDeferWrap) {
          // the box of the keys: the positions that assignKeysBox() wraps
          Vector3D<cosmoType> r = p->position;
          wrapIntoBox(r);
          box.grow(r);
          }
      else
          box.grow(p->position);
      }
  if(d.bPressure)
      gasPressureRange(iBlock, iBlockLast, d.press);
  }
}

/// Arguments of driftCkLoopChunk(): chunk k drifts its share of the
/// particles into box[k] and iMaxRung[k].
struct DriftLoopData {
    TreePiece *tp;
    const DriftArgs *d;
    const DriftArgs *dFirst;
    int iHalfRung;
    int nPart;
    int nChunk;
    OrientedBox<float> *box;
    int *iMaxRung;
};

static void driftCkLoopChunk(int start, int end, void *result, int pnum,
                             void *param)
{
    DriftLoopData *dl = (DriftLoopData *)param;
    double tStart = CkWallTimer();
    for(int k = start; k <= end; k++) {
        const int iFirst = 1 + (int)((int64_t)dl->nPart*k/dl->nChunk);
        const int iLast = (int)((int64_t)dl->nPart*(k + 1)/dl->nChunk);
        dl->tp->driftRange(iFirst, iLast, *dl->d, dl->dFirst, dl->iHalfRung,
                           dl->box[k], dl->iMaxRung[k]);
        }
    *(double *)result = CkWallTimer() - tStart;
}

void TreePiece::driftAll(const DriftArgs &d, const DriftArgs *dFirst,
                         int iHalfRung, int buildTree, const CkCallback& cb)
{
  callback = cb;		// called by assignKeys()
  deleteTree();

  if(bucketReqs != NULL) {
    delete[] bucketReqs;
    bucketReqs = NULL;
  }

  // 3: Main will likely keep the keys, and the local tree build drifts
  // each bucket, or Main runs driftDeferred() before it assigns new ones
  // (an empty message tells it)
  if(buildTree == 3 && useTree == Binary_Oct) {
    bDriftPending = true;
    driftPend = d;
    bDriftPendingFirst = (dFirst != NULL);
    if(dFirst != NULL)
      driftPendFirst = *dFirst;
    iDriftPendHalfRung = iHalfRung;
    nDriftPendDone = 0;
    contribute(cb);
    return;
  }

  OrientedBox<float> box;
  box.reset();
  int iMaxRung = 0;
  driftSweep(d, dFirst, iHalfRung, box, iMaxRung);
#ifndef COLLISION
  iRungBound = iMaxRung;
#endif
  if(buildTree >= 2) {
    contribute(sizeof(OrientedBox<float>), &box, growOrientedBox_float, cb);
    return;
  }
  boundingBox = box;
  if(buildTree)
    contribute(sizeof(OrientedBox<float>), &boundingBox,
      	       growOrientedBox_float,
      	       CkCallback(CkIndex_TreePiece::assignKeys(0), pieces));
  else
    contribute(cb);
}

/// @brief The particle sweep of driftAll(): every particle by d (after
/// dFirst on rungs >= iHalfRung), the box of the new positions and the
/// highest rung.
void TreePiece::driftSweep(const DriftArgs &d, const DriftArgs *dFirst,
                           int iHalfRung, OrientedBox<float> &box,
                           int &iMaxRung)
{
  sweepBegin();
  // When other PEs of the process have finished the drift of their
  // pieces, they take chunks of this piece: one chunk per helper and this
  // PE, at least 512 particles each.  Each particle is independent and
  // the box and highest rung do not depend on the order, so the result is
  // the same.
  const int nChunk = bUseCkLoopPar
      ? std::min(std::min(nOtherIdlePes() + 1, 64), (int)myNumParticles/512)
      : 1;
  if(nChunk >= 2) {
      std::vector<OrientedBox<float> > boxes(nChunk);
      std::vector<int> rungs(nChunk, 0);
      for(int k = 0; k < nChunk; k++)
          boxes[k].reset();
      DriftLoopData dl = {this, &d, dFirst, iHalfRung, (int)myNumParticles,
                          nChunk, boxes.data(), rungs.data()};
      // The load balancer gets the CPU time of all chunks
      double timeBefore = getObjTime();
      double timeLoop;
      LBTurnInstrumentOff();
      CkLoop_Parallelize(driftCkLoopChunk, 1, &dl, nChunk, 0, nChunk - 1, 1,
                         &timeLoop, CKLOOP_DOUBLE_SUM);
      setObjTime(timeBefore + timeLoop);
      LBTurnInstrumentOn();
      for(int k = 0; k < nChunk; k++) {
          box.grow(boxes[k]);
          if(rungs[k] > iMaxRung)
              iMaxRung = rungs[k];
          }
      }
  else if(myNumParticles > 0)
      driftRange(1, myNumParticles, d, dFirst, iHalfRung, box, iMaxRung);
  sweepDone();
}

/// @brief The drift that driftAll() left to the tree build, for a substep
/// that assigns new keys after all: the box of the drifted particles to cb.
void TreePiece::driftDeferred(const CkCallback &cb)
{
  CkAssert(bDriftPending);
  bDriftPending = false;
  OrientedBox<float> box;
  box.reset();
  int iMaxRung = 0;
  driftSweep(driftPend, bDriftPendingFirst ? &driftPendFirst : NULL,
             iDriftPendHalfRung, box, iMaxRung);
#ifndef COLLISION
  iRungBound = iMaxRung;
#endif
  contribute(sizeof(OrientedBox<float>), &box, growOrientedBox_float, cb);
}

/// @brief The pending drift of the particles [iFirst, iLast] of one bucket,
/// by the local tree builder just before the bucket's box and moments.
void TreePiece::driftPendingBucket(int iFirst, int iLast)
{
  OrientedBox<float> box;
  int iMaxRung = 0;
  driftRange(iFirst, iLast, driftPend,
             bDriftPendingFirst ? &driftPendFirst : NULL, iDriftPendHalfRung,
             box, iMaxRung);
  nDriftPendDone += iLast - iFirst + 1;
}

/// @brief After the local tree build: its buckets drifted every particle.
void TreePiece::driftPendingDone()
{
  if(!bDriftPending)
    return;
  CkMustAssert(nDriftPendDone == (int)myNumParticles,
               "tree build did not drift every particle");
  bDriftPending = false;
}

/// @brief The first half of the drift of a substep with gas: only the gas
/// on rungs >= iHalfRung, which the uDot at the half step updates.  The
/// tree and its bucket rungs stay for that uDot; driftAll() moves the other
/// particles by both halves in one sweep.
void TreePiece::driftHalfGas(const DriftArgs &d, int iHalfRung)
{
  forRungRanges(iHalfRung, [&](int iFirst, int iLast, GenericTreeNode *) {
    for(int i = iFirst; i <= iLast; ++i) {
      GravityParticle *p = &myParticles[i];
      if(p->rung >= iHalfRung && TYPETest(p, TYPE_GAS))
          driftParticle(p, d);
    }
  });
}

/// @brief From a closing kick to the next substep's adjust, the particle
/// updates of a piece without the broadcasts in between: closing kick,
/// uDot of the rung below (uDotA.activeRung >= 0), finishNodeCache,
/// emergency adjust (iEmergRung > 0; count to cbEmerg on the shadow array)
/// and adjust (to cbAdjust).  Each step only touches this piece's
/// particles, so the result is that of the separate broadcasts.
void TreePiece::closeSubstep(const KickArgs &kickA, const UDotArgs &uDotA,
                             const CoolTimeArgs &cool, int iEmergRung,
                             double dEmergDelta, double dEmergThresh,
                             const AdjustArgs &adjA, const CkCallback &cbAdjust,
                             const CkCallback &cbEmerg)
{
    kickParticles(kickA.iKickRung, kickA.dKickFac, kickA.bClosing,
                  kickA.bNeedVPred, kickA.bGasIsothermal, kickA.dMaxEnergy,
                  kickA.duKick, kickA.gammam1, kickA.dThermalCondSatCoeff,
                  kickA.dMultiPhaseMaxTime, kickA.dMultiPhaseMinTemp,
                  kickA.dEvapCoeff, kickA.nSmooth);
    // The rest, after the uDot
    auto rest = [=]() {
        finishNodeCacheLocal();
        if(iEmergRung > 0) {
            int nUn = emergencyAdjustParticles(iEmergRung, dEmergDelta,
                                               dEmergThresh);
            // Moved up, inactive gas joins the opening uDot: the list of the
            // closing uDot may not hold it
            if(nUn > 0)
                uDotCandRung = -1;
            smoothProxy[thisIndex].ckLocal()->contribute(sizeof(nUn), &nUn,
                CkReduction::sum_int, cbEmerg);
        }
#ifdef COLLISION
        CkAbort("closeSubstep: not with collisions");
#else
        adjust(adjA.iKickRung, adjA.bEpsAccStep, adjA.bEpsAccH, adjA.bGravStep,
               adjA.bSphStep, adjA.dEta, adjA.dEtaCourant,
               adjA.dEtauDot, adjA.dDiffCoeff, adjA.dEtaDiffusion, adjA.dDelta,
               adjA.dAccFac, adjA.dCosmoFac, adjA.dhMinOverSoft,
               adjA.dResolveJeans, adjA.dFDMDtFac, adjA.bDoGas, cbAdjust);
#endif
    };
    if(uDotA.activeRung >= 0) {
        dm->coolingSetTimeGen(cool.iGen, cool.z, cool.dTime);
        if(!updateuDotParticles(uDotA.activeRung, uDotA.duDelta,
                                uDotA.dStartTime, uDotA.bCool,
                                uDotA.bUpdateState, uDotA.bAll, uDotA.gammam1,
                                uDotA.dResolveJeans, uDotA.bCkLoop, -1, rest))
            return;
    }
    rest();
}

/// @brief From the truncation of the top rung to a drift, the particle
/// updates of a piece without the broadcasts in between: truncation
/// (iTruncRung >= 0), uDot (uDotA.activeRung >= 0), kick (bKick), the
/// count of the particles active on rung iCountRung (>= 0; to cbCount on
/// the shadow array) and the drift (to cb, through assignKeys() when
/// bBuildTree).  Each step only touches this piece's particles, so the
/// result is that of the separate broadcasts.  The drift is by driftA
/// (iHalf 0), or one half of a substep with gas: the first (iHalf 1) only
/// moves the gas on rungs >= iHalfRung by driftA (driftHalfGas()), the
/// second (iHalf 2) moves that gas by driftB and the other particles by
/// driftA then driftB, as two drifts would.
void TreePiece::openSubstep(int iTruncRung, const CoolTimeArgs &cool,
                            const UDotArgs &uDotA, int bKick,
                            const KickArgs &kickA, const DriftArgs &driftA,
                            int iHalf, int iHalfRung, const DriftArgs &driftB,
                            int bBuildTree, int iCountRung,
                            const CkCallback &cb, const CkCallback &cbCount)
{
    if(iTruncRung >= 0)
        truncateRungParticles(iTruncRung);
    // The rest, after the uDot
    auto rest = [=]() {
        if(bKick)
            kickParticles(kickA.iKickRung, kickA.dKickFac, kickA.bClosing,
                          kickA.bNeedVPred, kickA.bGasIsothermal,
                          kickA.dMaxEnergy, kickA.duKick, kickA.gammam1,
                          kickA.dThermalCondSatCoeff, kickA.dMultiPhaseMaxTime,
                          kickA.dMultiPhaseMinTemp, kickA.dEvapCoeff,
                          kickA.nSmooth);
        if(iCountRung >= 0) {
            int64_t nActive[2];
            countActiveParticles(iCountRung, nActive);
            smoothProxy[thisIndex].ckLocal()->contribute(2*sizeof(int64_t),
                nActive, CkReduction::sum_long, cbCount);
        }
        if(bBuildTree)  // the last uDot of the substep is done
            uDotCandRung = -1;
        if(iHalf == 1) {
            CkAssert(!bBuildTree);
            driftHalfGas(driftA, iHalfRung);
            contribute(cb);
        }
        else if(iHalf == 2)
            driftAll(driftB, &driftA, iHalfRung, bBuildTree, cb);
        else
            driftAll(driftA, NULL, -1, bBuildTree, cb);
    };
    if(uDotA.activeRung >= 0) {
        dm->coolingSetTimeGen(cool.iGen, cool.z, cool.dTime);
        if(!updateuDotParticles(uDotA.activeRung, uDotA.duDelta,
                                uDotA.dStartTime, uDotA.bCool,
                                uDotA.bUpdateState, uDotA.bAll, uDotA.gammam1,
                                uDotA.dResolveJeans, uDotA.bCkLoop, -1, rest))
            return;
    }
    rest();
}

/// @brief  Adjust particlePointer attribute of all the nodes in the
/// tree.
/// 
///  Call this if "myParticles" is about to change, but you still need
///  the tree.

void TreePiece::adjustTreePointers(GenericTreeNode *node,
    GravityParticle *newParts)
{
    // Is particlePointer point to memory we are about to delete?
    if(node->particlePointer >= myParticles
        && node->particlePointer < myParticles + myNumParticles + 2) {
        node->particlePointer = newParts + (node->particlePointer - myParticles);
        }
    GenericTreeNode *child;
    for (unsigned int i=0; i<node->numChildren(); ++i) {
        child = node->getChildren(i);
        if (child != NULL) adjustTreePointers(child, newParts);
        }
}


void TreePiece::newParticle(GravityParticle *p)
{
    clearRungBounds();  // the new particle is in no bucket
    // N.B. there are 2 boundary particles
    if(myNumParticles + 2 >= nStore) {
        int nTmpStore = (int) ((nStore + 1)*(1.0 + dExtraStore));
	CkError("WARNING: Increasing particle store to %d\n", nTmpStore);
        CkAssert(nTmpStore > nStore);
        GravityParticle *myTmpParticles = new GravityParticle[nTmpStore];
        memcpy(myTmpParticles, myParticles,
               (2 + myNumParticles)*sizeof(GravityParticle));
        adjustTreePointers(root, myTmpParticles);
        delete[] myParticles;
        myParticles = myTmpParticles;
        nStore = nTmpStore;
	}
    // Move Boundary particle
    myParticles[myNumParticles+2] = myParticles[myNumParticles+1];
    myNumParticles++;
    myParticles[myNumParticles] = *p;
    myParticles[myNumParticles].iOrder = -1;
    if(p->isGas()) {
	if(myNumSPH >= nStoreSPH) {
            int nTmpStore = (int) ((nStoreSPH + 1)*(1.0 + dExtraStore));
            CkError("WARNING: Increasing gas particle store to %d\n",
                    nTmpStore);
            CkAssert(nTmpStore > nStoreSPH);
            extraSPHData *myTmpParticles = new extraSPHData[nTmpStore];
            memcpy(myTmpParticles, mySPHParticles,
                   (myNumSPH)*sizeof(extraSPHData));
            for(int i = 1; i <= myNumParticles; i++) {
                // assign pointers
                if(myParticles[i].isGas()) {
                    int iSPH = (extraSPHData *)myParticles[i].extraData
                                     - mySPHParticles;
                    myParticles[i].extraData = myTmpParticles + iSPH;
                    }
                }
            delete[] mySPHParticles;
            mySPHParticles = myTmpParticles;
            nStoreSPH = nTmpStore;
            }
	mySPHParticles[myNumSPH] = *((extraSPHData *) p->extraData);
	myParticles[myNumParticles].extraData = &mySPHParticles[myNumSPH];
	myNumSPH++;
	}
    if(p->isStar()) {
	if(myNumStar >= nStoreStar) {
            int nTmpStore = (int) ((nStoreStar + 1)*(1.0 + dExtraStore));
            CkError("WARNING: Increasing star particle store to %d\n",
                    nTmpStore);
            CkAssert(nTmpStore > nStoreStar);
            extraStarData *myTmpParticles = new extraStarData[nTmpStore];
            memcpy(myTmpParticles, myStarParticles,
                   (myNumStar)*sizeof(extraStarData));
            for(int i = 1; i <= myNumParticles; i++) {
                // assign pointers
                if(myParticles[i].isStar()) {
                    int iStar = (extraStarData *)myParticles[i].extraData
                                     - myStarParticles;
                    myParticles[i].extraData = myTmpParticles + iStar;
                    }
                }
            delete[] myStarParticles;
            myStarParticles = myTmpParticles;
            nStoreStar = nTmpStore;
            }
	myStarParticles[myNumStar] = *((extraStarData *) p->extraData);
	myParticles[myNumParticles].extraData = &myStarParticles[myNumStar];
	myNumStar++;
	}
    }

/**
 * Count add/deleted particles, and compact main particle storage.
 * Extradata storage will be reclaimed on the next domain decompose.
 * This contributes to a "set" reduction, which the main chare will
 * iterate through to assign new iOrders.
 */
void TreePiece::colNParts(const CkCallback &cb)
{
    clearRungBounds();  // the particles move
    CountSetPart counts;
    counts.index = thisIndex;
    counts.nAddGas = 0;
    counts.nAddDark = 0;
    counts.nAddStar = 0;
    counts.nDelGas = 0;
    counts.nDelDark = 0;
    counts.nDelStar = 0;
    unsigned int i, j;
    int newNPart = myNumParticles; // the number of particles may change.
    
    for(i = 1, j = 1; i <= myNumParticles; ++i) {
	if(j < i)
	    myParticles[j] = myParticles[i];
	GravityParticle *p = &myParticles[i];
	if(p->iOrder == -1) { // A new Particle
	    j++;
	    if (p->isGas())
		counts.nAddGas++;
	    else if(p->isStar())
		counts.nAddStar++;
	    else if(p->isDark())
		counts.nAddDark++;
	    else
		CkAbort("Bad Particle type");
	    }
	else if(TYPETest(p, TYPE_DELETED) ) {
	    newNPart--;
	    if (p->isGas())
		counts.nDelGas++;
	    else if(p->isStar())
		counts.nDelStar++;
	    else if(p->isDark())
		counts.nDelDark++;
	    else
		CkAbort("Bad Particle type");
	    }
	else {
	    j++;
	    }
	}
    if(j < i)  // move boundary particle if needed
	myParticles[j] = myParticles[i];

    myNumParticles = newNPart;
    contribute(sizeof(counts), &counts, CkReduction::concat, cb);
    }

/**
 * Assign iOrders to recently added particles.
 * Also insure keys are OK
 */
void TreePiece::newOrder(const NewMaxOrder *nStarts, const int n, int bUseStoch,
			  const CkCallback &cb)
{
    unsigned int i;
    CkAssert(thisIndex < n);
    int64_t nStartSPH = nStarts[thisIndex].nMaxOrderGas;
    int64_t nStartDark = nStarts[thisIndex].nMaxOrderDark;
    int64_t nStartStar = nStarts[thisIndex].nMaxOrder;

    boundingBox.reset();
    int iNewStars = 0;
    for(i = 1; i <= myNumParticles; ++i) {
	GravityParticle *p = &myParticles[i];
	boundingBox.grow(p->position);
	if(p->iOrder == -1) {
	    if (p->isGas())
		p->iOrder = nStartSPH++;
	    else if (p->isDark())
		p->iOrder = nStartDark++;
	    else {
		/* Also record iOrder in the starLog table. */
                CkAssert(iNewStars < iSeTab.size());
		CmiLock(dm->lockStarLog);
		dm->starLog->seTab[iSeTab[iNewStars]].iOrdStar = nStartStar;
		dm->starLog->nOrdered++;
		CmiUnlock(dm->lockStarLog);
        if(bUseStoch){
            CmiLock(dm->lockHMStarLog);
            dm->hmStarLog->seTab[iSeTab[iNewStars]].iOrdStar = nStartStar;
            dm->hmStarLog->nOrdered++;
            CmiUnlock(dm->lockHMStarLog);
        }
                iNewStars++;
		p->iOrder = nStartStar++;
		}
	    }
	}
    iSeTab.clear();

    callback = cb;		// called by assignKeys()
    // get the new particles into key order
    contribute(sizeof(OrientedBox<float>), &boundingBox,
	       growOrientedBox_float,
	       CkCallback(CkIndex_TreePiece::assignKeys(0), pieces));
    }
    
/**
 * Update total particle numbers.
 */
void TreePiece::setNParts(int64_t _nTotalSPH, int64_t _nTotalDark,
			  int64_t _nTotalStar, const CkCallback &cb) 
{
    nTotalSPH = _nTotalSPH;
    nTotalDark = _nTotalDark;
    nTotalStar = _nTotalStar;
    nTotalParticles = nTotalSPH + nTotalDark + nTotalStar;
    contribute(cb);
    }

/// @param dSoft gravitational softening
/// @param cb callback
void TreePiece::setSoft(const double dSoft, const CkCallback& cb) {
  for(unsigned int i = 1; i <= myNumParticles; ++i) {
#ifdef CHANGESOFT
      myParticles[i].fSoft0 = dSoft;
#endif
      myParticles[i].soft = dSoft;
  }
  contribute(cb);
}

/**
 * \brief Adjust comoving softening to maintain constant physical
 * softening
 */
void TreePiece::physicalSoft(const double dSoftMax, const double dFac,
			     const int bSoftMaxMul, const CkCallback& cb) {
#ifdef CHANGESOFT
    CkAssert(dFac > 0.0);
    if (bSoftMaxMul) {		// dSoftMax is a maximum multiplier
	for(unsigned int i = 1; i <= myNumParticles; ++i) {
	    myParticles[i].soft = myParticles[i].fSoft0*dFac;
	    CkAssert(myParticles[i].soft > 0.0);
	    }
	}
    else {			// dSoftMax is an absolute limit
	CkAssert(dSoftMax > 0.0);
	for(unsigned int i = 1; i <= myNumParticles; ++i) {
	    myParticles[i].soft = myParticles[i].fSoft0*dFac;
	    if(myParticles[i].soft > dSoftMax) myParticles[i].soft = dSoftMax;
	    }
	}
#endif
    contribute(cb);
}

void TreePiece::growMass(int nGrowMass, double dDeltaM, const CkCallback& cb)
{
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
	if(myParticles[i].iOrder < nGrowMass)
	    myParticles[i].mass += dDeltaM;
	}
    contribute(cb);
    }

/*
 * Gathers information for center of mass calculation
 * For each particle type the 0th and first mass moment is summed.
 */
void TreePiece::getCOM(const CkCallback& cb, int bLiveViz) {
    int i;
    double com[12]; // structure is m*position and mass for all
		    // particle types;
    for(i = 0; i < 12; i++)
	com[i] = 0;
    for(i = 1; i <= myNumParticles; ++i) {
	double m = myParticles[i].mass;
	if ( TYPETest(&(myParticles[i]), TYPE_GAS) ) {
	    com[0] += m*myParticles[i].position[0];
	    com[1] += m*myParticles[i].position[1];
	    com[2] += m*myParticles[i].position[2];
	    com[3] += m;
	    }
	else if ( TYPETest(&(myParticles[i]), TYPE_DARK) ) {
	    com[4] += m*myParticles[i].position[0];
	    com[5] += m*myParticles[i].position[1];
	    com[6] += m*myParticles[i].position[2];
	    com[7] += m;
	    }
	else if ( TYPETest(&(myParticles[i]), TYPE_STAR) ) {
	    com[8] += m*myParticles[i].position[0];
	    com[9] += m*myParticles[i].position[1];
	    com[10] += m*myParticles[i].position[2];
	    com[11] += m;
	    }
	}
    if(bLiveViz)		// Use LiveViz array
	lvProxy[thisIndex].ckLocal()->contribute(12*sizeof(double), com,
						 CkReduction::sum_double, cb);
    else
	contribute(12*sizeof(double), com, CkReduction::sum_double, cb);
}

/*
 * Gathers information for center of mass calculation for one type of
 * particle.
 */
void TreePiece::getCOMByType(int iType, const CkCallback& cb, int bLiveViz) {
    int i;
    double com[4]; // structure is m*position and mass

    for(i = 0; i < 4; i++)
	com[i] = 0;
    for(i = 1; i <= myNumParticles; ++i) {
	if ( TYPETest(&(myParticles[i]), iType) ) {
	    double m = myParticles[i].mass;
	    com[0] += m*myParticles[i].position[0];
	    com[1] += m*myParticles[i].position[1];
	    com[2] += m*myParticles[i].position[2];
	    com[3] += m;
	    }
	}
    if(bLiveViz)		// Use LiveViz array
	lvProxy[thisIndex].ckLocal()->contribute(4*sizeof(double), com,
						  CkReduction::sum_double, cb);
    else
	contribute(4*sizeof(double), com, CkReduction::sum_double, cb);
}

/// @brief structure for efficiently reading iOrders.
struct SortStruct {
  int64_t iOrder;
  int iStore;
};

/// @brief Comparison function to sort iOrders.
int CompSortStruct(const void * a, const void * b) {
  return ( ( ((struct SortStruct *) a)->iOrder < ((struct SortStruct *) b)->iOrder ? -1 : 1 ) );
}

/// @brief Read file of iOrders to set particle type.
///
/// This is used by the photogenic code of dumpframe.
void TreePiece::SetTypeFromFileSweep(int iSetMask, char *file,
	   struct SortStruct *ss, int nss, int *pniOrder, int *pnSet) {
  int niOrder = 0, nSet = 0;
  int64_t iOrder, iOrderOld;
  int nRet;
  FILE *fp;
  int iss;

  fp = fopen( file, "r" );
  assert( fp != NULL );

  iss = 0;
  iOrderOld = -1;
  while ( (nRet=fscanf( fp, "%ld\n", &iOrder )) == 1 ) {
	niOrder++;
	assert( iOrder > iOrderOld );
	iOrderOld = iOrder;
	while (ss[iss].iOrder < iOrder) {
	  iss++;
	  if (iss >= nss) goto DoneSS;
	}
	if (iOrder == ss[iss].iOrder) {
	  TYPESet(&(myParticles[1 + ss[iss].iStore]),iSetMask);
	  nSet++;
	}
  }

DoneSS:
#if 0
  /* The following should only be done for debugging.  It doubles the
     amount of file reading. */
  /* Finish reading file to verify consistency across processors */
  while ( (nRet=fscanf( fp, "%d\n", &iOrder )) == 1 ) {
	niOrder++;
	assert( iOrder > iOrderOld );
	iOrderOld = iOrder;
	}
#endif
  fclose(fp);

  *pniOrder += niOrder;
  *pnSet += nSet;

  return;
}

/*
 * Set particle type by reading in iOrders from file
 */
void
TreePiece::setTypeFromFile(int iSetMask, char *file, const CkCallback& cb)
{
  struct SortStruct *ss;
  int i,nss;

  int niOrder = 0;
  int nSet = 0;

  nss = myNumParticles;
  ss = (struct SortStruct *) malloc(sizeof(*ss)*nss);
  assert( ss != NULL );

  for(i=0;i<nss;++i) {
	ss[i].iOrder = 	myParticles[i+1].iOrder;
	ss[i].iStore = i;
  }

  qsort( ss, nss, sizeof(*ss), CompSortStruct );

  SetTypeFromFileSweep(iSetMask, file, ss, nss, &niOrder, &nSet);

  free( ss );

  int64_t nSetOut[2];
  nSetOut[0] = niOrder;
  nSetOut[1] = nSet;

  contribute(2*sizeof(int64_t), nSetOut, CkReduction::sum_long, cb);
}

#include "DumpFrameData.h"

/*
 * Render this processors portion of the image
 */
void TreePiece::DumpFrame(InDumpFrame in, const CkCallback& cb, int liveVizDump) 
{
    void *Image = dfDataProxy.ckLocalBranch()->Image;
    GravityParticle *p;
    for (int i=1; i<=myNumParticles; ++i) {
	p = &(myParticles[i]);
	switch (in.iRender) {
	case DF_RENDER_POINT: 
	    dfRenderParticlePoint(&in, Image, p, dm);
	    break;
	case DF_RENDER_TSC:
	    dfRenderParticleTSC( &in, Image, p, dm);
	    break;
	case DF_RENDER_SOLID:
	    dfRenderParticleSolid( &in, Image, p, dm);
	    break;
	case DF_RENDER_SHINE: /* Not implemented -- just does point */
	    dfRenderParticlePoint( &in, Image, p, dm);
	    break;
	    }
	}
    
    if(!liveVizDump) 
	contribute(cb);
    else
      {
	// this is the RGB 3-byte/pixel image created from floating point image
	// data in dfFinishFrame - here we just create the pointer to pass in
	unsigned char *gray;
	

	dfFinishFrame(NULL, 0, 0, &in, Image, true, &gray);

	// final image assembly for liveViz before shipping the image
	// to the client.
	// This calls a reduction which may conflict with a TreePiece
	// reduction.   Hence we use a shadow array "lvProxy" to avoid
	// this conflict.
	liveVizDeposit(savedLiveVizMsg, 0, 0, in.nxPix, in.nyPix, gray,
		       lvProxy[thisIndex].ckLocal(), sum_image_data);

	savedLiveVizMsg = NULL;
	free(gray);
      }
    }

/**
 * Overall start of building Tree.
 *
 * For ORB trees, this continues on to TreePiece::startORBTreeBuild.
 */

#ifdef PUSH_GRAVITY
void TreePiece::buildTree(int bucketSize, const CkCallback& cb, bool _merge) 
#else
void TreePiece::buildTree(int bucketSize, const CkCallback& cb)
#endif
{

#if COSMO_DEBUG > 1
  auto file_name = make_formatted_string("tree.%d.%d.after",thisIndex,iterationNo);
  char const* fout = file_name.c_str();
  ofstream ofs(fout);
  for (int i=1; i<=myNumParticles; ++i)
    ofs << keyBits(myParticles[i].key,KeyBits) << " " << myParticles[i].position[0] << " "
        << myParticles[i].position[1] << " " << myParticles[i].position[2] << endl;
  ofs.close();
#endif

  maxBucketSize = bucketSize;
  callback = cb;
  myTreeParticles = myNumParticles;

  if (dm == NULL)
    dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
#ifdef MERGE_REMOTE_REQUESTS
  // Pieces with particles build their local tree in
  // mergeNonLocalRequestsDone()
  dm->momentsServerStart(thisIndex,
      (useTree == Binary_Oct && myNumParticles > 0) ? this : NULL);
#endif
  deleteTree();
  if(bucketReqs != NULL) {
    delete[] bucketReqs;
    bucketReqs = NULL;
  }
  bBucketsInited = false;
#ifdef PUSH_GRAVITY
  // used to indicate whether trees on SMP node should be
  // merged or not: we do not merge trees when pushing, to
  // increase concurrency
  doMerge = _merge; 
#endif

  // decide which logic are we using to divide the particles: Oct or ORB
  switch (useTree) {
  case Binary_Oct:
  case Oct_Oct:
    Key bounds[2];
    if(numTreePieces == 1) { // No need to share boundary information
        contribute(0, NULL, CkReduction::nop,
                   CkCallback(CkIndex_TreePiece::recvdBoundaries(0), thisProxy));
        return;
        }
    if (myNumParticles > 0) {  
#ifdef COSMO_PRINT
      CkPrintf("[%d] Keys: %016llx %016llx\n",thisIndex,myParticles[1].key,myParticles[myNumParticles].key);
#endif
      bounds[0] = myParticles[1].key;
      bounds[1] = myParticles[myNumParticles].key;
      }

      int myPlace;
      if (dm == NULL)
        dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
      myPlace = dm->placeOf(thisIndex);
      if (myPlace == dm->responsibleIndex.size()) { // outside range
                                                    // of used TreePieces
          contribute(0, NULL, CkReduction::nop,
                     CkCallback(CkIndex_TreePiece::recvdBoundaries(0),
                                thisProxy));
          return;
          }

      if (myNumParticles > 0) {
        if (myPlace != 0) {
          thisProxy[dm->responsibleIndex[myPlace-1]].recvBoundary(bounds[0], RIGHT);
        }
        if (myPlace != (dm->responsibleIndex.size()-1)) { 
          thisProxy[dm->responsibleIndex[myPlace+1]].recvBoundary(bounds[1], LEFT);
        }
      }

    break;
  case Binary_ORB:
    // WARNING: ORB trees do not allow TreePieces to have 0 particles!
    contribute(CkCallback(CkIndex_TreePiece::startORBTreeBuild(0), thisArrayID));
    break;
  }
}

void TreePiece::recvBoundary(SFC::Key key, NborDir dir) {
  if (dir == LEFT) {
    myParticles[0].key = key;
  } else if (dir == RIGHT) {
    myParticles[myNumParticles+1].key = key;
  } else {
    CkAbort("Received nbor msg from someone who hasn't set the direction\n");
  }

  CkMustAssert(nbor_msgs_count_ > 0, "nbor_msgs_count_ <= 0 so may be not set\n");

  nbor_msgs_count_--;
  // All the messages from my neighbors have been received. Do a reduction to
  // ensure that all the TreePieces have received the boundary information
  if (nbor_msgs_count_ == 0) {
    contribute(0, NULL, CkReduction::nop,
      CkCallback(CkIndex_TreePiece::recvdBoundaries(0), thisProxy));
  }

  // Since this TreePiece doesn't have any particles, forward the boundary
  // either to the right or left neightbor
  if (myNumParticles <= 0) {
    int myPlace;
    if (dm == NULL)
      dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
    myPlace = dm->placeOf(thisIndex);
    if (myPlace == dm->responsibleIndex.size()) {
      myPlace = -2;
      return;
    }

    if (dir == LEFT) {
      if (myPlace != (dm->responsibleIndex.size()-1)) { 
        thisProxy[dm->responsibleIndex[myPlace+1]].recvBoundary(key, LEFT);
      }
    } else if (dir == RIGHT) {
      if (myPlace != 0) {
        thisProxy[dm->responsibleIndex[myPlace-1]].recvBoundary(key, RIGHT);
      }
    }
  }
}

void TreePiece::recvdBoundaries(CkReductionMsg* m) {
  delete m;
  if (nbor_msgs_count_ == 0) {
    startOctTreeBuild(NULL);
    setNumExpectedNeighborMsgs();  // In anticipation of another
                                   // treebuild before domain decomposition.
  }
}

void TreePiece::quiescence() {

  CkPrintf("[%d] quiescence detected, pending %d total %d\n",
                          thisIndex, sLocalGravityState->myNumParticlesPending,
                          numBuckets);

  for (unsigned int i=0; i<numBuckets; ++i) {
    int remaining;
    remaining = sRemoteGravityState->counterArrays[0][i]
                + sLocalGravityState->counterArrays[0][i];
    if (remaining != 0)
      CkPrintf("[%d] requests for %d remaining l %d r %d\n",
                thisIndex,i,
                sRemoteGravityState->counterArrays[0][i],
                sLocalGravityState->counterArrays[0][i]);
  }

  CkPrintf("quiescence detected!\n");
  mainChare.niceExit();
}

/*****************ORB**********************/

void TreePiece::startORBTreeBuild(CkReductionMsg* m){
  delete m;

  if (dm == NULL) {
      dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
      }

  if (myNumParticles == 0) {
    // No particle assigned to this TreePiece
    numBuckets = 0;
    bucketList.clear();
#ifdef PUSH_GRAVITY
    if(doMerge){
#endif
      if (verbosity > 3) ckerr << "TreePiece " << thisIndex << ": No particles, finished tree build" << endl;
      contribute(sizeof(callback), &callback, CkReduction::random, CkCallback(CkIndex_DataManager::combineLocalTrees((CkReductionMsg*)NULL), CProxy_DataManager(dataManagerID)));
#ifdef PUSH_GRAVITY
    }
    else{
      // if not combining trees, return control to mainchare
      contribute(callback);
    }
#endif
    return;
  }
  myParticles[0].key = thisIndex;
  myParticles[myNumParticles+1].key = thisIndex;

  compFuncPtr[0]= &comp_dim0;
  compFuncPtr[1]= &comp_dim1;
  compFuncPtr[2]= &comp_dim2;

  pTreeNodes = takeNodePool();
  root = pTreeNodes->alloc_one(1, numTreePieces>1?Tree::Boundary:Tree::Internal,
			       0, myNumParticles+1, 0);

  if (thisIndex == 0) root->firstParticle ++;
  if (thisIndex == (int)numTreePieces-1) root->lastParticle --;
  root->particleCount = myNumParticles;
  nodeLookupTable[(Tree::NodeKey)1] = root;

  //root->key = firstPossibleKey;
  root->boundingBox = boundingBox;
  //nodeLookup[root->lookupKey()] = root;
  numBuckets = 0;
  bucketList.clear();

  if(verbosity > 3)
    ckerr << "TreePiece " << thisIndex << ": Starting tree build" << endl;

#if INTERLIST_VER > 0
  root->startBucket=0;
#endif
  // recursively build the tree
  buildORBTree(root, 0);

  delete [] boxes;
  delete [] splitDims;
  //Keys to all the particles have been assigned inside buildORBTree

  // check all the pending requests in for RemoteMoments
  for (MomentRequestType::iterator iter = momentRequests.begin(); iter != momentRequests.end(); ) {
    NodeKey nodeKey = iter->first;
    GenericTreeNode *node = keyToNode(nodeKey);
    CkVec<int> *l = iter->second;
    CkAssert(node != NULL);
    // we actually need to increment the iterator before deleting the element,
    // otherwise the iterator lose its validity!
    iter++;
    if (node->getType() == Empty || node->moments.totalMass > 0) {
      for (int i=0; i<l->length(); ++i) {
          CkEntryOptions opts;
          opts.setPriority((unsigned int) -100000000);
	  streamingProxy[(*l)[i]].receiveRemoteMoments(nodeKey, node->getType(),
      node->firstParticle, node->particleCount, thisIndex, CkMyNode(),
              node->moments,
              node->boundingBox, node->bndBoxBall, node->iParticleTypes,
              node->nSPH, &opts);
    }
      delete l;
      momentRequests.erase(node->getKey());
    }
  }

  if(verbosity > 3)
    ckerr << "TreePiece " << thisIndex << ": Number of buckets: " << numBuckets << endl;
  if(verbosity > 3)
    ckerr << "TreePiece " << thisIndex << ": Finished tree build, resolving boundary nodes" << endl;

  if (numTreePieces == 1) {
    treeBuildComplete();
  }

}

OrientedBox<float> TreePiece::constructBoundingBox(GenericTreeNode* node,int level, int numChild){

  OrientedBox<float> tmpBox;
  if(node->getType()==NonLocal){
    if(numChild==0){
      tmpBox = boxes[level];
      tmpBox.greater_corner[splitDims[level]] = boxes[level+1].lesser_corner[splitDims[level]];
    }
    else{
      tmpBox = boxes[level];
      tmpBox.lesser_corner[splitDims[level]] = boxes[level+1].greater_corner[splitDims[level]];
    }
    return tmpBox;
  }
  else{
    return boxes[level+1];
  }

}

void TreePiece::buildORBTree(GenericTreeNode * node, int level){

  if (level == NodeKeyBits-1) {
    ckerr << thisIndex << ": TreePiece(ORB): This piece of tree has exhausted all the bits in the keys.  Super double-plus ungood!" << endl;
    ckerr << "Left particle: " << (node->firstParticle) << " Right particle: " << (node->lastParticle) << endl;
    ckerr << "Left key : " << keyBits((myParticles[node->firstParticle]).key, KeyBits).c_str() << endl;
    ckerr << "Right key: " << keyBits((myParticles[node->lastParticle]).key, KeyBits).c_str() << endl;
    return;
  }

  CkAssert(node->getType() == Boundary || node->getType() == Internal);

  node->makeOrbChildren(myParticles, myNumParticles, level, chunkRootLevel,
			compFuncPtr, (domainDecomposition == ORB_space_dec),
			pTreeNodes);
  node->rungs = 0;

  GenericTreeNode *child;
#if INTERLIST_VER > 0
  int bucketsBeneath = 0;
#endif
  for (unsigned int i=0; i<node->numChildren(); ++i) {
    child = node->getChildren(i);
    CkAssert(child != NULL);

    if(level<chunkRootLevel){
      child->boundingBox = constructBoundingBox(child,level,i);
    }

#if INTERLIST_VER > 0
    child->startBucket=numBuckets;
#endif
    nodeLookupTable[child->getKey()] = child;
    if (child->getType() == NonLocal) {
      // find a remote index for the node
      int first, last;
      bool isShared = nodeOwnership(child->getKey(), first, last);
      if (last < first) {
	      // the node is really empty because falling between two TreePieces
              child->makeEmpty();
	      child->remoteIndex = thisIndex;
      } else {
	      child->remoteIndex = getResponsibleIndex(first, last);
	      // if we have a remote child, the node is a Boundary. Thus count that we
	      // have to receive one more message for the NonLocal node
	      node->remoteIndex --;
	      // request the remote chare to fill this node with the Moments
              CkEntryOptions opts;
              opts.setPriority((unsigned int) -110000000);
	      streamingProxy[child->remoteIndex].requestRemoteMoments(child->getKey(), thisIndex, &opts);
      }
    } else if (child->getType() == Internal && child->lastParticle - child->firstParticle < maxBucketSize) {
      CkAssert(child->firstParticle != 0 && child->lastParticle != myNumParticles+1);
      child->remoteIndex = thisIndex;
      child->makeBucket(myParticles);
      bucketList.push_back(child);

      //Assign keys to all the particles inside the bucket
      int num = child->lastParticle - child->firstParticle + 1;
      int bits = 0;

      while(num > (1<<bits)){ bits++; }

      Key mask = 1 << (level+1);
      mask = ~mask;
      Key tmpKey = child->getKey() & mask;
      tmpKey = tmpKey << bits;

      for(int i=child->firstParticle;i<=child->lastParticle;i++){
        myParticles[i].key = tmpKey;
        tmpKey++;
      }

#if INTERLIST_VER > 0
      child->startBucket=numBuckets;
#endif
      numBuckets++;
      if (node->getType() != Boundary) {
	  node->moments += child->moments;
	  node->bndBoxBall.grow(child->bndBoxBall);
	  node->iParticleTypes |= child->iParticleTypes;
          node->nSPH += child->nSPH;
	  }
      if (child->rungs > node->rungs) node->rungs = child->rungs;
    } else if (child->getType() == Empty) {
      child->remoteIndex = thisIndex;
    } else {
      if (child->getType() == Internal) child->remoteIndex = thisIndex;
      // else the index is already 0
      buildORBTree(child, level+1);
      // if we have a Boundary child, we will have to compute it's multipole
      // before we can compute the multipole of the current node (and we'll do
      // it in receiveRemoteMoments)
      if (child->getType() == Boundary) node->remoteIndex --;
      if (node->getType() != Boundary) {
	  node->moments += child->moments;
	  node->bndBoxBall.grow(child->bndBoxBall);
	  node->iParticleTypes |= child->iParticleTypes;
          node->nSPH += child->nSPH;
	  }
      if (child->rungs > node->rungs) node->rungs = child->rungs;
    }
#if INTERLIST_VER > 0
    bucketsBeneath += child->numBucketsBeneath;
#endif
  }

#if INTERLIST_VER > 0
  node->numBucketsBeneath = bucketsBeneath;
#endif

  /* The old version collected Boundary nodes, the new version collects NonLocal nodes */

  if (node->getType() == Internal) {
    calculateRadiusFarthestCorner(node->moments, node->boundingBox);
  }

}
/******************************************/

/**
 * Actual treebuild for each treepiece.  Each treepiece begins its
 * treebuild at the global root.  During the treebuild, the
 * nodeLookupTable, a mapping from keys to nodes, is constructed.
 * Also, the bucket list is constructed.  Constructing moments for the
 * boundary nodes requires requesting the moments of nodes on other
 * pieces.  After all the moments are constructed, the treepiece
 * passes its root to the DataManager via DataManager::notifyPresence.
 *
 * After the local treebuild is finished
 * DataManager::combineLocalTrees is called, and the treebuild phase
 * is finished.
 */

void TreePiece::startOctTreeBuild(CkReductionMsg* m) {
  delete m;

  if (dm == NULL) {
      dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
  }
  
  if (myNumParticles == 0) {
    bDriftPending = false;      // nothing to drift
    numBuckets = 0;
    bucketList.clear();
#ifdef PUSH_GRAVITY
    if(doMerge){
#endif
      // No particle assigned to this TreePiece
      if (verbosity > 3) ckerr << "TreePiece " << thisIndex << ": No particles, finished tree build" << endl;
      contribute(sizeof(callback), &callback, CkReduction::random, CkCallback(CkIndex_DataManager::combineLocalTrees((CkReductionMsg*)NULL), CProxy_DataManager(dataManagerID)));
#ifdef PUSH_GRAVITY
    }
    else{
      // if not merging, return control to mainchare
      contribute(callback);
    }
#endif
    return;
  }
  //CmiLock(dm->__nodelock);

  // The boundary particles are set to the splitters of the
  // neighboring pieces, i.e. the nearest particles that are not in
  // this treepiece.
  myPlace = dm->placeOf(thisIndex);
  if(myPlace == 0)
    myParticles[0].key = firstPossibleKey;

  if(myPlace == dm->responsibleIndex.size() - 1)
    myParticles[myNumParticles + 1].key = lastPossibleKey;

  CkAssert(myParticles[1].key >= myParticles[0].key);
  CkAssert(myParticles[myNumParticles + 1].key >= myParticles[myNumParticles].key);

  // The splits of the last build, if the keys and order were kept since
  splitHints.next = 0;
  splitHints.bReplay = bKeysKept && !splitHints.split.empty();
  if(!splitHints.bReplay) splitHints.split.clear();
  bKeysKept = false;

  // create the root of the global tree
  switch (useTree) {
  case Binary_Oct:
    pTreeNodes = takeNodePool();
    root = pTreeNodes->alloc_one(1, numTreePieces>1?Tree::Boundary:Tree::Internal, 0, myNumParticles+1, 0);
    root->particlePointer = &myParticles[1];
    break;
  case Oct_Oct:
    //root = new OctTreeNode(1, Tree::Boundary, 0, myNumParticles+1, 0);
    break;
  default:
    CkAbort("We should have never reached here!");
  }

  if (myPlace == 0) root->firstParticle ++;
  if (myPlace == dm->responsibleIndex.size()-1) root->lastParticle --;
  root->particleCount = myNumParticles;
  nodeLookupTable[(Tree::NodeKey)1] = root;

  root->boundingBox = boundingBox;
  numBuckets = 0;
  bucketList.clear();

  if(verbosity > 3)
    ckerr << "TreePiece " << thisIndex << ": Starting tree build" << endl;

#if INTERLIST_VER > 0
  root->startBucket=0;
#endif
  // recursively build the tree

  try {
#if defined MERGE_REMOTE_REQUESTS
        LocalTreeTraversal traversal;
        // 1. Construct top level of your tree first, being careful
        // not to send out requests for remote moments, and not
        // descending into treepiece-local portions of the tree
        // This is called the Remote tree
        RemoteTreeBuilder remoteTreeBuilder(this,false);
        traversal.dft(root,&remoteTreeBuilder,0);

        // 2. Next, merge these top-level trees, causing requests
        // to be sent out to the owners of the remote moments required
        // on this PE.
        dm->procMomentsEnter();
        bProcMoments = true;
        peTreeMergerProxy.ckLocalBranch()->mergeNonLocalRequests(root,this);

        // 3. Then, construct the treepiece-local portions of the tree
        // and respond to remote requests for local moments
        // 4. Finally, do a node-level merge on PE trees

        // Items 3 and 4 are performed after PE-level merge of trees has been done
        return;

#elif defined SPLIT_PHASE_TREE_BUILD
        LocalTreeTraversal traversal; 
        // Try to construct the non-local part of the tree: 
        // this results in early dispatch of remote moment
        // requests
        RemoteTreeBuilder w1(this,true);
        traversal.dft(root,&w1,0);

        // Then construct the local parts of the tree
        LocalTreeBuilder w2(this);
        traversal.dft(root,&w2,0);
        driftPendingDone();
#else
        /*
         * This should not happen since the tree build type is guaranteed to be specified
         * at configure-time. If, however, the Makefile is manually modified, then we want
         * to catch that error here.
         */
        #error "No valid tree build type specified"
#endif

	}
  catch (std::bad_alloc) {
	CkAbort("Out of memory in treebuild");
	}

  processRemoteRequestsForMoments();

  if(verbosity > 3){
    ckerr << "TreePiece " << thisIndex << ": Number of buckets: " << numBuckets << endl;
    ckerr << "TreePiece " << thisIndex << ": Finished tree build, resolving boundary nodes" << endl;
  }

  //CmiUnlock(dm->__nodelock);
  if (numTreePieces == 1) {
    treeBuildComplete();
  }
}

void TreePiece::sendRequestForNonLocalMoments(GenericTreeNode *pickedNode){
  int first, last;
  bool isShared = nodeOwnership(pickedNode->getKey(), first, last);
  if (last >= first) {
    // Choose a piece from among the owners from which to
    // request moments in such a way that if I am a piece with a
    // higher index, I request from a higher indexed treepiece.
    pickedNode->remoteIndex = getResponsibleIndex(first,last);
    // Pieces on the other PEs of this process may need the same node:
    // only the first one asks the owner, and passes the reply on.
    const NodeKey key = pickedNode->getKey();
    DataManager::ProcMoments m;
    CkEntryOptions opts;
    switch(dm->procMomentsRequest(key, thisIndex, m)) {
    case PROC_MOMENTS_SEND:
      // request the remote chare to fill this node with the Moments
      procMomentsAsked.insert(key);
      opts.setPriority((unsigned int) -110000000);
      {
        // Any PE of the owner's process can answer once the owner's local
        // tree is built (DataManager::requestRemoteMomentsNode).  The
        // owner's process is known from its earlier replies, else from
        // the location cache.
        int node = dm->nodeOfOwner(pickedNode->remoteIndex);
        if(node < 0) {
          const int pe = treeProxy.ckLocMgr()->whichPe(
              CkArrayIndex1D(pickedNode->remoteIndex));
          if(pe >= 0) node = CkNodeOf(pe);
        }
        const int sender = thisIndex;
        if(node >= 0)
          dMProxy[node].requestRemoteMomentsNode(1, &key,
              pickedNode->remoteIndex, &sender, &opts);
        else
          treeProxy[pickedNode->remoteIndex].requestRemoteMoments(key,
              thisIndex, &opts);
      }
      break;
    case PROC_MOMENTS_READY:
      opts.setPriority((unsigned int) -100000000);
      streamingProxy[thisIndex].receiveRemoteMoments(key, m.type,
        m.firstParticle, m.numParticles, m.remIdx, -1, m.moments, m.box,
        m.boxBall, m.iParticleTypes, m.nSPH, &opts);
      break;
    default:   // PROC_MOMENTS_WAIT: the piece that asked passes it on
      break;
    }
  }
}

void TreePiece::processRemoteRequestsForMoments(){
  double start = CmiWallTimer();
  // check all the pending requests in for RemoteMoments
  for (MomentRequestType::iterator iter = momentRequests.begin(); iter != momentRequests.end(); ) {
    NodeKey nodeKey = iter->first;
    GenericTreeNode *node = keyToNode(nodeKey);
    CkVec<int> *l = iter->second;
    CkAssert(node != NULL);
    // we actually need to increment the iterator before deleting the element,
    // otherwise the iterator lose its validity!
    iter++;
    if (node->getType() == Empty || node->moments.totalMass > 0) {
      for (int i=0; i<l->length(); ++i) {
          CkEntryOptions opts;
          opts.setPriority((unsigned int) -100000000);
	  streamingProxy[(*l)[i]].receiveRemoteMoments(nodeKey, node->getType(),
      node->firstParticle, node->particleCount, thisIndex, CkMyNode(),
      node->moments,
      node->boundingBox, node->bndBoxBall, node->iParticleTypes,
              node->nSPH, &opts);
      }
      delete l;
      momentRequests.erase(node->getKey());
    }
  }
  traceUserBracketEvent(tbFlushRequestsUE,start,CmiWallTimer());

}

void NonEmptyTreePieceCounter::addLocation(CkLocation &loc){
  const int *indexData = loc.getIndex().data();
  TreePiece *tp = treeProxy[indexData[0]].ckLocal();
  int np = tp->getNumParticles();
  if(np > 0) count++;
}

void NonEmptyTreePieceCounter::reset() {
  count = 0;
}

void TreePiece::mergeNonLocalRequestsDone(){
  // 3. Construct the treepiece-local portions of the tree

  MERGE_REMOTE_REQUESTS_VERBOSE(("[%d] mergeNonLocalRequestsDone\n", thisIndex));

  LocalTreeTraversal traversal;
  LocalTreeBuilder localTreeBuilder(this);
  traversal.dft(root,&localTreeBuilder,0);
  driftPendingDone();
  localTreeBuildComplete = true;
#ifndef COLLISION
  // The buckets cover all particles: their rungs and types bound those of
  // the particles (collisions change rungs everywhere: no bounds there).
  iRungBound = 0;
  for(unsigned int j = 0; j < numBuckets; ++j)
      if(bucketList[j]->rungs > iRungBound)
          iRungBound = bucketList[j]->rungs;
  bRungBounds = true;
  bBucketTypes = true;
#endif
  dm->momentsServerBuilt(thisIndex);

  // at this point, I might have completed building
  // the entire tree, since:
  // (a) I must have finished building the 
  //     RemoteTree, otherwise the PETreeMerger 
  //     wouldn't have invoked this method on me
  
  // (b) I might have received all the moments for
  //     which I was a client
  
  // 4. Respond to remote requests for local moments
  processRemoteRequestsForMoments();

  // If none of the root's children will be updated
  // with remote moments, we are done
  if(root->remoteIndex == thisIndex){
    treeBuildComplete();
  }
}

/// Determine who are all the owners of this node
/// @return true if the caller is part of the owners, false otherwise
bool TreePiece::nodeOwnership(const Tree::NodeKey nkey, int &firstOwner, int &lastOwner) {

  if(useTree == Binary_ORB){ // Added for ORB Trees
    int keyLevel=0;
    Key tmpKey = Key(nkey);
    while(tmpKey > 1){
      tmpKey >>= 1;
      keyLevel++;
    }
    if(keyLevel >= chunkRootLevel){
      tmpKey = nkey >> (keyLevel-chunkRootLevel);
      tmpKey = tmpKey - (1 << chunkRootLevel);
      firstOwner = tmpKey;
      lastOwner = tmpKey;
    }
    else{
      tmpKey = nkey << (chunkRootLevel - keyLevel);
      tmpKey = tmpKey - (1 << chunkRootLevel);
      firstOwner = tmpKey;

      Key mask = (1 << (chunkRootLevel - keyLevel)) - 1;
      tmpKey = nkey << (chunkRootLevel - keyLevel);
      tmpKey = tmpKey - (1 << chunkRootLevel);
      tmpKey = tmpKey + mask;
      lastOwner = tmpKey;
    }
  }
  else{
      // From the nodekey determine the particle keys that bound this node.
    Key firstKey = Key(nkey);
    Key lastKey = Key(nkey + 1);
    const Key mask = Key(1) << KeyBits;
    while (! (firstKey & mask)) {
      firstKey <<= 1;
      lastKey <<= 1;
    }
    firstKey &= ~mask;
    lastKey &= ~mask;
    lastKey -= 1;

    vector<SFC::Key>::iterator locLeft;
    locLeft = lower_bound(dm->boundaryKeys.begin(), dm->boundaryKeys.end(), firstKey);
    if (locLeft != dm->boundaryKeys.begin()) {
      locLeft--;
    }

    vector<SFC::Key>::iterator locRight;
    locRight = lower_bound(locLeft, dm->boundaryKeys.end(), lastKey);
    if (locRight == dm->boundaryKeys.end()) {
      locRight--;
    }

    firstOwner = (locLeft - dm->boundaryKeys.begin());
    lastOwner = (locRight - dm->boundaryKeys.begin() - 1);

#if COSMO_PRINT > 1
    std::string str = keyBits(nkey,KeyBits);
    CkPrintf("[%d] NO: key=%s, first=%d, last=%d\n",thisIndex,str.c_str(),locLeft-dm->splitters,locRight-dm->splitters);
#endif
  }
  return (myPlace >= firstOwner && myPlace <= lastOwner);
}

/// When the node is found to be null, find the owner and forward the request.
bool TreePiece::sendFillReqNodeWhenNull(CkCacheRequestMsg<KeyType> *msg) {
    // Find the true owner
    int first, last;
    bool bIsShared = nodeOwnership(msg->key, first, last);
    if(verbosity > 1) {
        CkPrintf("fillRequest empty piece %d: %d %d %d %s\n", thisIndex,
            first, last, bIsShared, make_formatted_string(msg->key).c_str());
        CkPrintf("fillRequest resp. pieces %d: %d %d\n", thisIndex,
                   getResponsibleIndex(first, first),
                   getResponsibleIndex(last, last));
    }
    int iResp = getResponsibleIndex(first, last);
    if(myPlace < 0) {
        // I hold no domain (no entry in responsibleIndex), so every owner
        // of this key is another piece.
        treeProxy[iResp].fillRequestNode(msg);
        return true;
    }
    // Handle the case where the chosen "owner" happens to be empty.
    if(getResponsibleIndex(last, last) == thisIndex)
        iResp = getResponsibleIndex(first, first);
    else {
        if(last > myPlace)
            iResp = dm->responsibleIndex[myPlace + 1];
    }
    if(iResp != thisIndex) {
        treeProxy[iResp].fillRequestNode(msg);
        return true;
    }

    // Last ditch effort to find the node
    CkAssert(myNumParticles > 0);

  Tree::NodeKey key = msg->key;
  KeyType firstKey = KeyType(key);
  KeyType lastKey = KeyType(key + 1);
  const KeyType mask = KeyType(1) << KeyBits;
  while (! (firstKey & mask)) {
    firstKey <<= 1;
    lastKey <<= 1;
  }
  firstKey &= ~mask;
  lastKey &= ~mask;
  lastKey -= 1;

  // If the firstkey of the requested key is greater than the last particle key,
  // then this node may be with the right neighbor
  if (myParticles[myNumParticles].key < firstKey
      && myPlace < (int)dm->responsibleIndex.size()-1) {
      int iNextIndex = dm->responsibleIndex[myPlace + 1];
      treeProxy[iNextIndex].fillRequestNode(msg);
      return true;
  }
  // If the lastkey of the requested key is less than the first particle key,
  // then this node may be with the left neighbor
  else if (myParticles[1].key > lastKey && myPlace > 0) {
      int iPrevIndex = dm->responsibleIndex[myPlace - 1];
      treeProxy[iPrevIndex].fillRequestNode(msg);
      return true;
  }
  return false;
}

/// \brief entry method to obtain the moments of a node
void TreePiece::requestRemoteMoments(const Tree::NodeKey key, int sender) {
  GenericTreeNode *node = keyToNode(key);
  if (node != NULL
      && node->getType() != NonLocalBucket  // If it's a non-local
                                            // bucket, punt to real
                                            // owner, because we need
                                            // particle information
      && (node->getType() == Empty || node->moments.totalMass > 0)) {
      CkEntryOptions opts;
      opts.setPriority((unsigned int) -100000000);
      streamingProxy[sender].receiveRemoteMoments(key, node->getType(),
        node->firstParticle, node->particleCount, thisIndex, CkMyNode(),
        node->moments,
        node->boundingBox, node->bndBoxBall, node->iParticleTypes,
          node->nSPH, &opts);
      return;
  }

  // If this piece has no particles send the request elsewhere
  if(myNumParticles == 0) {
      int first, last;
      bool bIsShared = nodeOwnership(key, first, last);
      if(verbosity > 0) {
          CkPrintf("requestRemote empty piece %d: %d %d %d\n", thisIndex,
                   first, last, bIsShared);
          CkPrintf("requestRemote resp. pieces %d: %d %d\n", thisIndex,
                   getResponsibleIndex(first, first),
                   getResponsibleIndex(last, last));
      }
      int iResp = getResponsibleIndex(first, first);
      if (iResp == thisIndex)
          iResp = getResponsibleIndex(last, last);
      CkAssert(iResp !=  thisIndex);
      streamingProxy[iResp].requestRemoteMoments(key, sender);
      return;
      }

  // If this node is NULL and outside this TP range (last Particle < key firstKey)
  // and if so send it to my right neighbor.
  // If the TP first particle > key last key, then send it to my left neighbor.
  Key firstKey = Key(key);
  Key lastKey = Key(key + 1);
  const Key mask = Key(1) << KeyBits;
  while (! (firstKey & mask)) {
    firstKey <<= 1;
    lastKey <<= 1;
  }
  firstKey &= ~mask;
  lastKey &= ~mask;
  lastKey -= 1;

  if (myParticles[myNumParticles].key < firstKey
      && myPlace < (int)dm->responsibleIndex.size()-1) {
      int iNextIndex = dm->responsibleIndex[myPlace + 1];
      streamingProxy[iNextIndex].requestRemoteMoments(key, sender);
  } else if (myParticles[1].key > lastKey && myPlace > 0) {
      int iPrevIndex = dm->responsibleIndex[myPlace - 1];
      streamingProxy[iPrevIndex].requestRemoteMoments(key, sender);
  } else {

    // Save request for when we've calculated the moment.
    CkVec<int> *l = momentRequests[key];
    if (l == NULL) {
      l = new CkVec<int>();
      momentRequests[key] = l;
    }
    l->push_back(sender);
  }
}

/// \brief Answer a moment request from another PE of this process, after
/// the local tree is built (DataManager::requestRemoteMomentsNode).  Only
/// Internal and Bucket nodes: they do not change until the next tree
/// build.
/// @return false if the request must go to this piece instead
bool TreePiece::serveRemoteMomentsShared(const Tree::NodeKey key,
                                         int sender) {
  GenericTreeNode *node = keyToNode(key);
  if(node == NULL) return false;
  const NodeType type = node->getType();
  if((type != Internal && type != Bucket) || !(node->moments.totalMass > 0))
    return false;
  CkEntryOptions opts;
  opts.setPriority((unsigned int) -100000000);
  streamingProxy[sender].receiveRemoteMoments(key, type,
    node->firstParticle, node->particleCount, thisIndex, CkMyNode(),
    node->moments,
    node->boundingBox, node->bndBoxBall, node->iParticleTypes,
    node->nSPH, &opts);
  return true;
}

/// \brief response from requestRemoteMoments
void TreePiece::receiveRemoteMoments(const Tree::NodeKey key,
				     Tree::NodeType type,
				     int firstParticle,
				     int numParticles,
             int remIdx, int remNode,
				     const MultipoleMoments& moments,
				     const OrientedBox<double>& box,
				     const OrientedBox<double>& boxBall,
                                     const unsigned int iParticleTypes,
                                     const int64_t nSPH) {
  GenericTreeNode *node = keyToNode(key);
  CkAssert(node != NULL);
  MERGE_REMOTE_REQUESTS_VERBOSE(("[%d] receiveRemoteMoments %llu\n",thisIndex,key));
  if(remNode >= 0) dm->learnNodeOfOwner(remIdx, remNode);
  // assign the incoming moments to the node
  if (type == Empty) node->makeEmpty();
  else {
    if (type == Bucket || type == NonLocalBucket) {
      node->setType(NonLocalBucket);
      node->firstParticle = firstParticle;
      node->lastParticle = firstParticle + numParticles - 1;
    }
    node->particleCount = numParticles;
    node->moments = moments;
    node->boundingBox = box;
    node->bndBoxBall = boxBall;
    node->iParticleTypes = iParticleTypes;
    node->nSPH = nSPH;
    node->remoteIndex = remIdx;
  }

#ifdef MERGE_REMOTE_REQUESTS
  if(!procMomentsAsked.empty() && procMomentsAsked.erase(key)) {
    // pass the reply on to the pieces of this process that need it too
    DataManager::ProcMoments m;
    m.type = type;
    m.firstParticle = firstParticle;
    m.numParticles = numParticles;
    m.remIdx = remIdx;
    m.moments = moments;
    m.box = box;
    m.boxBall = boxBall;
    m.iParticleTypes = iParticleTypes;
    m.nSPH = nSPH;
    std::vector<int> waiting;
    dm->procMomentsArrived(key, m, waiting);
    for(int w : waiting) {
      CkEntryOptions opts;
      opts.setPriority((unsigned int) -100000000);
      streamingProxy[w].receiveRemoteMoments(key, type, firstParticle,
        numParticles, remIdx, -1, moments, box, boxBall, iParticleTypes, nSPH,
        &opts);
    }
  }
  deliverMomentsToClients(node);
#endif
 
  // look if we can compute the moments of some ancestors, and eventually send
  // them to a requester
  GenericTreeNode *parent = node->parent;
  if(parent != NULL){
    CkAssert(parent->getType() == Boundary);
    parent->remoteIndex++;
  }

#ifdef MERGE_REMOTE_REQUESTS
 // If we are merging remote requests, since we only build the skeleton
  // top-level tree (i.e. RemoteTree) in the first pass (RemoteTreeBuilder)
  // we might not have computed the moments of internal siblings of this node
  // Moreover, we do not decrement the remoteIndex of the parent for these 
  // Internal children whose moments have not yet been computed. Therefore, 
  // we want to avoid the situation wherein a Boundary parent node's non-Internal
  // child's moments are received in this invocation, but the moments of the
  // parent have not yet been computed. We can be sure that the Internal childrens'
  // moments have been computed when the LocalTreeBuilder has finished
  if(!localTreeBuildComplete) return;
#endif

  while (parent != NULL && 
         parent->remoteIndex == 0) {
    GenericTreeNode *parentsParent = boundaryParentReady(parent);
#ifdef MERGE_REMOTE_REQUESTS
    deliverMomentsToClients(parent);
#endif
    parent = parentsParent;
  }

  if (parent == NULL) {
    // if we are here then we are at the root, and thus we have finished to get
    // all moments
    treeBuildComplete();
  }
}

GenericTreeNode *TreePiece::boundaryParentReady(GenericTreeNode *parent){
  // compute the multipole for the parent
  MERGE_REMOTE_REQUESTS_VERBOSE(("[%d] boundaryParentReady %llu\n",thisIndex,parent->getKey()));
  parent->particleCount = 0;
  parent->remoteIndex = thisIndex; // reset the reference index to ourself
  GenericTreeNode *child;
  for (unsigned int i=0; i<parent->numChildren(); ++i) {
    child = parent->getChildren(i);
    parent->particleCount += child->particleCount;
    accumulateMomentsFromChild(parent,child);
  }
  calculateRadiusFarthestCorner(parent->moments, parent->boundingBox);
  // check if someone has requested this node
  MomentRequestType::iterator iter;
  if ((iter = momentRequests.find(parent->getKey())) != momentRequests.end()) {
    CkVec<int> *l = iter->second;
    for (int i=0; i<l->length(); ++i) {
      CkEntryOptions opts;
      opts.setPriority((unsigned int) -100000000);
      streamingProxy[(*l)[i]].receiveRemoteMoments(parent->getKey(),
        parent->getType(), parent->firstParticle, parent->particleCount,
        thisIndex, CkMyNode(), parent->moments, parent->boundingBox,
        parent->bndBoxBall,
          parent->iParticleTypes, parent->nSPH, &opts);
    }
    delete l;
    momentRequests.erase(parent->getKey());
  }

  // go to the next ancestor
  GenericTreeNode *node = parent;
  parent = node->parent;
  // we just computed the current parent's child's
  // moments. The current parent must be a Boundary
  if(parent != NULL){
    CkAssert(parent->getType() == Boundary);
    parent->remoteIndex++;
  }

  return parent;
}

void TreePiece::accumulateMomentsFromChild(GenericTreeNode *parent, GenericTreeNode *child){
  parent->moments += child->moments;
  parent->boundingBox.grow(child->boundingBox);
  parent->bndBoxBall.grow(child->bndBoxBall);
  parent->iParticleTypes |= child->iParticleTypes;
  parent->nSPH += child->nSPH;
}

/// @brief determine if moments of node have been requested.
///
/// This is used by MERGE_REMOTE_REQUESTS to distribute the received
/// moments among Treepieces on a core.
void TreePiece::deliverMomentsToClients(GenericTreeNode *node){
  std::map<NodeKey,NonLocalMomentsClientList>::iterator it;
  it = nonLocalMomentsClients.find(node->getKey());
  if(it == nonLocalMomentsClients.end()) return;

  CkAssert(it->second.targetNode == node);
  deliverMomentsToClients(it);
}

/// @brief send moments to all the pieces that have requested them.
///
/// This is used by MERGE_REMOTE_REQUESTS to distribute the received
/// moments among Treepieces on a core.
void TreePiece::deliverMomentsToClients(const std::map<NodeKey,NonLocalMomentsClientList>::iterator &it){
  NonLocalMomentsClientList &entry = it->second;
  CkVec<NonLocalMomentsClient> &clients = entry.clients;
  GenericTreeNode *node = entry.targetNode;

  CkAssert(node->remoteIndex >= 0);

  for(int i = 0; i < clients.length(); i++){
    MERGE_REMOTE_REQUESTS_VERBOSE(("[%d] send %llu (%s) moments to %d\n", thisIndex, node->getKey(), typeString(node->getType()),clients[i].clientTreePiece->getIndex()));
    clients[i].clientTreePiece->receiveRemoteMoments(node->getKey(),node->getType(),
      node->firstParticle,node->particleCount,node->remoteIndex,-1,
        node->moments,
        node->boundingBox,node->bndBoxBall,node->iParticleTypes,
        node->nSPH);
  }
  clients.clear();
  nonLocalMomentsClients.erase(it);

}

void TreePiece::treeBuildComplete(){

#ifdef MERGE_REMOTE_REQUESTS
  MERGE_REMOTE_REQUESTS_VERBOSE(("[%d] treeBuildComplete\n", thisIndex));
  // reset
  CkAssert(localTreeBuildComplete);
  localTreeBuildComplete = false;
  CkAssert(nonLocalMomentsClients.empty());
  CkAssert(procMomentsAsked.empty());
  if(bProcMoments) {
    bProcMoments = false;
    dm->procMomentsLeave();
  }
#endif

#ifdef PUSH_GRAVITY
  if(doMerge){
#endif

    dm->notifyPresence(root, this);
    contribute(sizeof(callback), &callback, CkReduction::random, CkCallback(CkIndex_DataManager::combineLocalTrees((CkReductionMsg*)NULL), CProxy_DataManager(dataManagerID)));

#ifdef PUSH_GRAVITY
  }
  else{
    // if not merging, return control to mainchare
    contribute(callback);
  }
#endif
}

/// @brief is this a periodic replica?
bool bIsReplica(int reqID)
{
    int offsetcode = reqID >> 22;
    int x = (offsetcode & 0x7) - 3;
    int y = ((offsetcode >> 3) & 0x7) - 3;
    int z = ((offsetcode >> 6) & 0x7) - 3;

    return x || y || z;
    }

/// @brief Given a requestID, return the bucket number.
int decodeReqID(int reqID)
{
    const int offsetmask = 0x1ff << 22;

    return reqID & (~offsetmask);
    }

/// @brief Given a bucket number and a periodic offset, encode these
/// into one number.
int encodeOffset(int reqID, int x, int y, int z)
{
    // Bit limitations follow
    CkAssert(x > -4 && x < 4);
    CkAssert(y > -4 && y < 4);
    CkAssert(z > -4 && z < 4);
    // Replica in each direction is mapped to 0-7 range
    int offsetcode = (x + 3) | ((y+3) << 3) | ((z+3) << 6);

    // Assume we only have 32 bits to work with (minus sign bit)
    // 4 million buckets is our limitation
    CkAssert(reqID < (1 << 22));
    return reqID | (offsetcode << 22);
    }

/// Add reqID to encoded offset
int reEncodeOffset(int reqID, int offsetID)
{
    const int offsetmask = 0x1ff << 22;

    return reqID | (offsetmask & offsetID);
}


/**
 * Initialize all particles for gravity force calculation.
 * This includes zeroing out the acceleration and potential.
 * @returns Number of active particles on this TreePiece.
 */
int TreePiece::initBuckets() {
  int ewaldCondition = (bEwald ? 0 : 1);
  int nActive = 0;
  for (unsigned int j=0; j<numBuckets; ++j) {
    GenericTreeNode* node = bucketList[j];

    // TODO: active bounds may give a performance boost in the
    // multi-timstep regime.
    // node->boundingBox.reset();  // XXXX dangerous should have separate
				// Active bounds
    if (!bRungBounds || node->rungs >= gravActiveRung)
    for(int i = node->firstParticle; i <= node->lastParticle; ++i) {
      if (myParticles[i].rung >= gravActiveRung) {
        nActive++;
        myParticles[i].treeAcceleration = 0;
        myParticles[i].potential = 0;
	myParticles[i].dtGrav = 0;
	// node->boundingBox.grow(myParticles[i].position);
        if(bComove && !bPeriodic) {
            /*
             * Add gravity from the rest of the
             * Universe.  This adds force and
             * potential from a uniform (negative!)
             * density sphere.
             */
            myParticles[i].treeAcceleration = dRhoFac*myParticles[i].position;
            myParticles[i].potential = -0.5*dRhoFac*myParticles[i].position.lengthSquared();
            myParticles[i].dtGrav = dRhoFac;
            }
      }
    }
    bucketReqs[j].finished = ewaldCondition;

/*#if COSMO_DEBUG > 1
    if(iterationNo==1 || listMigrated==true){
      std::set<Tree::NodeKey> *list = new std::set<Tree::NodeKey>();
      bucketcheckList.push_back(*list);
    }
#endif*/
  }
  bBucketsInited = true;
#if COSMO_DEBUG > 1 || defined CHANGA_REFACTOR_WALKCHECK || defined CHANGA_REFACTOR_WALKCHECK_INTERLIST
  bucketcheckList.resize(numBuckets);
#endif
  return nActive;
}

void TreePiece::startNextBucket() {
  int currentBucket = sLocalGravityState->currentBucket;
  if(currentBucket >= numBuckets)
    return;

#if INTERLIST_VER > 0
  // no need to do the following, because interlist walk and interlist compute are only
  // ever associated with each other, unlike the topdown walk, which may be associated
  // with gravity or prefetch objects
  // sInterListWalk->init(sGravity, this);

  GenericTreeNode *lca;		// Least Common Ancestor
  // check whether we have a valid lca. for the first bucket
  // (currentBucket == 0) the lca must be set to the highest point
  // in the local tree that contains bucket 0 (i.e., root).
  lca = getStartAncestor(currentBucket, prevBucket, root);

  int lcaLevel = lca->getLevel(lca->getKey());

  // set opt
  sGravity->init(lca, gravActiveRung, sLocal);
  // must set lowest node here
#ifdef CHANGA_REFACTOR_MEMCHECK
  CkPrintf("startNextBucket memcheck after init\n");
  CmiMemoryCheck();
#endif

#else
  GenericTreeNode *target = bucketList[currentBucket];

  sTopDown->init(sGravity, this);
  sGravity->init(target, gravActiveRung, sLocal);
#endif

#if INTERLIST_VER > 0
    DoubleWalkState *lstate = (DoubleWalkState *)sLocalGravityState;
    if(!lstate->placedRoots[0]){
      lstate->placedRoots[0] = true;
#endif
      for(int cr = 0; cr < numChunks; cr++){
#ifdef DISABLE_NODE_TREE
        GenericTreeNode *chunkRoot = keyToNode(prefetchRoots[cr]);
#else
        GenericTreeNode *chunkRoot = dm->chunkRootToNode(prefetchRoots[cr]);
#endif
        if(chunkRoot != 0){
          for(int x = -nReplicas; x <= nReplicas; x++) {
            for(int y = -nReplicas; y <= nReplicas; y++) {
              for(int z = -nReplicas; z <= nReplicas; z++) {
#if INTERLIST_VER > 0
                // place chunk root on chklist of lcaLevel:
                OffsetNode on;
                on.node = chunkRoot;
                // value of currentBucket doesn't matter
                on.offsetID = encodeOffset(0, x,y,z);
                lstate->chklists[lcaLevel].enq(on);
#else
                // last -1 arg is the activeWalkIndex
                sTopDown->walk(chunkRoot, sLocalGravityState, -1, encodeOffset(currentBucket, x,y,z), -1);
#endif
              }
            }
          }
        }
      }
#if INTERLIST_VER > 0

#ifdef CHANGA_REFACTOR_MEMCHECK
      CkPrintf("startNextBucket memcheck after enq\n");
      CmiMemoryCheck();
#endif
    }
#endif
#if INTERLIST_VER > 0
    // all nodes to walk on have been enqueued, call walk
    // lca is the node the dft starts from.
    // sIntersListStateLocal contains the nodes to be walked on
    // last -1 arg is the activeWalkIndex
    // second last -1 arg is reqID. Because it doesn't make sense in this case,
    // we send the currentBucket number instead (as target)
    // third last -1 arg is chunk
    sInterListWalk->walk(lca, sLocalGravityState, -1, currentBucket, -1);
#ifdef CHANGA_REFACTOR_MEMCHECK
    CkPrintf("startNextBucket memcheck after walk\n");
    CmiMemoryCheck();
#endif

#endif
}

/*inline*/
void TreePiece::finishBucket(int iBucket) {
  BucketGravityRequest *req = &bucketReqs[iBucket];
  int remaining;

  remaining = sRemoteGravityState->counterArrays[0][iBucket]
              + sLocalGravityState->counterArrays[0][iBucket];

  CkAssert(remaining >= 0);
#ifdef COSMO_PRINT
  CkPrintf("[%d %d] Is finished %d? finished=%d, %d still missing; remote %d local %d!\n",
           CkMyPe(), thisIndex,iBucket,req->finished, remaining,
           sRemoteGravityState->counterArrays[0][iBucket], sLocalGravityState->counterArrays[0][iBucket]);
#endif

  // XXX finished means Ewald is done.
  if(req->finished && remaining == 0) {
    sLocalGravityState->myNumParticlesPending -= 1;

#ifdef COSMO_PRINT_BK
    CkPrintf("[%d %d] Finished bucket %d, %d buckets remaining\n",CkMyPe(), thisIndex,iBucket, sLocalGravityState->myNumParticlesPending);
#endif

    if(sLocalGravityState->myNumParticlesPending == 0) {
#ifdef CUDA
      if (!bUseCpu) {
        for (int i = 0; i < numPEListProxies; i++) {
          PEListProxies[i]->ckLocalBranch()->finishWalk();
        }
      }
#endif

      if(verbosity>1){
#if COSMO_STATS > 0
        CkPrintf("[%d] TreePiece %d finished with bucket %d , openCriterions:%lld\n",CkMyPe(),thisIndex,iBucket,numOpenCriterionCalls);
#else
        CkPrintf("[%d] TreePiece %d finished with bucket %d\n",CkMyPe(),thisIndex,iBucket);
#endif
      }

      if (bUseCpu) continueWrapUp();
    }
  }
}

#ifdef CUDA
/// @brief Fill GPU buffer with particle data
/// @param msg A struct containing info on where to write in the shared buffer
void TreePiece::fillGPUBuffer(fillGPUMsg *msg)
{
    int partIndex = msg->partIndex;
    int nParts = msg->nParts;

    CompactPartData *aLocalParts = dm->getBufLocalParts();
    CudaMultipoleMoments *aLocalMoments = dm->getLocalMoments();
    getDMParticles(aLocalParts, partIndex);
    int *aActiveList = dm->getBufActiveList();
    if (aActiveList != NULL) {
        // Buffer indices of the active particles, counted as initBuckets
        // counts them
        int iActive = msg->activeIndex;
        for (unsigned int j = 0; j < numBuckets; ++j) {
            GenericTreeNode *bucket = bucketList[j];
            if (bRungBounds && bucket->rungs < gravActiveRung)
                continue;
            for (int i = bucket->firstParticle; i <= bucket->lastParticle; ++i)
                if (myParticles[i].rung >= gravActiveRung)
                    aActiveList[iActive++] = bucket->bucketArrayIndex + i - bucket->firstParticle;
        }
        CkAssert(iActive - msg->activeIndex == getNumActiveParticles());
    }
#ifdef GPU_LOCAL_TREE_WALK
    // set the bucketStart and bucketSize for each bucket Node
    for (int j = 0; j < numBuckets; ++j) {
	GenericTreeNode *bucketNode = bucketList[j];
	int id = bucketNode->nodeArrayIndex;
        CkAssert(id >= 0);
	aLocalMoments[id].bucketStart = bucketNode->bucketArrayIndex;
	aLocalMoments[id].bucketSize = bucketNode->lastParticle
	    - bucketNode->firstParticle + 1;
    }
    // tell each particle which node it belongs to
    for (int j = 0; j < numBuckets; ++j) {
      GenericTreeNode *bucketNode = bucketList[j];
      int id = bucketNode->nodeArrayIndex;
      CkAssert(id >= 0);
      int start = aLocalMoments[id].bucketStart;
      int end = start + aLocalMoments[id].bucketSize;
      for (int k = start; k < end; k ++) {
        aLocalParts[k].nodeId = id;
      }
    }
#endif
    delete msg;
    bGPUBufferFilled = 1;
    dm->transferLocalToGPU(nParts);
}

/// @brief update particle accelerations with GPU results
void TreePiece::updateParticles(intptr_t data, int partIndex) {
    VariablePartData *deviceParticles = ((UpdateParticlesStruct *)data)->buf;

    if(getNumActiveParticles() > 0) {
        for(int j = 1; j <= myNumParticles; j++){
            if(isActive(j)){
    #ifndef CUDA_NO_ACC_UPDATES
                myParticles[j].treeAcceleration.x += deviceParticles[partIndex].a.x;
                myParticles[j].treeAcceleration.y += deviceParticles[partIndex].a.y;
                myParticles[j].treeAcceleration.z += deviceParticles[partIndex].a.z;
                myParticles[j].potential += deviceParticles[partIndex].potential;
                myParticles[j].dtGrav = fmax(myParticles[j].dtGrav,
                                             deviceParticles[partIndex].dtGrav);
    #endif
                }
            partIndex++;
        }
    }
    dm->updateParticlesFreeMemory((UpdateParticlesStruct *)data);
    if(getNumActiveParticles() > 0)
        continueWrapUp();       // Only appropriate if a walk was
                                // actually started
}
#endif

void TreePiece::continueWrapUp(){
#ifdef CHECK_WALK_COMPLETIONS
  CkPrintf("[%d] markWalkDone TreePiece::continueWrapUp\n", thisIndex);
#endif

#ifdef CACHE_MEM_STATS
  memWithCache = CmiMemoryUsage()/(1024*1024);
#endif
  nNodeCacheEntries = cacheNode.ckLocalBranch()->getCache()->size();
  nPartCacheEntries = cacheGravPart.ckLocalBranch()->getCache()->size();

  markWalkDone();

  if(verbosity > 4){
    ckerr << "TreePiece " << thisIndex << ": My particles are done"
      << endl;
  }
}

void TreePiece::doAllBuckets(){
#if COSMO_DEBUG > 0
  auto file_name = make_formatted_string("tree.%d.%d",thisIndex,iterationNo);
  char const* fout = file_name.c_str();
  ofstream ofs(fout);
  printTree(root,ofs);
  ofs.close();
  report();
#endif

#ifdef GPU_LOCAL_TREE_WALK
  if (bUseCpu)
#endif
  {
    dummyMsg *msg = new (8*sizeof(int)) dummyMsg;
    *((int *)CkPriorityPtr(msg)) = 2 * numTreePieces * numChunks + thisIndex + 1;
    CkSetQueueing(msg,CK_QUEUEING_IFIFO);

    thisProxy[thisIndex].nextBucket(msg);
  }
}

/// @brief Call finishBucket for all buckets on this node
///        Used by local tree walk and Ewald GPU operations
/// @param fromEwald Flags whether this function was called after an Ewald calculation
void TreePiece::cudaFinishAllBuckets(int fromEwald){
  ListCompute *listcompute = (ListCompute *) sGravity;
  DoubleWalkState *state = (DoubleWalkState *)sLocalGravityState;

  for (int i = 0; i < numBuckets; ++i) {
    if (fromEwald) bucketReqs[i].finished = 1;
    else state->counterArrays[0][i]--;
    finishBucket(i);
  }
}

/// @brief Call finishBucket for a subset of buckets on this node
///        Used by PEList after an interaction list has been sent to the GPU
/// @param affectedBuckets Indices of buckets involved in the interaction
/// @param numBuckets Size of the affectedBuckets array
/// @param bRemote Flag to indicate whether to update remote gravity bookkeeping
void TreePiece::cudaFinishAffectedBuckets(int *affectedBuckets, int numBuckets, int bRemote) {
  DoubleWalkState *state;
  if (bRemote) state = (DoubleWalkState *)sRemoteGravityState;
  else state = (DoubleWalkState *)sLocalGravityState;

  int bucket;

  for (int i = 0; i < numBuckets; ++i) {
    bucket = affectedBuckets[i];
    state->counterArrays[0][bucket]--;
    finishBucket(bucket);
  }
}

void TreePiece::nextBucket(dummyMsg *msg){
  unsigned int i=0;

  int currentBucket = sLocalGravityState->currentBucket;
  if(verbosity >= 4)
	CkPrintf("[%d] walking bucket %d\n", thisIndex, currentBucket);	

  bool useckloop = false;
  int yield_num = _yieldPeriod;
#if INTERLIST_VER > 0

#ifndef CUDA
  LoopParData* lpdata;
  int tmpBucketBegin;
  if (bUseCkLoopPar && otherIdlePesAvail()) {
    useckloop = true;
    // This value was chosen to be 2*Nodesize so that we have enough buckets for
    // all the PEs in the node and also giving some extra for load balance.
    yield_num = 2 * CkMyNodeSize();
    lpdata = new LoopParData();
    lpdata->tp = this;
    tmpBucketBegin = currentBucket;
  }
#endif

  sInterListWalk->init(sGravity, this);
#endif
  while(i<yield_num && currentBucket<numBuckets) {
    GenericTreeNode *target = bucketList[currentBucket];
    if(target->rungs >= gravActiveRung){
#ifdef CHANGA_REFACTOR_INTERLIST_PRINT_BUCKET_START_FIN
      CkPrintf("[%d] local bucket active %d buckRem: %d + %d \n", thisIndex, currentBucket, sRemoteGravityState->counterArrays[0][currentBucket], sLocalGravityState->counterArrays[0][currentBucket]);
#endif
      // construct lists
      startNextBucket();
#if INTERLIST_VER > 0
      // do computation
      GenericTreeNode *lowestNode = ((DoubleWalkState *) sLocalGravityState)->lowestNode;
      int startBucket, end;

      getBucketsBeneathBounds(lowestNode, startBucket, end);

      CkAssert(currentBucket >= startBucket);

#if !defined(CUDA)
      if (useckloop) {
        lpdata->lowNodes.insertAtEnd(lowestNode);
        lpdata->bucketids.insertAtEnd(currentBucket);

        CkVec<OffsetNode> cl;
        CkVec<RemotePartInfo> rp;
        CkVec<LocalPartInfo> lp;
        // Populate the list with nodes and particles with which the force is
        // calculated.
        sGravity->fillLists(sLocalGravityState, this, -1, currentBucket,
            end, cl, rp, lp);
        lpdata->chunkids.insertAtEnd(-1);
        lpdata->clists.insertAtEnd(cl);
        lpdata->rpilists.insertAtEnd(rp);
        lpdata->lpilists.insertAtEnd(lp);
      } else
#endif
	{
        sGravity->stateReady(sLocalGravityState, this, -1, currentBucket, end);
      }
#ifdef CHANGA_REFACTOR_MEMCHECK
      CkPrintf("active: nextBucket memcheck after stateReady\n");
      CmiMemoryCheck();
#endif
      // book-keeping
#if COSMO_PRINT_BK > 1 
      CkPrintf("[%d] active local bucket book-keep\n", thisIndex);
#endif

      int numActualBuckets = doBookKeepingForTargetActive(currentBucket, end,
          -1, !useckloop, sLocalGravityState);

#ifdef CHANGA_REFACTOR_MEMCHECK
      CkPrintf("active: nextBucket memcheck after book-keeping (prev: %d, curr: %d, i: %d)\n", prevBucket, currentBucket, i);
      CmiMemoryCheck();
#endif
      // current target is active, so it will be
      // ok to mark it as prev active target for next
      // time
      prevBucket = currentBucket;
      currentBucket = end;
      if(end < numBuckets) // finishBucket() could clean up state if
			   // we are at the end
	  sLocalGravityState->currentBucket = end;
      i += numActualBuckets;
#else
      sLocalGravityState->counterArrays[0][currentBucket]--;
      finishBucket(currentBucket);

      currentBucket++;
      if(currentBucket < numBuckets) // state could be deleted in this case.
	  sLocalGravityState->currentBucket++;
      i++;
#endif
    }
    else{
#if INTERLIST_VER > 0
      // target was not active, so tree under lca has
      // not been processed. look for next active bucket
      // keep moving forward until an active bucket is reached
      // all (inactive) buckets encountered meanwhile are
      // finished
#if COSMO_PRINT_BK > 1 
      CkPrintf("[%d] inactive local bucket book-keep\n", thisIndex);
#endif
      currentBucket += doBookKeepingForTargetInactive(-1, !useckloop, sLocalGravityState);

#ifdef CHANGA_REFACTOR_MEMCHECK
      CkPrintf("not active: nextBucket memcheck after book-keeping (prev: %d, curr: %d)\n", prevBucket, currentBucket);
      CmiMemoryCheck();
#endif
#else
      while(currentBucket < numBuckets && bucketList[currentBucket]->rungs < gravActiveRung){

	sLocalGravityState->counterArrays[0][currentBucket]--;
        finishBucket(currentBucket);
        currentBucket++;
	if(currentBucket < numBuckets) // state could be deleted in
				       // this case.
	    sLocalGravityState->currentBucket++;
      }
#endif
      // i isn't incremented because we've skipped inactive buckets
    }// end else (target not active)
  }// end while

#if INTERLIST_VER > 0 && !defined(CUDA)
  if (useckloop) {
    // Use ckloop to parallelize force calculation and this will update the
    // counterArrays as well.
    executeCkLoopParallelization(lpdata, tmpBucketBegin, yield_num, -1,
      sLocalGravityState);
    delete lpdata;
  }
#endif

  if (currentBucket<numBuckets) {
    thisProxy[thisIndex].nextBucket(msg);
  } else {

#if INTERLIST_VER > 0 && defined CUDA
    if (!bUseCpu) {
      // The local walk might have some outstanding computation requests 
      // at this point. Flush these lists to GPU
      DoubleWalkState *ds = (DoubleWalkState *)sLocalGravityState;
      ListCompute *lc = (ListCompute *)sGravity;

      if(lc && ds){
        // If we are not on rung 0, sGravity may not have been
        // initialized because startNextBucket() was not called during
        // this entry call.  send*InteractionsToGpu() needs to know if
        // these are local or remote interactions, which it learns from
        // sGravity.
        sGravity->init(NULL, gravActiveRung, sLocal);
        thisProxy[thisIndex].flushInteractionsToGpu((intptr_t) lc,
                                                    (intptr_t) ds);
      }
    }
#endif

    delete msg;
  }
}

void doWorkForCkLoop(int start, int end, void *result, int pnum, void * param) {
  LoopParData* lpdata = (LoopParData *)param;
  TreePiece* tp = lpdata->tp;
  double tstart = CkWallTimer();
  for (int i = start; i <= end; i++) {
    tp->doParallelNextBucketWork(i, lpdata);
  }
  double tend = CkWallTimer();
  *(double *)result = tend - tstart;
}

void TreePiece::doParallelNextBucketWork(int idx, LoopParData* lpdata) {
#if INTERLIST_VER > 0
  GenericTreeNode* lowestNode = lpdata->lowNodes[idx];
  int currentBucket = lpdata->bucketids[idx];
  int startBucket, endBucket;
  getBucketsBeneathBounds(lowestNode, startBucket, endBucket);

  sGravity->stateReadyPar(this,
      currentBucket, endBucket, lpdata->clists[idx], lpdata->rpilists[idx],
      lpdata->lpilists[idx]);
#else
  CkAbort("Ckloop not implemented for non-interaction list gravity");
#endif
}

/// This function could be replaced by the doAllBuckets() call.
void TreePiece::calculateGravityLocal() {
  doAllBuckets();
}

/// @brief Start the ewald calculation on this TreePiece
void TreePiece::calculateEwald(dummyMsg *msg) {
  if (bUseCpu)
  {
    bool useckloop = false;
    int yield_num = _yieldPeriod;

    if (bUseCkLoopPar && otherIdlePesAvail()) {
      useckloop = true;
      // This value was chosen to be32*Nodesize so that we have enough buckets for
      // all the PEs in the node and also giving some extra for load balance.
      yield_num = 3 * CkMyNodeSize();
      calculateEwaldUsingCkLoop(yield_num);
    }

    unsigned int i=0;
    while (i < yield_num && ewaldCurrentBucket < numBuckets) {
      if (!useckloop) {
	BucketEwald(bucketList[ewaldCurrentBucket], nReplicas, fEwCut);
      }

      bucketReqs[ewaldCurrentBucket].finished = 1;
      finishBucket(ewaldCurrentBucket);

      ewaldCurrentBucket++;
      i++;
    }

    if (ewaldCurrentBucket<numBuckets) {
	thisProxy[thisIndex].calculateEwald(msg);
    } else {
      delete msg;
    }
  }
}

void TreePiece::smoothLocalBegin() {
  if (!bSmoothLocalBusy) {
    bSmoothLocalBusy = true;
    nodeLBMgrProxy.ckLocalBranch()->smoothPieceBegin();
  }
}

void TreePiece::smoothLocalDone() {
  if (bSmoothLocalBusy) {
    bSmoothLocalBusy = false;
    nodeLBMgrProxy.ckLocalBranch()->smoothPieceDone();
  }
}

void TreePiece::sweepBegin() {
  nodeLBMgrProxy.ckLocalBranch()->sweepBegin(++iSweepGen);
}

void TreePiece::sweepDone() {
  nodeLBMgrProxy.ckLocalBranch()->sweepDone();
}

int TreePiece::nOtherIdlePes() {
  return nodeLBMgrProxy.ckLocalBranch()->getOtherIdlePes().size();
}

bool TreePiece::otherIdlePesAvail() {
  vector<int> idlepes = nodeLBMgrProxy.ckLocalBranch()->getOtherIdlePes();
  if (idlepes.size() > 0.5 * CkMyNodeSize()) {
    return true;
  }
    return false;
}

void TreePiece::callBucketEwald(int id) {
  BucketEwald(bucketList[id], nReplicas, fEwCut);
}

void doCalcEwald(int start, int end, void *result, int pnum, void * param) {
  LoopParData* lpdata = (LoopParData *)param;
  TreePiece* tp = lpdata->tp;
  double tstart = CkWallTimer();
  for (int i = start; i <= end; i++) {
    tp->callBucketEwald(lpdata->bucketids[i]);
  }
  double tend = CkWallTimer();
  *(double *)result = tend - tstart;
}

void TreePiece::calculateEwaldUsingCkLoop(int yield_num) {
  unsigned int i=0;
  LoopParData* lpdata = new LoopParData();
  lpdata->tp = this;

  int sbucket = ewaldCurrentBucket;

  while (i < yield_num && ewaldCurrentBucket < numBuckets) {
    lpdata->bucketids.insertAtEnd(ewaldCurrentBucket);
    ewaldCurrentBucket++;
    i++;
  }

  int num_chunks = 3 * CkMyNodeSize();
  // CkLoop library limits the number of chunks to be 64.
  if (num_chunks > 64) {
    num_chunks = 64;
  }

  int start = 0;
  int end = lpdata->bucketids.length();

  if (num_chunks > end) {
    num_chunks = end;
  }

  if (num_chunks > 0) {
    double timebeforeckloop = getObjTime();
    double timeforckloop;
    LBTurnInstrumentOff();
    double stime = CkWallTimer();
#if CMK_SMP
    CkLoop_Parallelize(doCalcEwald, 1, lpdata, num_chunks, start, end-1, 1, &timeforckloop, CKLOOP_DOUBLE_SUM);
#else
    CkAbort("CkLoop usage only in SMP mode\n");
#endif
    timeforckloop = CkWallTimer() - stime;

    setObjTime(timebeforeckloop + timeforckloop);
    LBTurnInstrumentOn();
  }

  ewaldCurrentBucket = sbucket;
  delete lpdata;
}

const char *typeString(NodeType type);

void TreePiece::calculateGravityRemote(ComputeChunkMsg *msg) {
  unsigned int i=0;
  // cache internal tree: start directly asking the CacheManager
#ifdef DISABLE_NODE_TREE
  GenericTreeNode *chunkRoot = keyToNode(prefetchRoots[msg->chunkNum]);
#else
  GenericTreeNode *chunkRoot = dm->chunkRootToNode(prefetchRoots[msg->chunkNum]);
#endif

#ifdef CHANGA_REFACTOR_MEMCHECK
  CkPrintf("memcheck right after starting cgr\n");
  CmiMemoryCheck();
#endif

  CkAssert(chunkRoot != NULL);

  bool useckloop = false;
  int yield_num = _yieldPeriod;

#if INTERLIST_VER > 0
#if !defined(CUDA)
  LoopParData* lpdata;
  // Keep track of which was the currentBucket so that it can be restored in the
  // ckloop part.
  int tmpBucketBegin;

  if (bUseCkLoopPar && otherIdlePesAvail()) {
    useckloop = true;
    // This value was chosen to be 2*Nodesize so that we have enough buckets for
    // all the PEs in the node and also giving some extra for load balance.
    yield_num = 2 * CkMyNodeSize();
    lpdata = new LoopParData();
    lpdata->tp = this;
    tmpBucketBegin = sRemoteGravityState->currentBucket;
  }
#endif
  sInterListWalk->init(sGravity, this);
#else
  sTopDown->init(sGravity, this);
#endif

#ifdef CHANGA_REFACTOR_MEMCHECK
  CkPrintf("memcheck right after init\n");
  CmiMemoryCheck();
#endif


  while (i<yield_num && sRemoteGravityState->currentBucket < numBuckets
  ) {
#ifdef CHANGA_REFACTOR_WALKCHECK
    if(thisIndex == CHECK_INDEX && sRemoteGravityState->currentBucket == CHECK_BUCKET){
      CkPrintf("Starting remote walk\n");
    }
#endif

#ifdef CHANGA_REFACTOR_INTERLIST_PRINT_BUCKET_START_FIN
    CkPrintf("[%d] remote bucket active %d buckRem: %d + %d, remChunk: %d\n", thisIndex, sRemoteGravityState->currentBucket, sRemoteGravityState->counterArrays[0][sRemoteGravityState->currentBucket], sLocalGravityState->counterArrays[0][sRemoteGravityState->currentBucket], sRemoteGravityState->counterArrays[1][msg->chunkNum]);
#endif
    // Interlist and normal versions both have 'target' nodes
    GenericTreeNode *target = bucketList[sRemoteGravityState->currentBucket];

#if INTERLIST_VER > 0
    GenericTreeNode *lca = 0;
#else
    sGravity->init(target, gravActiveRung, sRemote);
#endif

#ifdef CHANGA_REFACTOR_MEMCHECK
    CkPrintf("memcheck in while loop (i: %d, currentRemote Bucket: %d)\n", i, sRemoteGravityState->currentBucket);
    CmiMemoryCheck();
#endif

    if (target->rungs >= gravActiveRung) {
#if INTERLIST_VER > 0
      lca = getStartAncestor(sRemoteGravityState->currentBucket, prevRemoteBucket, root);

      int lcaLevel = lca->getLevel(lca->getKey());
      // set remote opt, etc
      sGravity->init(lca, gravActiveRung, sRemote);

      // need to enqueue the chunkroot replicas only once,
      // before walking the first bucket
      DoubleWalkState *rstate = (DoubleWalkState *)sRemoteGravityState;
      if(!rstate->placedRoots[msg->chunkNum]){
        rstate->placedRoots[msg->chunkNum] = true;
        rstate->level = 0;
        sGravity->initState(rstate);
        
#if COSMO_PRINT_BK > 0
        CkPrintf("[%d] CGR: placing chunk %d root %ld (type %s) replicas\n", thisIndex, msg->chunkNum, chunkRoot->getKey(), typeString(chunkRoot->getType()));
#endif

#endif

        for(int x = -nReplicas; x <= nReplicas; x++) {
          for(int y = -nReplicas; y <= nReplicas; y++) {
    	    for(int z = -nReplicas; z <= nReplicas; z++) {
#if CHANGA_REFACTOR_DEBUG > 1
    	      CkPrintf("[%d]: starting remote walk with chunk=%d, current remote bucket=%d, (%d,%d,%d)\n", thisIndex, msg->chunkNum, sRemoteGravityState->currentBucket, x, y, z);
#endif
#if INTERLIST_VER > 0
              // put chunk root in correct checklist
              // the currentRemote Bucket argument to encodeOffset doesn't really
              // matter; only the offset is of consequence
              OffsetNode on;
              on.node = chunkRoot;
              on.offsetID = encodeOffset(0, x,y,z);
              rstate->chklists[lcaLevel].enq(on);

#else
    	      sTopDown->walk(chunkRoot, sRemoteGravityState, msg->chunkNum,encodeOffset(sRemoteGravityState->currentBucket,x, y, z), remoteGravityAwi);
#endif
    	    }
          }
        }
#if INTERLIST_VER > 0
#ifdef CHANGA_REFACTOR_MEMCHECK
        CkPrintf("active: memcheck after enqueuing (i: %d, currentRemote Bucket: %d, lca: %ld)\n", i, sRemoteGravityState->currentBucket, lca->getKey());
        CmiMemoryCheck();
#endif
      }// if !placedRoots

      // now that all the nodes to walk on have been enqueued in the chklist of the lca, we can call
      // the walk function.
      // lca is the node the dft starts from.
      // sRemoteGravityState contains the nodes to be walked on
      // target for walk has already been set
      // the offset doesn't really matter, so send target bucket number (currentBucketRemote), which is needed to construct the reqID
      // in case nodes are missed and walks need to be resumed.
      sInterListWalk->walk(lca, sRemoteGravityState, msg->chunkNum, sRemoteGravityState->currentBucket, interListAwi);
#ifdef CHANGA_REFACTOR_MEMCHECK
      CkPrintf("active: memcheck after walk\n");
      CmiMemoryCheck();
#endif
      // now that the walk has been completed, do some book-keeping

      // keeping track of the fact that a chunk has been processed by some buckets
      // and that all particles under lowest node have used this chunk.
      GenericTreeNode *lowestNode = rstate->lowestNode;
      int startBucket, end;

      getBucketsBeneathBounds(lowestNode, startBucket, end);
      CkAssert(sRemoteGravityState->currentBucket >= startBucket);

      // When using ckloop to parallelize force calculation, first the list is
      // populated with nodes and particles with which the force is calculated.
#if !defined(CUDA)
      if (useckloop) {
        lpdata->lowNodes.insertAtEnd(lowestNode);
        lpdata->bucketids.insertAtEnd(sRemoteGravityState->currentBucket);

        CkVec<OffsetNode> cl;
        CkVec<RemotePartInfo> rp;
        CkVec<LocalPartInfo> lp;
        // Populate the remote, local list
        sGravity->fillLists(sRemoteGravityState, this, msg->chunkNum,
            sRemoteGravityState->currentBucket, end, cl, rp, lp);
        lpdata->chunkids.insertAtEnd(msg->chunkNum);
        lpdata->clists.insertAtEnd(cl);
        lpdata->rpilists.insertAtEnd(rp);
        lpdata->lpilists.insertAtEnd(lp);
      } else
#endif
	{
        sGravity->stateReady(sRemoteGravityState, this, msg->chunkNum, sRemoteGravityState->currentBucket, end);
      }
#ifdef CHANGA_REFACTOR_MEMCHECK
      CkPrintf("active: memcheck after stateReady\n");
      CmiMemoryCheck();
#endif

#if COSMO_PRINT_BK > 1 
      CkPrintf("[%d] active remote bucket book-keep current: %d end: %d chunk: %d\n", thisIndex, sRemoteGravityState->currentBucket, end, msg->chunkNum);
#endif

      int numActualBuckets = doBookKeepingForTargetActive(
          sRemoteGravityState->currentBucket, end, msg->chunkNum, !useckloop,
          sRemoteGravityState);

#ifdef CHANGA_REFACTOR_MEMCHECK
      CkPrintf("active: memcheck after book-keeping\n");
      CmiMemoryCheck();
#endif

      prevRemoteBucket = sRemoteGravityState->currentBucket;
      sRemoteGravityState->currentBucket = end;
      i += numActualBuckets;

#endif
    }// end if target active
#if INTERLIST_VER > 0
    else{
      doBookKeepingForTargetInactive(msg->chunkNum, !useckloop,
          sRemoteGravityState);
#ifdef CHANGA_REFACTOR_MEMCHECK
      CkPrintf("inactive: memcheck after book-keeping (prevRemote: %d, current: %d, chunk: %d)\n", prevRemoteBucket, sRemoteGravityState->currentBucket, msg->chunkNum);
      CmiMemoryCheck();
#endif
      // i isn't incremented because we've skipped inactive buckets
    }
#endif


#if INTERLIST_VER > 0
#else
    sRemoteGravityState->counterArrays[0][sRemoteGravityState->currentBucket]--;
    finishBucket(sRemoteGravityState->currentBucket);
    sRemoteGravityState->counterArrays[1][msg->chunkNum] --;
    sRemoteGravityState->currentBucket++;
    i++;
#endif
  }// end while i < yieldPeriod and currentRemote Bucket < numBuckets


#if INTERLIST_VER > 0 && !defined(CUDA)
  if (useckloop) {
    // Now call ckloop parallelization function which will execute the force
    // calculation in parallel and update the counterArrays.
    executeCkLoopParallelization(lpdata, tmpBucketBegin, yield_num, msg->chunkNum,
      sRemoteGravityState);
    delete lpdata;
  }
#endif

  if (sRemoteGravityState->currentBucket < numBuckets) {
    thisProxy[thisIndex].calculateGravityRemote(msg);
#if COSMO_PRINT > 0
    CkPrintf("{%d} sending self-message chunk %d, prio %d\n",thisIndex,msg->chunkNum,*(int*)CkPriorityPtr(msg));
#endif
  } else {
    sRemoteGravityState->currentBucket = 0;

#if INTERLIST_VER > 0 && defined CUDA
    if (!bUseCpu) {
      // The remote walk might have some outstanding computation requests 
      // at this point. Flush these lists to GPU
      DoubleWalkState *ds = (DoubleWalkState *)sRemoteGravityState;
      ListCompute *lc = (ListCompute *)sGravity;

      if(lc && ds){
          thisProxy[thisIndex].flushInteractionsToGpu((intptr_t) lc,
                                                      (intptr_t) ds);
      }
    }

#endif

    int chunkRemaining;
    chunkRemaining = sRemoteGravityState->counterArrays[1][msg->chunkNum];
#if INTERLIST_VER > 0
    prevRemoteBucket = -1;
#endif
    CkAssert(chunkRemaining >= 0);
#if COSMO_PRINT_BK > 1
    CkPrintf("[%d] cgr chunk: %d remaining Chunk: %d\n", thisIndex, msg->chunkNum, chunkRemaining);
#endif
    if (chunkRemaining == 0) {
      // we finished completely using this chunk, so we acknowledge the cache
      // if this is not true it means we had some hard misses
#ifdef COSMO_PRINT_BK
      CkPrintf("[%d] FINISHED CHUNK %d from calculateGravityRemote\n",thisIndex,msg->chunkNum);
#endif

#ifdef CUDA
      if (!bUseCpu) {
        // The remote-resume walk might have some outstanding computation requests 
        // at this point. Flush these lists to GPU
        DoubleWalkState *ds = (DoubleWalkState *)sInterListStateRemoteResume;
        ListCompute *lc = (ListCompute *)sGravity;


        if(lc && ds){
          thisProxy[thisIndex].flushInteractionsToGpu((intptr_t) lc,
                                                      (intptr_t) ds);
        }
      }
#endif

      if (particleInterRemote == NULL) {
        CkPrintf("ERROR [%d] TP %d particleInterRemote NULL at chunk %d (calculateGravityRemote)\n", CkMyPe(), thisIndex, msg->chunkNum);
        CkAbort("particleInterRemote NULL");
      }
      cacheGravPart[CkMyPe()].finishedChunk(msg->chunkNum, particleInterRemote[msg->chunkNum]);
#ifdef CHECK_WALK_COMPLETIONS
      CkPrintf("[%d] finishedChunk TreePiece::calculateGravityRemote\n", thisIndex);
#endif
      finishedChunk(msg->chunkNum);
    }
#if COSMO_PRINT > 0
    CkPrintf("{%d} resetting message chunk %d, prio %d\n",thisIndex,msg->chunkNum,*(int*)CkPriorityPtr(msg));
#endif
    delete msg;
  }
}

int TreePiece::doBookKeepingForTargetActive(int curbucket, int end,
    int chunkNum, bool updatestate, State* gravityState) {
  int numActualBuckets = 0;

  for(int j = curbucket; j < end; j++){
    // counterArrays are not updated yet and finishBucket is not called for
    // ckloop parallelization at this point. It is done only after the
    // ckloop execution is completed.
    if (updatestate) {
      // for the cuda version, must decrement here
      // since we add to numAdditionalReqs for a bucket
      // each time a work request involving it is sent out.
      // the per bucket, per chunk counts are balanced as follows:
      // initialize in startiteration: +1
      // for request sent to gpu: +1
      // initial walk completed: -1 (this is where we are in the code currently) 
      // for each request completed: -1 (this happens in cudaFinishAllBuckets)
      gravityState->counterArrays[0][j]--;
#if COSMO_PRINT_BK > 1
      CkPrintf("[%d] bucket %d numAddReq: %d,%d\n", thisIndex, j, sRemoteGravityState->counterArrays[0][j], sLocalGravityState->counterArrays[0][j]);
#endif
      finishBucket(j);
    }

    if(bucketList[j]->rungs >= gravActiveRung){
      numActualBuckets++;
    }
  }
  if (updatestate && chunkNum >= 0) {
    gravityState->counterArrays[1][chunkNum] -= (end-curbucket);
  }
  return numActualBuckets;
}

int TreePiece::doBookKeepingForTargetInactive(int chunkNum, bool updatestate,
    State* gravityState) {
  // target was not active, so tree under lca has
  // not been processed. look for next active bucket
  // keep moving forward until an active bucket is reached
  // all (inactive) buckets encountered meanwhile are
  // finished
  int bucketsSkipped = 0;
  // prevRemoteBucket keeps track of last *active* bucket
  // if it is -1, the lca turns out to be chunkroot
  // otherwise, the lca is some other valid node
#if COSMO_PRINT_BK > 1 
  CkPrintf("[%d] inactive remote bucket book-keep chunk: %d\n", thisIndex, chunkNum);
#endif
  while(gravityState->currentBucket < numBuckets &&
        bucketList[gravityState->currentBucket]->rungs < gravActiveRung){
    if (updatestate) {
      gravityState->counterArrays[0][gravityState->currentBucket]--;
      finishBucket(gravityState->currentBucket);
    }
#if COSMO_PRINT_BK > 1
    CkPrintf("[%d] bucket %d numAddReq: %d,%d\n", thisIndex, sRemoteGravityState->currentBucket, sRemoteGravityState->counterArrays[0][sRemoteGravityState->currentBucket], sLocalGravityState->counterArrays[0][sRemoteGravityState->currentBucket]);
#endif
    bucketsSkipped++;
    gravityState->currentBucket++;
  }

  if (updatestate && chunkNum >= 0) {
    gravityState->counterArrays[1][chunkNum] -= bucketsSkipped;
  }
  return bucketsSkipped;
}


// Execute using ckloop.
// lpdata contains the required data
// startbucket the bucket storing the value to which currentBucket needs to be
// reset
// chunkNum is the chunk of the remote walk we are on
// gravityState contains the state of the walk
void TreePiece::executeCkLoopParallelization(LoopParData *lpdata,
    int startbucket, int yield_num, int chunkNum, State* gravityState) {
#if INTERLIST_VER > 0
  // This num_chunks is related to ckloop.
  int num_chunks = 2 * CkMyNodeSize();
  // CkLoop library limits the number of chunks to be 64.
  if (num_chunks > 64) {
    num_chunks = 64;
  }

  int start = 0;
  int end = lpdata->bucketids.length();

  if (num_chunks > end) {
    num_chunks = end;
  }

  if (num_chunks > 0) {
    double timebeforeckloop = getObjTime();
    double timeforckloop;
    LBTurnInstrumentOff();
    CkLoop_Parallelize(doWorkForCkLoop, 1, lpdata, num_chunks, start, end-1, 1, &timeforckloop, CKLOOP_DOUBLE_SUM);
    setObjTime(timebeforeckloop + timeforckloop);
    LBTurnInstrumentOn();
  }

  int i = 0;
  int counter = 0;
  gravityState->currentBucket = startbucket;

  // Do bookkeeping to update counterArray state
  while (i< yield_num && gravityState->currentBucket < numBuckets ) {
    // Interlist and normal versions both have 'target' nodes
    GenericTreeNode *target = bucketList[gravityState->currentBucket];

    if (target->rungs >= gravActiveRung) {

      // now that the walk has been completed, do some book-keeping
      // keeping track of the fact that a chunk has been processed by some buckets
      // and that all particles under lowest node have used this chunk.
      GenericTreeNode *lowestNode = lpdata->lowNodes[counter];
      counter++;

      int start, end;

      getBucketsBeneathBounds(lowestNode, start, end);
      CkAssert(gravityState->currentBucket >= start);
      int numActualBuckets =
      doBookKeepingForTargetActive(gravityState->currentBucket, end,
          chunkNum, true, gravityState);

      if (chunkNum >= 0) // Remote walks only
        prevRemoteBucket = gravityState->currentBucket;
      gravityState->currentBucket = end;
      i += numActualBuckets;

    }// end if target active
    else{
      doBookKeepingForTargetInactive(chunkNum, true, gravityState);
    }
  }// end while i < yieldPeriod and currentRemote Bucket < numBuckets
#else
  CkAbort("CkLoop not implemented for non-interaction list gravity");
#endif
}

#if INTERLIST_VER > 0
/// @brief return the largest node which contains current bucket, but
/// which does not contain previous bucket.  If previous is -1 then
/// return the root.
GenericTreeNode *TreePiece::getStartAncestor(int current, int previous, GenericTreeNode *chunkroot){
  GenericTreeNode *lca = 0;

  if(previous == -1){
    return chunkroot;
  }

  GenericTreeNode *target = bucketList[current];
  GenericTreeNode *prevTarget = bucketList[previous];
  Tree::NodeKey targetKey = target->getKey();
  Tree::NodeKey prevTargetKey = prevTarget->getKey();

  // get LCA key
  Tree::NodeKey lcaKey = target->getLongestCommonPrefix(targetKey, prevTargetKey);
  // get LCA node
  lca = keyToNode(lcaKey);
  int whichChild = lca->whichChild(targetKey);
  return lca->getChildren(whichChild);
}
#endif

/// We are done with the node Cache

void TreePiece::finishNodeCache(const CkCallback& cb)
{
    finishNodeCacheLocal();
    contribute(cb);
    }

void TreePiece::finishNodeCacheLocal()
{
    int j;

    // Be sure cache is synced before we finish it.
    dm->getChunks(numChunks, prefetchRoots);
    // No merged tree on this process: no node-cache phase was opened
    if (dm->getRoot() == NULL) return;
    if(numChunks > 0) {
        CkArrayIndexMax idxMax = CkArrayIndex1D(thisIndex);
        cacheNode.ckLocalBranch()->cacheSync(numChunks, idxMax, localIndex);
    }
    
    for (j = 0; j < numChunks; j++) {
	cacheNode.ckLocalBranch()->finishedChunk(j, 0);
    }
    }

#ifdef PUSH_GRAVITY
/*
  Push gravity, for the substeps where few particles are active
  (Main::pushThreshold()).  Instead of each active bucket walking the global
  tree and fetching remote data, the active buckets are sent to every process,
  and each process computes the force of its own particles on them by walking
  its merged tree (DataManager root) once per bucket, the buckets shared
  over its PEs.
  1. startPushGravity: each piece contributes its active buckets (plain
     geometry) and particles to a concatenating reduction on the gravity
     shadow array (SPH reductions in flight cannot interleave with it),
     which is broadcast to PushGravityMgr (one branch per PE).
  2. PushGravityMgr::pushBuckets: each PE walks its share of the buckets
     and contributes the partial forces to a summing reduction, which is
     broadcast to PushGravityMgr.
  3. PushGravityMgr::pushResults: rank 0 of each process sends the forces
     to its pieces that pushed particles (recvPushSlice), which add them
     and contribute to the gravity callback.
  Only standard collectives and messages are used, so migrations are
  handled by the runtime.  Periodic runs: the walks cover the replicas,
  and each owner adds the Ewald sum of its active buckets.
*/

/// @brief Header of one TreePiece's block in the gathered push data.  It
/// is followed by nBuckets PushBucket and nParticles ExternalGravityParticle.
struct PushBlockHeader {
  int piece;
  int nBuckets;
  int nParticles;
  int pad;
};

/// Values returned per pushed particle: acceleration (3), interaction
/// mass, potential and the maximum inverse squared timestep.
static const int nPushFields = 6;

void TreePiece::startPushGravity(int am, double myTheta, const CkCallback &cb){
  LBTurnInstrumentOn();
  
  iterationNo++;
  gravActiveRung = am;
  cbGravity = cb;
  theta = myTheta;
  thetaMono = theta*theta*theta*theta;

  // Zero what the push result is added to, as initBuckets() does for pull
  // (only the buckets that reach the active rung hold actives)
  if(myNumParticles > 0)
  forRungRanges(gravActiveRung, [&](int iFirst, int iLast, GenericTreeNode *) {
    for(int i = iFirst; i <= iLast; i++){
      if(myParticles[i].rung >= gravActiveRung){
        myParticles[i].treeAcceleration = 0;
        myParticles[i].potential = 0;
        myParticles[i].dtGrav = 0;
        if(bComove && !bPeriodic){
          myParticles[i].treeAcceleration = dRhoFac*myParticles[i].position;
          myParticles[i].potential = -0.5*dRhoFac*myParticles[i].position.lengthSquared();
          myParticles[i].dtGrav = dRhoFac;
        }
      }
    }
  });
  // SPH may now add its forces
  bBucketsInited = true;

  // Pack the active buckets in tree order.  pushTargets remembers the
  // particles sent, since the result comes back in the same order.
  std::vector<PushBucket> buckets;
  std::vector<GenericTreeNode *> ewaldBuckets;
  pushTargets.clear();
  // An empty piece's bucketList is left over from the previous tree
  if(myNumParticles > 0) {
    for(unsigned int i = 0; i < bucketList.size(); i++){
      GenericTreeNode *bucket = bucketList[i];
      if(bRungBounds && bucket->rungs < gravActiveRung)
        continue;  // no active particle in this bucket
      const int first = pushTargets.size();
      OrientedBox<cosmoType> activeBox;  // of the particles sent
      for(int j = bucket->firstParticle; j <= bucket->lastParticle; j++)
        if(myParticles[j].rung >= gravActiveRung) {
          pushTargets.push_back(j);
          activeBox.grow(myParticles[j].position);
        }
      if((int)pushTargets.size() > first) {
        PushBucket b;
        b.boundingBox = gravActiveBox ? activeBox : bucket->boundingBox;
        b.center = bucket->moments.cm;
        b.soft = bucket->moments.soft;
#ifdef HEXADECAPOLE
        b.softMin = bucket->moments.softMin;
#endif
        b.firstParticle = first;
        b.lastParticle = pushTargets.size() - 1;
        buckets.push_back(b);
        ewaldBuckets.push_back(bucket);
      }
    }
  }

  // Periodic: the Ewald sum of the images beyond the replicas needs only
  // the root moments, so the owner adds it here, as pull does per bucket.
  // The h-loop table was built by DataManager::EwaldInit() at tree build.
  if(bEwald && !ewaldBuckets.empty()) {
    for(unsigned int i = 0; i < ewaldBuckets.size(); i++)
      BucketEwald(ewaldBuckets[i], nReplicas, fEwCut);
  }

  std::vector<char> block;
  if(!pushTargets.empty()) {
    PushBlockHeader h;
    h.piece = thisIndex;
    h.nBuckets = buckets.size();
    h.nParticles = pushTargets.size();
    h.pad = 0;
    block.resize(sizeof(h) + h.nBuckets*sizeof(PushBucket)
                 + h.nParticles*sizeof(ExternalGravityParticle));
    char *p = block.data();
    memcpy(p, &h, sizeof(h));
    p += sizeof(h);
    memcpy(p, buckets.data(), h.nBuckets*sizeof(PushBucket));
    p += h.nBuckets*sizeof(PushBucket);
    for(int i = 0; i < h.nParticles; i++) {
      ExternalGravityParticle part = myParticles[pushTargets[i]];
      memcpy(p, &part, sizeof(part));
      p += sizeof(part);
    }
  }
  CkCallback cbBuckets(CkIndex_PushGravityMgr::pushBuckets(NULL), pushGravityMgrProxy);
  gravityProxy[thisIndex].ckLocal()->contribute(block.size(), block.data(),
                                                CkReduction::concat, cbBuckets);
  // Nothing comes back to a piece without active particles
  if(pushTargets.empty())
    gravityProxy[thisIndex].ckLocal()->contribute(cbGravity);
}


/// @brief Compute the forces of this process's particles on a share of the
/// pushed buckets (every nodeSize-th one), walking the merged tree of the
/// process, and contribute them to the summing reduction.
void PushGravityMgr::pushBuckets(CkReductionMsg *msg){
  const char *data = (const char *) msg->getData();
  const int size = msg->getSize();
  DataManager *dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
  const int rank = CkMyRank(), nRank = CkMyNodeSize();

  // Global particle offsets follow the block order of this message, which
  // every PE receives.  Rank 0 remembers the blocks of its process's
  // pieces, to deliver their results.
  std::set<int> localPieces;
  if(rank == 0)
    for(int i = 0; i < dm->registeredTreePieces.length(); i++)
      localPieces.insert(dm->registeredTreePieces[i].treePiece->getIndex());
  ownerPiece.clear(); ownerOffset.clear(); ownerCount.clear();
  int nParticles = 0, nBuckets = 0, maxBucket = 0;
  for(int pos = 0; pos < size; ) {
    PushBlockHeader h;
    memcpy(&h, data + pos, sizeof(h));
    if(localPieces.count(h.piece)) {
      ownerPiece.push_back(h.piece);
      ownerOffset.push_back(nParticles);
      ownerCount.push_back(h.nParticles);
    }
    const PushBucket *b = (const PushBucket *)(data + pos + sizeof(h));
    for(int i = 0; i < h.nBuckets; i++)
      maxBucket = std::max(maxBucket, b[i].lastParticle - b[i].firstParticle + 1);
    nParticles += h.nParticles;
    nBuckets += h.nBuckets;
    pos += sizeof(h) + h.nBuckets*sizeof(PushBucket)
      + h.nParticles*sizeof(ExternalGravityParticle);
  }

  // Per particle nPushFields values; then the total mass (PE 0; the
  // merged root has the moments of all particles) and a count (rank 0 of
  // each process), to check that every process contributed once.
  pushResult.assign(nPushFields*nParticles + 2, 0.0);
  if(CkMyPe() == 0 && dm->root != NULL)
    pushResult[nPushFields*nParticles] = dm->root->moments.totalMass;
  if(rank == 0)
    pushResult[nPushFields*nParticles + 1] = 1.0;

  // Copy this PE's share of the buckets (every nRank-th one): the walks
  // run in slices after this message is gone.
  pushItems.clear();
  pushParts.clear();
  iPushItem = 0;
  pushMaxBucket = maxBucket;
  if(dm->root != NULL && dm->registeredTreePieces.length() > 0 && nBuckets > rank) {
    pushLocalPiece.assign(numTreePieces, 0);
    for(int i = 0; i < dm->registeredTreePieces.length(); i++)
      pushLocalPiece[dm->registeredTreePieces[i].treePiece->getIndex()] = 1;
    int iPart = 0, iBucket = 0;
    for(int pos = 0; pos < size; ) {
      PushBlockHeader h;
      memcpy(&h, data + pos, sizeof(h));
      pos += sizeof(h);
      const PushBucket *b = (const PushBucket *)(data + pos);
      pos += h.nBuckets*sizeof(PushBucket);
      const char *parts = data + pos;
      pos += h.nParticles*sizeof(ExternalGravityParticle);
      for(int i = 0; i < h.nBuckets; i++, iBucket++) {
        if(iBucket % nRank != rank) continue;
        PushItem it;
        it.b = b[i];
        it.n = b[i].lastParticle - b[i].firstParticle + 1;
        it.firstPart = pushParts.size();
        it.resultOffset = iPart + b[i].firstParticle;
        for(int j = 0; j < it.n; j++) {
          ExternalGravityParticle part;
          memcpy(&part, parts + (b[i].firstParticle + j)*sizeof(part),
                 sizeof(part));
          pushParts.push_back(part);
        }
        pushItems.push_back(it);
      }
      iPart += h.nParticles;
    }
  }
  pushSlice();
}

/// @brief Next slice of this PE's push walks, queued below the SPH walks
/// and the cache traffic.
void PushGravityMgr::pushContinue(){
  pushSlice();
}

/// @brief Walk this PE's pushed buckets for about dPushSliceTime, then queue
/// the rest at low priority; when all are done, contribute the partial
/// forces to the summing reduction.  Run in one entry, the walks kept a
/// process that holds dense regions from serving the other processes'
/// SPH passes.
void PushGravityMgr::pushSlice(){
  static const double dPushSliceTime = 1e-4;
  if(iPushItem < pushItems.size()) {
    DataManager *dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
    // The walk only reads the pieces' trees and particles; any local
    // piece provides decodeOffset.
    TreePiece *owner = dm->registeredTreePieces[0].treePiece;
    TopDownTreeWalk topdown;
    GravityCompute grav;
    NullState nullState;
    PushGravityOpt pushOpt;
    pushOpt.localPiece = &pushLocalPiece;
    // Only active particles are sent: walk with rung 0 for all of them
    grav.init(NULL, 0, &pushOpt);
    std::vector<GravityParticle> targets(pushMaxBucket);
    BinaryTreeNode target;
    target.setType(Bucket);
    target.firstParticle = 0;
    target.particlePointer = targets.data();
    const double tEnd = CkWallTimer() + dPushSliceTime;
    while(iPushItem < pushItems.size()) {
      const PushItem &it = pushItems[iPushItem++];
      for(int j = 0; j < it.n; j++) {
        GravityParticle &t = targets[j];
        t = pushParts[it.firstPart + j];
        t.rung = 0;
        t.treeAcceleration = 0;
        t.potential = 0;
        t.dtGrav = 0;
        t.interMass = 0;
      }
      target.boundingBox = it.b.boundingBox;
      target.moments.cm = it.b.center;
      target.moments.soft = it.b.soft;
#ifdef HEXADECAPOLE
      target.moments.softMin = it.b.softMin;
#endif
      target.lastParticle = it.n - 1;
      grav.setComputeEntity(&target);
      topdown.init(&grav, owner);
      // This process's particles and their periodic images, as the
      // pull walk places the chunk roots
      const int nRep = owner->nReplicas;
      for(int x = -nRep; x <= nRep; x++)
        for(int y = -nRep; y <= nRep; y++)
          for(int z = -nRep; z <= nRep; z++)
            topdown.walk(dm->root, &nullState, -1, encodeOffset(0,x,y,z), -1);
      for(int j = 0; j < it.n; j++) {
        const GravityParticle &t = targets[j];
        double *r = &pushResult[nPushFields*(it.resultOffset + j)];
        r[0] = t.treeAcceleration.x;
        r[1] = t.treeAcceleration.y;
        r[2] = t.treeAcceleration.z;
        r[3] = t.interMass;
        r[4] = t.potential;
        r[5] = t.dtGrav;
      }
      if(CkWallTimer() > tEnd) break;
    }
  }
  if(iPushItem < pushItems.size()) {
    CkEntryOptions opts;
    opts.setPriority((unsigned int) 1000000000);
    thisProxy[CkMyPe()].pushContinue(&opts);
    return;
  }
  CkCallback cbResult(CkIndex_PushGravityMgr::pushResults(NULL), thisProxy);
  contribute(pushResult.size()*sizeof(double), pushResult.data(), pushGravityReduction, cbResult);
}

/// @brief Rank 0 of each process sends the summed push forces to the pieces
/// of its process that pushed particles.
void PushGravityMgr::pushResults(CkReductionMsg *msg){
  if(CkMyRank() != 0) return;
  const double *result = (const double *) msg->getData();
  const int nParticles = (msg->getSize()/sizeof(double) - 2)/nPushFields;
  const double totalMass = result[nPushFields*nParticles];
  const double nContrib = result[nPushFields*nParticles + 1];
  for(unsigned int k = 0; k < ownerPiece.size(); k++)
    treeProxy[ownerPiece[k]].recvPushSlice(totalMass, nContrib, nPushFields*ownerCount[k],
                                           const_cast<double *>(result + nPushFields*ownerOffset[k]));
}

/// @brief Add the summed push forces to this piece's active particles.
void TreePiece::recvPushSlice(double totalMass, double nContrib, int n, double *values){
  if(nContrib != CkNumNodes())
    CkAbort("push gravity: %g contributions from %d processes\n", nContrib, CkNumNodes());
  CkAssert(n == nPushFields*(int)pushTargets.size());

  // Each periodic image adds the total mass once more
  const double nImages = (2*nReplicas + 1)*(2*nReplicas + 1)*(2*nReplicas + 1);
  int nOver = 0;
  for(unsigned int k = 0; k < pushTargets.size(); k++) {
    GravityParticle &p = myParticles[pushTargets[k]];
    const double *r = &values[nPushFields*k];
    p.treeAcceleration.x += r[0];
    p.treeAcceleration.y += r[1];
    p.treeAcceleration.z += r[2];
    p.interMass = r[3];
    p.potential += r[4];
    if(r[5] > p.dtGrav) p.dtGrav = r[5];
    // Every process counts its mass once; a particle at the position of
    // another one legitimately misses that one's mass.
    if(p.interMass + p.mass > nImages*totalMass*(1.0 + 1e-9)) nOver++;
  }
  if(nOver > 0)
    CkError("[%d] push gravity: %d of %zu actives see more than the total mass\n",
            thisIndex, nOver, pushTargets.size());

  // Use the gravity shadow array: SPH has independent reductions in flight.
  gravityProxy[thisIndex].ckLocal()->contribute(cbGravity);
}

#endif

void TreePiece::findTotalMass(const CkCallback &cb){
  callback = cb;
  myTotalMass = 0;
  for(int i = 1; i <= myNumParticles; i++){
    myTotalMass += myParticles[i].mass;
  }

  contribute(sizeof(double), &myTotalMass, CkReduction::sum_double, CkCallback(CkIndex_TreePiece::recvTotalMass(NULL),thisProxy));
}

void TreePiece::recvTotalMass(CkReductionMsg *msg){
  myTotalMass = *((double *)msg->getData());
  contribute(callback);
}

/// This method starts the tree walk and gravity calculation.  It
/// first registers with the node and particle caches.  It initializes
/// the particle acceleration by calling initBucket().  It initializes
/// treewalk bookkeeping, and starts a prefetch walk which will
/// eventually call a remote walk (a walk on non-local nodes).  It
/// then starts the Ewald initialization, and finally starts the local
/// gravity walk.
/// -actbox (a readonly): the gravity opening tests use the box of a target
/// node's active particles (GenericTreeNode::activeBox) instead of its
/// bounding box.
int gravActiveBox = 0;

/// The box of the particles on rungs >= rung beneath each local node that has
/// any.  Nodes without active particles are not visited: the walks evaluate
/// no lists on them, whatever their box.
void TreePiece::setActiveBoxes(GenericTreeNode *node, int rung)
{
    node->activeBox.reset();
    if(node->getType() == Bucket) {
        for(int i = node->firstParticle; i <= node->lastParticle; i++)
            if(myParticles[i].rung >= rung)
                node->activeBox.grow(myParticles[i].position);
        return;
    }
    for(int i = 0; i < node->numChildren(); i++) {
        GenericTreeNode *c = node->getChildren(i);
        if(c == NULL || c->rungs < rung) continue;
        NodeType t = c->getType();
        if(t != Bucket && t != Internal && t != Boundary) continue;
        setActiveBoxes(c, rung);
        node->activeBox.grow(c->activeBox);
    }
}

void TreePiece::startGravity(int am, // the active mask for multistepping
                               int bUseCpu_, // whether the cpu or gpu will be used
			       double myTheta, // opening criterion
			       const CkCallback& cb) {
  bUseCpu = bUseCpu_;

  double starttime;
  LBTurnInstrumentOn();
  iterationNo++;

  cbGravity = cb;
  gravActiveRung = am;
  theta = myTheta;
  thetaMono = theta*theta*theta*theta;
  if(gravActiveBox && root != NULL && myNumParticles > 0)
      setActiveBoxes(root, am);

#ifdef CUDA
  bGPUBufferFilled = 0;
  dm->gravityStart(am, bUseCpu);
#endif
  starttime = CmiWallTimer();

  int oldNumChunks = numChunks;
  dm->getChunks(numChunks, prefetchRoots);
  CkArrayIndexMax idxMax = CkArrayIndex1D(thisIndex);
  // The following if is necessary to make nodes containing only TreePieces
  // without particles to get stuck and crash...
  if (numChunks == 0 && myNumParticles == 0) numChunks = 1;
  int dummy;

  // Allocate particleInterRemote/nodeInterRemote before PEList::finishWalk()
  // is invoked (e.g. in the myNumParticles==0 path via finishedTPWork).
  // They must be valid if any callback arrives. PUP sets them to NULL on
  // unpack; allocation must happen before any cache/Compute path can touch them.
  if (oldNumChunks != numChunks) {
    delete[] nodeInterRemote;
    delete[] particleInterRemote;
    nodeInterRemote = new u_int64_t[numChunks];
    particleInterRemote = new u_int64_t[numChunks];
  }
  if (nodeInterRemote == NULL)
    nodeInterRemote = new u_int64_t[numChunks];
  if (particleInterRemote == NULL)
    particleInterRemote = new u_int64_t[numChunks];
  for (int i = 0; i < numChunks; ++i) {
    nodeInterRemote[i] = 0;
    particleInterRemote[i] = 0;
  }

  // A process whose pieces hold no particles has no merged tree: it makes no
  // node requests and opens no node-cache phase (nor does it close one).
  if (dm->getRoot() != NULL)
    cacheNode.ckLocalBranch()->cacheSync(numChunks, idxMax, localIndex);
  cacheGravPart.ckLocalBranch()->cacheSync(numChunks, idxMax, dummy);

  nodeLBMgrProxy.ckLocalBranch()->registerTP();

  if (myNumParticles == 0) {
    // No particles assigned to this TreePiece
    for (int i=0; i< numChunks; ++i) {
      cacheGravPart.ckLocalBranch()->finishedChunk(i, 0);
    }
    nodeLBMgrProxy.ckLocalBranch()->finishedTPWork();
    CkCallback cbf = CkCallback(CkIndex_TreePiece::finishWalk(), pieces);
    gravityProxy[thisIndex].ckLocal()->contribute(cbf);
    bBucketsInited = true;
    myNumActiveParticles = 0;
    return;
  }

#if COSMO_STATS > 0
  nodesOpenedLocal = 0;
  nodesOpenedRemote = 0;
  numOpenCriterionCalls=0;
#endif
  nodeInterLocal = 0;
  particleInterLocal = 0;

  if(verbosity>1)
    CkPrintf("Node: %d, TreePiece %d: I have %d buckets\n", CkMyNode(),
    	     thisIndex,numBuckets);

  if (bucketReqs==NULL) bucketReqs = new BucketGravityRequest[numBuckets];


  ewaldCurrentBucket = 0;

#if INTERLIST_VER > 0
  prevBucket = -1;
  prevRemoteBucket = -1;
#endif
  traceUserBracketEvent(START_REG, starttime, CmiWallTimer());

  starttime = CmiWallTimer();
  myNumActiveParticles = initBuckets();
#ifdef CUDA
  dm->nGravActive += myNumActiveParticles;
#endif
  traceUserBracketEvent(START_IB, starttime, CmiWallTimer());
  if(getNumActiveParticles() == 0) {
      // No active particles on this TreePiece; Short-circuit the tree
      // walk.  This is similar to the code above for no particles on
      // the TreePiece.
      for (int i=0; i< numChunks; ++i) {
          cacheGravPart.ckLocalBranch()->finishedChunk(i, 0);
      }
      nodeLBMgrProxy.ckLocalBranch()->finishedTPWork();
#ifdef CUDA
      if (!bUseCpu) {
          // This trees particles and nodes still need to be loaded
          // onto the GPU
          dm->serializeLocalTree();
          // Let DM know we have "completed" the prefetch as well
          dm->donePrefetch(0);  // 0 is the chunk number; assuming
                                // only one chunk
          // Every PE must call TransferParticleVarsBack, even if no particle data
          for (int i = 0; i < numPEListProxies; i++) {
              PEListProxies[i]->ckLocalBranch()->finishWalk();
              }
      }
#endif
      CkCallback cbf = CkCallback(CkIndex_TreePiece::finishWalk(), pieces);
      gravityProxy[thisIndex].ckLocal()->contribute(cbf);
      bBucketsInited = true;
      return;
  }

  starttime = CmiWallTimer();
  prefetchReq.reset();
  for (unsigned int i=1; i<=myNumParticles; ++i) {
      if (myParticles[i].rung >= gravActiveRung) {
          prefetchReq.grow(myParticles[i].position);
      }
  }

#if CHANGA_REFACTOR_DEBUG > 0
  CkPrintf("Beginning prefetch\n");
#endif

  sTopDown = new TopDownTreeWalk;

  sLocal = new LocalOpt;
  sRemote = new RemoteOpt;

  if(_prefetch) sPrefetch = new PrefetchCompute;
  else sPrefetch = new DummyPrefetchCompute;

  sPref = new PrefetchOpt;

  State *remoteWalkState;
  State *localWalkState;
  Compute *compute;
  TreeWalk *walk;

#if INTERLIST_VER > 0
  compute = new ListCompute;
  if (bUseCpu) ((ListCompute *)compute)->enableCpu();
  walk = new LocalTargetWalk;
#else
  compute = new GravityCompute;
#endif

  // much of this part is common to interlist and normal algo.
  compute->init((void *)0, gravActiveRung, sLocal);
  localWalkState = compute->getNewState(numBuckets);

  compute->init((void *)0, gravActiveRung, sRemote);
  remoteWalkState = compute->getNewState(numBuckets, numChunks);



#if INTERLIST_VER > 0
  // interaction list algo needs a separate state for walk resumption
  sInterListStateRemoteResume = compute->getNewState();
  // remote resume and remote share counters
  // but have separate lists
  sInterListStateRemoteResume->counterArrays[0] = remoteWalkState->counterArrays[0];
  sInterListStateRemoteResume->counterArrays[1] = remoteWalkState->counterArrays[1];
#endif

  
  // remaining Chunk[]
  for(int i = 0; i < numChunks; i++) {
    remoteWalkState->counterArrays[1][i] = numBuckets;
  }

  for(int i = 0; i < numBuckets; i++){
    remoteWalkState->counterArrays[0][i] = numChunks;
    localWalkState->counterArrays[0][i] = 1;
  }


  sGravity = compute;
  sLocalGravityState = localWalkState;
  sRemoteGravityState = remoteWalkState;
#if INTERLIST_VER > 0
  sInterListWalk = walk;

  // cuda - need number of active buckets this iteration so 
  // that we can flush accumulated interactions to gpu when
  // we realize no more computation requests will be received
  // (i.e. all buckets have finished their RNR/Local walks)
#ifdef CUDA

  numActiveBuckets = 0;

  if (!bUseCpu) {

      for(int i = 0; i < numBuckets; i++){
        if(bucketList[i]->rungs >= gravActiveRung){
          numActiveBuckets++;
        }
      }
      if(numActiveBuckets > 0 && verbosity > 1){
        CkPrintf("[%d] num active buckets %d avg size: %f\n", thisIndex,
         	     numActiveBuckets, 1.0*myNumActiveParticles/numActiveBuckets);
      }


      {
	  DoubleWalkState *state = (DoubleWalkState *)sRemoteGravityState;
	  ((ListCompute *)sGravity)->initCudaState(state, numBuckets, remoteNodesPerReq, remotePartsPerReq, false);
          // no missed nodes/particles
          state->nodes = NULL;
          state->particles = NULL;

	  DoubleWalkState *lstate = (DoubleWalkState *)sLocalGravityState;
	  ((ListCompute *)sGravity)->initCudaState(lstate, numBuckets, localNodesPerReq, localPartsPerReq, false);
          // ditto
          lstate->nodes = NULL;
          // allocate space for local particles 
          lstate->particles = NULL;
      }
      {
	  DoubleWalkState *state = (DoubleWalkState *)sInterListStateRemoteResume;
	  ((ListCompute *)sGravity)->initCudaState(state, numBuckets, remoteResumeNodesPerReq, remoteResumePartsPerReq, true);

          // Preallocate vector of missed nodes.  This is probably an
          // overestimate.
          state->nodes = new CkVec<CudaMultipoleMoments>(numBuckets);
          state->nodes->length() = 0;
          // Preallocate vector of missed particles.  This is probably an
          // overestimate.
          state->particles = new CkVec<CompactPartData>(myNumActiveParticles);
          state->particles->length() = 0;
          state->nodeMap.clear();
          state->partMap.clear();
      }
    }
#endif // CUDA

#if HAPI_TRACE
  localNodeInteractions = 0;
  localPartInteractions = 0;
  remoteNodeInteractions = 0;
  remotePartInteractions = 0;
  remoteResumeNodeInteractions = 0;
  remoteResumePartInteractions = 0;
#endif


#endif // INTERLIST_VER

  sLocalGravityState->myNumParticlesPending = numBuckets; 
  sRemoteGravityState->numPendingChunks = numChunks;
  // current remote bucket
  sRemoteGravityState->currentBucket = 0;


  sPrefetch->init((void *)0, gravActiveRung, sPref);
  sTopDown->init(sPrefetch, this);
  sPrefetchState = sPrefetch->getNewState(1);
  // instead of prefetchWaiting, we count through state->counters[0]
  sPrefetchState->counterArrays[0][0] = (2*nReplicas + 1)*(2*nReplicas + 1)*(2*nReplicas + 1);

  activeWalks.reserve(maxAwi);
  addActiveWalk(prefetchAwi, sTopDown,sPrefetch,sPref,sPrefetchState);
#ifdef CHECK_WALK_COMPLETIONS
  CkPrintf("[%d] addActiveWalk prefetch (%d)\n", thisIndex, activeWalks.length());
#endif

#if INTERLIST_VER > 0
  addActiveWalk(interListAwi, sInterListWalk, sGravity, sRemote,
		sInterListStateRemoteResume);
#ifdef CHECK_WALK_COMPLETIONS
  CkPrintf("[%d] addActiveWalk interList (%d)\n", thisIndex, activeWalks.length());
#endif
#else
  addActiveWalk(remoteGravityAwi,sTopDown,sGravity,sRemote,
		sRemoteGravityState);
#ifdef CHECK_WALK_COMPLETIONS
  CkPrintf("[%d] addActiveWalk remoteGravity (%d)\n", thisIndex, activeWalks.length());
#endif
#endif


  // variable currentBucket masquerades as current chunk
  initiatePrefetch(sPrefetchState->currentBucket);

#if CHANGA_REFACTOR_DEBUG > 0
  CkPrintf("[%d]sending message to commence local gravity calculation\n", thisIndex);
#endif
  traceUserBracketEvent(START_PW, starttime, CmiWallTimer());

  if (bEwald) {
      dummyMsg *msg = new (8*sizeof(int)) dummyMsg;
      // Make priority lower than gravity or smooth.
      *((int *)CkPriorityPtr(msg)) = 3*numTreePieces * numChunks + thisIndex + 1;
      CkSetQueueing(msg,CK_QUEUEING_IFIFO);
      thisProxy[thisIndex].calculateEwald(msg);
  }

#if defined CUDA
  // ask datamanager to serialize local trees
  // prefetch can occur concurrently with this, 
  // though calculateGravityLocal can only come
  // afterwards.
  if (!bUseCpu) {
      dm->serializeLocalTree();
  } else
#endif
  {
      thisProxy[thisIndex].commenceCalculateGravityLocal();
  }

#ifdef CHANGA_PRINT_MEMUSAGE
      int piecesPerPe = numTreePieces/CmiNumPes();
      if(thisIndex % piecesPerPe == 0)
	CkPrintf("[%d]: CmiMaxMemoryUsage: %f M\n", CmiMyPe(),
		 (float)CmiMaxMemoryUsage()/(1 << 20));
#endif
}

/// Starts the prefetching of the specified chunk; once the 
/// given chunk has been completely prefetched, the prefetch
/// compute invokes startRemoteChunk().  Chunks in this context is a
/// division of the remote walk so that remote computation can start
/// before all remote prefetches are finished.  By default there is
/// only one chunk: the prefetch is done all at once.
void TreePiece::initiatePrefetch(int chunk){
#ifdef DISABLE_NODE_TREE
  GenericTreeNode *child = keyToNode(prefetchRoots[chunk]);
#else
  GenericTreeNode *child = dm->chunkRootToNode(prefetchRoots[chunk]);
#endif
  CmiAssert(child != NULL);

  int first, last;
  for(int x = -nReplicas; x <= nReplicas; x++) {
    for(int y = -nReplicas; y <= nReplicas; y++) {
      for(int z = -nReplicas; z <= nReplicas; z++) {
        if (child == NULL) {
          nodeOwnership(prefetchRoots[chunk], first, last);
          child = requestNode(dm->responsibleIndex[(first+last)>>1],
              prefetchRoots[chunk], chunk,
              encodeOffset(0, x, y, z),
              prefetchAwi, (void *)0);
        }
        if (child != NULL) {
#if CHANGA_REFACTOR_DEBUG > 1
          CkPrintf("[%d] starting prefetch walk with current Prefetch=%d, (%d,%d,%d)\n",
                   thisIndex, chunk, x,y,z);
#endif
          sTopDown->walk(child, sPrefetchState, chunk, encodeOffset(0,x,y,z), prefetchAwi);
        }
      }
    }
  }

}

/// @brief Entry method wrapper for calculateGravityLocal
void TreePiece::commenceCalculateGravityLocal(){
#if INTERLIST_VER > 0 
  // must set placedRoots to false before starting local comp.
  DoubleWalkState *lstate = (DoubleWalkState *)sLocalGravityState;
  lstate->placedRoots[0] = false;
#endif
  calculateGravityLocal();
}

void TreePiece::startRemoteChunk() {
#if CHANGA_REFACTOR_DEBUG > 0
  CkPrintf("[%d] sending message to commence remote gravity\n", thisIndex);
#endif

  traceUserEvent(prefetchDoneUE);

#ifdef CUDA
  if (!bUseCpu) {
    // dm counts until all treepieces have acknowledged prefetch completion
    // it then flattens the tree on the processor, sends it to the device
    // and sends messages to each of the registered treepieces to continueStartRemoteChunk()
    // note that continueStartRemoteChunk needs both the local and remote data
    // serialization to complete first
    dm->donePrefetch(sPrefetchState->currentBucket);
  } else {
    continueStartRemoteChunk(sPrefetchState->currentBucket);
  }
#else
  continueStartRemoteChunk(sPrefetchState->currentBucket);
#endif
}

/// @brief Main work of StartRemoteChunk()
/// Schedule a TreePiece::calculateGravityRemote() then start
/// prefetching for the next chunk.
void TreePiece::continueStartRemoteChunk(int chunk){
  // FIXME - can value of chunk be different from current Prefetch?
  ComputeChunkMsg *msg = new (8*sizeof(int)) ComputeChunkMsg(sPrefetchState->currentBucket);
  *(int*)CkPriorityPtr(msg) = numTreePieces * numChunks + thisIndex + 1;
  CkSetQueueing(msg, CK_QUEUEING_IFIFO);

#if INTERLIST_VER > 0
  DoubleWalkState *rstate = (DoubleWalkState *)sRemoteGravityState;
  rstate->placedRoots[msg->chunkNum] = false;
#endif
  thisProxy[thisIndex].calculateGravityRemote(msg);

  // start prefetching next chunk
  if (++sPrefetchState->currentBucket < numChunks) {
    // Nothing needs to be changed for this chunk -
    // We only need to reassociate the tree walk with the
    // prefetch compute object and the prefetch object wiht
    // the prefetch opt object
    sTopDown->reassoc(sPrefetch);
    // prefetch walk isn't associated with any particular bucket
    // but the entire treepiece
    // this method invocation does nothing. indeed, nothing
    // needs to be done because sPrefetch is always associated with
    // sPref
    sPrefetch->reassoc((void *)0,gravActiveRung,sPref);

    // instead of prefetchWaiting, we count through state->counters[0]
    //prefetchWaiting = (2*nReplicas + 1)*(2*nReplicas + 1)*(2*nReplicas + 1);
    sPrefetchState->counterArrays[0][0] = (2*nReplicas + 1)*(2*nReplicas + 1)*(2*nReplicas + 1);

    // variable currentBucket masquerades as current chunk
    initiatePrefetch(sPrefetchState->currentBucket);
  }
}

/// @brief Sets the load of the TreePiece object based on the rung
/// @param activeRung Rung to use.
void TreePiece::setTreePieceLoad(int activeRung) {
    double dLoadExp;
    nPrevActiveParts = myNumActiveParticles;
    if (havePhaseData(activeRung)) {
        dLoadExp = savedPhaseLoad[activeRung];
    } else if (havePhaseData(0)) {
        float ratio = 1.0;
        if(myNumParticles != 0){
            ratio = myNumActiveParticles/(float)myNumParticles;
        }

        dLoadExp  = ratio * savedPhaseLoad[0];
    } else {
	// We have no load data because we have no particles.
        CkAssert(myNumParticles == 0);
        dLoadExp = 0.0;
    }
    setObjTime(dLoadExp);
}

/// @brief Save piece loads and call AtSync() if we should load balance.
/// @param cb Callback for ResumeFromSync().
/// @param activeRung Rung we are load balancing for.
/// @param bDoLB Whether we should call AtSync()
void TreePiece::startlb(const CkCallback &cb, int activeRung, bool bDoLB){

  if(verbosity > 1)
     CkPrintf("[%d] actual load: %g\n", thisIndex, getObjTime());  

  callback = cb;
  iActiveRungLB = activeRung;
  if(verbosity > 1)
    CkPrintf("[%d] TreePiece %d calling AtSync()\n",CkMyPe(),thisIndex);

  // A phase's load window ends at the first DD or load balancing after it.
  // Without a DD since the last load balancing (star formation and feedback
  // run on the domains of the step's DD) it ends here.
  if(!bPhaseLoadSaved)
      populateSavedPhaseData(iPrevRungLB, getObjTime(), nPrevActiveParts);
  bPhaseLoadSaved = false;

  // Don't do LB; just save and reset loads.
  if (!bDoLB) {
    setTreePieceLoad(iActiveRungLB);
    iPrevRungLB = iActiveRungLB;
    setObjTime(0.0);
    contribute(callback);
    return;
  }

  // We need to recount the number of active particles since DD has
  // moved particles around
  if(activeRung == 0){ // Everybody is active; no need to count
      myNumActiveParticles = myNumParticles;
  }
  else if(activeRung == PHASE_FEEDBACK) { // Also no need to recount
      myNumActiveParticles = myNumSPH + myNumStar;
  }
  else{
      myNumActiveParticles = 0;
      for(unsigned int i = 1; i <= myNumParticles; ++i) {
          if(myParticles[i].rung >= activeRung) {
              myNumActiveParticles++;
          }
      }
  }

  LDObjHandle myHandle = myRec->getLdHandle();

  TaggedVector3D tv(savedCentroid, myHandle, getNumActiveParticles(), myNumParticles,
    iActiveRungLB, iPrevRungLB);
  tv.tp = thisIndex;
  tv.tag = thisIndex;

  setTreePieceLoad(iActiveRungLB);

  if (foundLB != Null) {
      if (CkpvAccess(_lb_obj_index) != -1) {
          void *data = getObjUserData(CkpvAccess(_lb_obj_index));
          *(TaggedVector3D *) data = tv;
          }
      }
  iPrevRungLB = iActiveRungLB;

  if(verbosity > 1)
      CkPrintf("[%d] TreePiece %d calling AtSync() at %g\n",CkMyPe(),thisIndex, CkWallTimer());
  AtSync();
}

void TreePiece::ResumeFromSync(){
  if(verbosity > 1)
    CkPrintf("[%d] TreePiece %d in ResumefromSync\n",CkMyPe(),thisIndex);
  contribute(callback);
}

const GenericTreeNode *TreePiece::lookupNode(Tree::NodeKey key){
  return keyToNode(key);
};

const GravityParticle *TreePiece::lookupParticles(int begin) {
  return &myParticles[begin];
}

GenericTreeNode* TreePiece::requestNode(int remoteIndex, Tree::NodeKey key,
                       int chunk, int reqID, int awi, void *source,
                       GenericTreeNode *parent, int which) {

  CkAssert(remoteIndex < (int) numTreePieces);
  CkAssert(chunk < numChunks);

  if(_cache){
#if COSMO_PRINT > 1

    CkPrintf("[%d] b=%d requesting node %s to %d for %s (additional=%d)\n",thisIndex,reqID,keyBits(key,KeyBits).c_str(),remoteIndex,keyBits(bucketList[reqID]->getKey(),KeyBits).c_str(),
            sRemoteGravityState->counterArrays[0][decodeReqID(reqID)]
            + sLocalGravityState->counterArrays[0][decodeReqID(reqID)]);
#endif
    CProxyElement_ArrayElement thisElement(thisProxy[thisIndex]);
    CkCacheUserData userData;
    userData.d0 = (((CmiUInt8) awi)<<32)+reqID;
    userData.d1 = (CmiUInt8) source;

    CkCacheRequestorData<KeyType> request(thisElement, &EntryTypeGravityNode::callback, userData);
    CkArrayIndexMax remIdx = CkArrayIndex1D(remoteIndex);
#if CHANGA_SMPCACHE
    GenericTreeNode *res = (GenericTreeNode *) (parent != NULL
        ? cacheNode.ckLocalBranch()->requestDataAt((Tree::BinaryTreeNode *)parent, which, key, remIdx, chunk, &gravityNodeEntry, request)
        : cacheNode.ckLocalBranch()->requestData(key, remIdx, chunk, &gravityNodeEntry, request));
#else
    GenericTreeNode *res = (GenericTreeNode *) cacheNode.ckLocalBranch()->requestData(key,remIdx,chunk,&gravityNodeEntry,request);
#endif

#ifdef CHANGA_REFACTOR_INTERLIST_PRINT_BUCKET_START_FIN
    if(source && !res){
      int start, end;
      GenericTreeNode *testSource = (GenericTreeNode *)source;
      getBucketsBeneathBounds(testSource, start, end);
      CkPrintf("[%d] tgt=%d requesting node %ld source = %ld(%d - %d) buckRem = %d + %d, remChunk = %d\n",thisIndex,decodeReqID(reqID), key, testSource->getKey(), start, end, sRemoteGravityState->counterArrays[0][decodeReqID(reqID)], sLocalGravityState->counterArrays[0][decodeReqID(reqID)], sRemoteGravityState->counterArrays[1][chunk]);

      // check whether source contains target
      GenericTreeNode *target = bucketList[decodeReqID(reqID)];
      CkMustAssert(testSource->contains(target->getKey()), "source does not contain target\n");
    }
#endif

    return res;
  }
  else{
    CkAbort("Non cached version not anymore supported, feel free to fix it!");
  }
  return NULL;
}

ExternalGravityParticle *TreePiece::requestParticles(Tree::NodeKey key,int chunk,int remoteIndex,int begin,int end,int reqID, int awi, void *source) {
  if (_cache) {
    CProxyElement_ArrayElement thisElement(thisProxy[thisIndex]);
    CkCacheUserData userData;
    userData.d0 = (((CmiUInt8) awi)<<32)+reqID;
    userData.d1 = (CmiUInt8) source;

    CkCacheRequestorData<KeyType> request(thisElement, &EntryTypeGravityParticle::callback, userData);
    CkArrayIndexMax remIdx = CkArrayIndex1D(remoteIndex);
    CkAssert(key < (((NodeKey) 1) << (NodeKeyBits-1)));
    //
    // Key is shifted to distiguish between nodes and particles
    //
    KeyType ckey = key<<1;
    CacheParticle *p = (CacheParticle *) cacheGravPart.ckLocalBranch()->requestData(ckey,remIdx,chunk,&gravityParticleEntry,request);
    if (p == NULL) {
#ifdef CHANGA_REFACTOR_INTERLIST_PRINT_BUCKET_START_FIN
      if(source){
        int start, end;
        GenericTreeNode *testSource = (GenericTreeNode *)source;
        getBucketsBeneathBounds(testSource, start, end);
        CkPrintf("[%d] tgt=%d requesting particles %ld source = %ld(%d - %d) buckRem = %d + %d, remChunk = %d\n",thisIndex,decodeReqID(reqID), key, testSource->getKey(), start, end, sRemoteGravityState->counterArrays[0][decodeReqID(reqID)], sLocalGravityState->counterArrays[0][decodeReqID(reqID)], sRemoteGravityState->counterArrays[1][chunk]);

        // check whether source contains target
        GenericTreeNode *target = bucketList[decodeReqID(reqID)];
          CkMustAssert(testSource->contains(target->getKey()), "source does not contain target\n");
      }
#endif

#if COSMO_PRINT > 1

      CkPrintf("[%d] b=%d requestParticles: additional=%d\n",thisIndex,
	       decodeReqID(reqID),
               sRemoteGravityState->counterArrays[0][decodeReqID(reqID)]
               + sLocalGravityState->counterArrays[0][decodeReqID(reqID)]);
#endif
      return NULL;
    }
    return p->part;
  } else {
    CkAbort("Non cached version not anymore supported, feel free to fix it!");
  }
  return NULL;
}

GravityParticle *
TreePiece::requestSmoothParticles(Tree::NodeKey key,int chunk,int remoteIndex,
				  int begin,int end,int reqID, int awi, void *source) {
  if (_cache) {
    CProxyElement_ArrayElement thisElement(thisProxy[thisIndex]);
    CkCacheUserData userData;
    userData.d0 = (((CmiUInt8) awi)<<32)+reqID;
    userData.d1 = (CmiUInt8) source;

    CkCacheRequestorData<KeyType> request(thisElement, &EntryTypeSmoothParticle::callback, userData);
    CkArrayIndexMax remIdx = CkArrayIndex1D(remoteIndex);
    KeyType ckey = key<<1;
    CacheSmoothParticle *p = (CacheSmoothParticle *) cacheSmoothPart.ckLocalBranch()->requestData(ckey,remIdx,chunk,&smoothParticleEntry,request);
    if (p == NULL) {
      return NULL;
    }
    return p->partCached;
  } else {
    CkAbort("Non cached version not anymore supported, feel free to fix it!");
  }
  return NULL;
}

#if COSMO_DEBUG > 1 || defined CHANGA_REFACTOR_WALKCHECK || defined CHANGA_REFACTOR_WALKCHECK_INTERLIST

//Recursive routine to combine keys -- Written only for Binary Trees
void TreePiece::combineKeys(Tree::NodeKey key,int bucket){

  Tree::NodeKey mask = Key(1);
  Tree::NodeKey lastBit = key & mask;
  Tree::NodeKey sibKey;

  if(lastBit==mask){
    sibKey = key >> 1;
    sibKey <<= 1;
  }
  else{
    sibKey = key | mask;
  }

  std::multiset<Tree::NodeKey>::iterator iter = (bucketcheckList[bucket]).find(sibKey);

  if(iter==bucketcheckList[bucket].end())
    return;
  else{//Sibling key has been found in the Binary tree
    bucketcheckList[bucket].erase(bucketcheckList[bucket].find(key));
    bucketcheckList[bucket].erase(iter);
    if(bucket == TEST_BUCKET && thisIndex == TEST_TP){
      CkPrintf("[%d] combine(%s, %s)\n", thisIndex, make_formatted_string(key).c_str(),
               make_formatted_string(sibKey).c_str());
      CkPrintf("[%d] add(%s, %s)\n", thisIndex, make_formatted_string(key >> 1).c_str(),
               make_formatted_string(sibKey).c_str());
    }
    key >>= 1;
    bucketcheckList[bucket].insert(key);
    combineKeys(key,bucket);
  }
}

void TreePiece::checkWalkCorrectness(){

  Tree::NodeKey endKey = Key(1);
  int count = (2*nReplicas+1) * (2*nReplicas+1) * (2*nReplicas+1);
  CkPrintf("[%d] checking walk correctness...\n",thisIndex);
  bool someWrong = false;

  for(int i=0;i<numBuckets;i++){
    int wrong = 0;
    if(bucketList[i]->rungs < gravActiveRung) continue;
    if(bucketcheckList[i].size()!=count) wrong = 1;
    for (std::multiset<Tree::NodeKey>::iterator iter = bucketcheckList[i].begin(); iter != bucketcheckList[i].end(); iter++) {
      if (*iter != endKey) wrong = 1;
    }
    if (wrong) {
      someWrong = true;
      CkPrintf("Error: [%d] Not all nodes were traversed by bucket %d\n",thisIndex,i);
      for (std::multiset<Tree::NodeKey>::iterator iter=bucketcheckList[i].begin(); iter != bucketcheckList[i].end(); iter++) {
	    CkPrintf("       [%d] key %s\n",thisIndex,make_formatted_string(*iter).c_str());
      }
    }
    else { bucketcheckList[i].clear(); }
  }
  if(someWrong) CkExit();
}
#endif

/********************************************************************/

void TreePiece::outputStatistics(const CkCallback& cb) {

#if COSMO_STATS > 0
  if(verbosity > 1) {
    u_int64_t nodeInterRemoteTotal = 0;
    u_int64_t particleInterRemoteTotal = 0;
    for (int i=0; i<numChunks; ++i) {
      nodeInterRemoteTotal += nodeInterRemote[i];
      particleInterRemoteTotal += particleInterRemote[i];
    }
    ckerr << "TreePiece ";
    ckerr << thisIndex;
    ckerr << ": Statistics\nMy number of MAC checks: ";
    ckerr << myNumMACChecks << endl;
    ckerr << "My number of opened node: "
	  << nodesOpenedLocal << " local, " << nodesOpenedRemote << " remote." << endl;
    ckerr << "My number of particle-node interactions: "
	  << nodeInterLocal << " local, " << nodeInterRemoteTotal << " remote. Per particle: "
	  << (nodeInterLocal+nodeInterRemoteTotal)/(double) myNumParticles << endl;
    ckerr << "My number of particle-particle interactions: "
	  << particleInterLocal << " local, " << particleInterRemoteTotal
	  << " remote. Per Particle: "
	  << (particleInterLocal+particleInterRemoteTotal)/(double) myNumParticles << endl;
  }
#endif

  if(thisIndex != (int) numTreePieces - 1)
    pieces[thisIndex + 1].outputStatistics(cb);
  if(thisIndex == (int) numTreePieces - 1) cb.send();
}

/// @brief Sanity check on particle data
inline void checkParticle(GravityParticle *p) 
{
    CkAssert(p->mass >= 0.0);
    CkAssert(p->soft >= 0.0);
    CkAssert(p->fBall >= 0.0);
    CkAssert(p->fDensity >= 0.0);
    CkAssert(p->iOrder >= 0);
    CkAssert(p->rung >= 0 && p->rung <= MAXRUNG);
    CkAssert(p->iType > 0 && p->iType < TYPE_MAXTYPE);
    }

/// @TODO Fix pup routine to handle correctly the tree
void TreePiece::pup(PUP::er& p) {
  CBase_TreePiece::pup(p);

  p | nPrevActiveParts;
  p | savedPhaseLoad;
  p | savedPhaseParticle;
  p | savedPhaseLoadTmp;
  p | savedPhaseParticleTmp;

  // jetley
  p | foundLB;
  p | savedCentroid;
  p | iPrevRungLB;

  p | callback;
  p | nTotalParticles;
  p | myNumParticles;
  p | nTotalSPH;
  p | myNumSPH;
  p | myNumActiveParticles;
  p | nTotalDark;
  p | nTotalStar;
  p | myNumStar;
  p | nbor_msgs_count_;
  if(p.isUnpacking()) {
      nStore = (int)((myNumParticles + 2)*(1.0 + dExtraStore));
      myParticles = new GravityParticle[nStore];
      nStoreSPH = (int)(myNumSPH*(1.0 + dExtraStore));
      if(nStoreSPH > 0) mySPHParticles = new extraSPHData[nStoreSPH];
      allocateStars();
  }
  if(p.isMigration()) {
    // A migration lands in the same executable: the particle arrays go as
    // bytes (one copy each, not a PUP call per field), and each particle's
    // SPH or star data pointer goes as its index.
    p((char *)&myParticles[1], (size_t)myNumParticles*sizeof(GravityParticle));
    std::vector<int> iExtra(myNumParticles, -1);
    if(!p.isUnpacking())
      for(unsigned int i = 1; i <= myNumParticles; i++) {
        const GravityParticle &q = myParticles[i];
        if(q.isGas())
          iExtra[i-1] = (extraSPHData *)q.extraData - mySPHParticles;
        else if(q.isStar())
          iExtra[i-1] = (extraStarData *)q.extraData - myStarParticles;
      }
    PUParray(p, iExtra.data(), myNumParticles);
    if(p.isUnpacking())
      for(unsigned int i = 1; i <= myNumParticles; i++) {
        GravityParticle &q = myParticles[i];
        q.extraData = NULL;
        if(q.isGas()) {
          CkAssert(iExtra[i-1] >= 0 && iExtra[i-1] < myNumSPH);
          q.extraData = mySPHParticles + iExtra[i-1];
        }
        else if(q.isStar()) {
          CkAssert(iExtra[i-1] >= 0 && iExtra[i-1] < myNumStar);
          q.extraData = myStarParticles + iExtra[i-1];
        }
        checkParticle(&q);
      }
    if(myNumSPH > 0)
      p((char *)mySPHParticles, (size_t)myNumSPH*sizeof(extraSPHData));
    if(myNumStar > 0)
      p((char *)myStarParticles, (size_t)myNumStar*sizeof(extraStarData));
  }
  else {
  for(unsigned int i=1;i<=myNumParticles;i++){
    p | myParticles[i];
    checkParticle(&myParticles[i]);
    if(myParticles[i].isGas()) {
	int iSPH;
	if(!p.isUnpacking()) {
	    iSPH = (extraSPHData *)myParticles[i].extraData - mySPHParticles;
	    CkAssert(iSPH < myNumSPH);
	    p | iSPH;
	    }
	else {
	    p | iSPH;
	    if(iSPH >= myNumSPH)
		CkError("Too many SPH: %d vs %d\n", iSPH, myNumSPH);
	    myParticles[i].extraData = mySPHParticles + iSPH;
	    CkAssert(iSPH < myNumSPH);
	    }
	}
    if(myParticles[i].isStar()) {
	int iStar;
	if(!p.isUnpacking()) {
	    iStar = (extraStarData *)myParticles[i].extraData - myStarParticles;
	    CkAssert(iStar < myNumStar);
	    p | iStar;
	    }
	else {
	    p | iStar;
	    myParticles[i].extraData = myStarParticles + iStar;
	    CkAssert(iStar < myNumStar);
	    }
	}
    // extraData is not packed
    else if(p.isUnpacking() && !myParticles[i].isGas())
	myParticles[i].extraData = NULL;
  }
  for(unsigned int i=0;i<myNumSPH;i++){
    p | mySPHParticles[i];
  }
  for(unsigned int i=0;i<myNumStar;i++){
    p | myStarParticles[i];
  }
  }
  p | basefilename;
  p | boundingBox;
  p | iterationNo;

  p | rndGen;

  // Periodic variables
  p | nReplicas;
  p | fPeriod;
  p | bEwald;
  p | fEwCut;
  p | dEwhCut;
  p | bPeriodic;
  p | bComove;
  p | dRhoFac;

  p | numBuckets;
  p | iSweepGen;
  p | bDriftPending;
  p | bDriftPendingFirst;
  p | driftPend;
  p | driftPendFirst;
  p | iDriftPendHalfRung;
  p | nDriftPendDone;
#if INTERLIST_VER > 0
  p | prevBucket;
  p | prevRemoteBucket;
#endif
  p | ewaldCurrentBucket;
#if COSMO_STATS > 0
  p | myNumMACChecks;
  p | nodesOpenedLocal;
  p | nodesOpenedRemote;
  p | numOpenCriterionCalls;
  p | piecemass;
#endif

  if (p.isUnpacking()) {
    particleInterRemote = NULL;
    nodeInterRemote = NULL;
  }

  p | myPlace;

  p | bGasCooling;
  if(p.isUnpacking()){
    dm = NULL;
#ifndef COOLING_NONE
    if(!_inrestart) {           // not restarting from checkpoint
        dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
        if(bGasCooling)
            CoolData = CoolDerivsInit(dm->Cool);
        }
#endif
  }

  if (verbosity > 1) {
    if (p.isSizing()) {
      ckout << "TreePiece " << thisIndex << ": Getting PUP'd!";
      ckout << " size: " << ((PUP::sizer*)&p)->size();
      ckout << endl;
      }
  }
}

void TreePiece::reconstructNodeLookup(GenericTreeNode *node) {
  nodeLookupTable[node->getKey()] = node;
  node->particlePointer = &myParticles[node->firstParticle];
  if (node->getType() == Bucket) bucketList.push_back(node);
  GenericTreeNode *child;
  for (unsigned int i=0; i<node->numChildren(); ++i) {
    child = node->getChildren(i);
    if (child != NULL) reconstructNodeLookup(child);
  }
}

/** Check that all the particles in the tree are really in their boxes.
    Because the keys are made of only the first 21 out of 23 bits of the
    floating point representation, there can be particles that are outside
    their box by tiny amounts.  Whether this is bad is not yet known. */
void TreePiece::checkTree(GenericTreeNode* node) {
  if(node->getType() == Empty) return;
  if(node->getType() == Bucket) {
    for(unsigned int iter = node->firstParticle; iter <= node->lastParticle; ++iter) {
      if(!node->boundingBox.contains(myParticles[iter].position)) {
	ckerr << "Not in the box: Box: " << node->boundingBox << " Position: " << myParticles[iter].position << "\nNode key: " << keyBits(node->getKey(), KeyBits).c_str() << "\nParticle key: " << keyBits(myParticles[iter].key, KeyBits).c_str() << endl;
      }
    }
  } else if(node->getType() != NonLocal && node->getType() != NonLocalBucket) {
    GenericTreeNode* childIterator;
    for(unsigned int i = 0; i < node->numChildren(); ++i) {
      childIterator = node->getChildren(i);
      if(childIterator)
	checkTree(childIterator);
    }
  }
}

/// Color a node
string getColor(GenericTreeNode* node) {
  ostringstream oss;
  switch(node->getType()) {
  case Bucket:
  case Internal:
    oss << "black";
    break;
  case NonLocal:
  case NonLocalBucket:
    oss << "red";
    break;
  case Boundary:
    oss << "purple";
    break;
  default:
    oss << "yellow";
  }
  return oss.str();
}

/// Make a label for a node
string makeLabel(GenericTreeNode* node) {
  ostringstream oss;
  oss << keyBits(node->getKey(), NodeKeyBits) << "\\n";
  switch(node->getType()) {
  case Invalid:
    oss << "Invalid";
    break;
  case Bucket:
    oss << "Bucket";
    break;
  case Internal:
    oss << "Internal";
    break;
  case NonLocal:
    oss << "NonLocal: Chare " << node->remoteIndex;
    break;
  case NonLocalBucket:
    oss << "NonLocalBucket: Chare " << node->remoteIndex;
    break;
  case Empty:
    oss << "Empty";
    break;
  case Boundary:
    oss << "Boundary: Total N " << node->remoteIndex;
    break;
  case Top:
    oss << "Top";
    break;
  default:
    oss << "Unknown NodeType!";
  }
  return oss.str();
}

/// Print a text version of a tree
void TreePiece::printTree(GenericTreeNode* node, ostream& os) {
  if(node == 0)
    return;

  string nodeID = keyBits(node->getKey(), NodeKeyBits);
  os << nodeID << " ";
  int first, last;
  switch(node->getType()) {
  case Bucket:
    os << "Bucket: Size=" << (node->lastParticle - node->firstParticle + 1) << "(" << node->firstParticle << "-" << node->lastParticle << ")";
    break;
  case Internal:
    os << "Internal: Size=" << (node->lastParticle - node->firstParticle + 1) << "(" << node->firstParticle << "-" << node->lastParticle << ")";
    break;
  case NonLocal:
    nodeOwnership(node->getKey(), first, last);
    os << "NonLocal: Chare=" << node->remoteIndex << ", Owners=" << first << "-" << last;
    break;
  case NonLocalBucket:
    nodeOwnership(node->getKey(), first, last);
    CkAssert(first == last);
    os << "NonLocalBucket: Chare=" << node->remoteIndex << ", Owner=" << first << ", Size=" << node->particleCount << "(" << node->firstParticle << "-" << node->lastParticle << ")";
    break;
  case Boundary:
    nodeOwnership(node->getKey(), first, last);
    os << "Boundary: Totalsize=" << node->particleCount << ", Localsize=" << (node->lastParticle - node->firstParticle) << "(" << node->firstParticle + (node->firstParticle==0?1:0) << "-" << node->lastParticle - (node->lastParticle==myNumParticles+1?1:0) << "), Owners=" << first << "-" << last;
    break;
  case Empty:
    os << "Empty "<<node->remoteIndex;
    break;
  default:
      break;
  }
#ifndef HEXADECAPOLE
  if (node->getType() == Bucket || node->getType() == Internal || node->getType() == Boundary || node->getType() == NonLocal || node->getType() == NonLocalBucket)
    os << " V "<<node->moments.soft<<" "<<node->moments.cm.x<<" "<<node->moments.cm.y<<" "<<node->moments.cm.z<<" "<<node->moments.xx<<" "<<node->moments.xy<<" "<<node->moments.xz<<" "<<node->moments.yy<<" "<<node->moments.yz<<" "<<node->moments.zz<<" "<<node->boundingBox;
#endif
  os << "\n";

  if(node->getType() == NonLocal || node->getType() == NonLocalBucket || node->getType() == Bucket || node->getType() == Empty)
    return;

  GenericTreeNode* childIterator;
  for(unsigned int i = 0; i < node->numChildren(); ++i) {
    childIterator = node->getChildren(i);
    if(childIterator)
      printTree(childIterator, os);
    else {
      os << "\tnode [color=\"green\"]\n";
      os << "\t\"" << nodeID << i << "\" [label=\"None\"]\n";
      os << "\t\"" << nodeID << "\" -> \"" << nodeID << i << "\";\n";
    }
  }
}

/// Print a graphviz version of A tree
void TreePiece::printTreeViz(GenericTreeNode* node, ostream& os) {
  if(node == 0)
    return;

  string nodeID = keyBits(node->getKey(), NodeKeyBits);
  os << "\tnode [color=\"" << getColor(node) << "\"]\n";
  os << "\t\"" << nodeID << "\" [label=\"" << keyBits(node->getKey(), NodeKeyBits) << "\\n";
  int first, last;
  switch(node->getType()) {
  case Bucket:
    os << "Bucket\\nSize: " << (node->lastParticle - node->firstParticle + 1);
    break;
  case Internal:
    os << "Internal\\nSize: " << (node->lastParticle - node->firstParticle + 1);
    break;
  case NonLocal:
    nodeOwnership(node->getKey(), first, last);
    os << "NonLocal: Chare " << node->remoteIndex << "\\nOwners: " << (last-first+1) << "\\nRemote size: " << (node->lastParticle - node->firstParticle + 1);
    break;
  case NonLocalBucket:
    nodeOwnership(node->getKey(), first, last);
    os << "NonLocalBucket: Chare " << node->remoteIndex << "\\nOwner: " << first << "\\nSize: " << node->particleCount; //<< "(" << node->firstParticle << "-" << node->lastParticle << ")";
    break;
  case Boundary:
    os << "Boundary\\nTotalsize: " << node->particleCount << "\\nLocalsize: " << (node->lastParticle - node->firstParticle);
    break;
  case Empty:
    os << "Empty "<<node->remoteIndex;
    break;
  default:
      break;
  }

  os << "\"]\n";

  if(node->parent)
    os << "\t\"" << keyBits(node->parent->getKey(), NodeKeyBits) << "\" -> \"" << nodeID << "\";\n";

  if(node->getType() == NonLocal || node->getType() == NonLocalBucket || node->getType() == Bucket || node->getType() == Empty)
    return;

  GenericTreeNode* childIterator;
  for(unsigned int i = 0; i < node->numChildren(); ++i) {
    childIterator = node->getChildren(i);
    if(childIterator)
      printTreeViz(childIterator, os);
    else {
      os << "\tnode [color=\"green\"]\n";
      os << "\t\"" << nodeID << i << "\" [label=\"None\"]\n";
      os << "\t\"" << nodeID << "\" -> \"" << nodeID << i << "\";\n";
    }
  }
}

/// Write a file containing a graphviz dot graph of my tree
void TreePiece::report() {
  ostringstream outfilename;
  outfilename << "tree." << thisIndex << "." << iterationNo << ".dot";
  ofstream os(outfilename.str().c_str());

  os << "digraph G" << thisIndex << " {\n";
  os << "\tcenter = \"true\"\n";
  os << "\tsize = \"7.5,10\"\n";
  //os << "\tratio = \"fill\"\n";
  //os << "\tfontname = \"Courier\"\n";
  os << "\tnode [style=\"bold\"]\n";
  os << "\tlabel = \"Piece: " << thisIndex << "\\nParticles: "
     << myNumParticles << "\"\n";
  os << "\tfontname = \"Helvetica\"\n";
  printTreeViz(root, os);
  os << "}" << endl;

  os.close();

}

/// Print a text version of a tree
void printGenericTree(GenericTreeNode* node, ostream& os) {
  if(node == 0)
    return;

  string nodeID = keyBits(node->getKey(), NodeKeyBits);
  os << nodeID << " ";
  switch(node->getType()) {
  case Bucket:
    os << "Bucket: Size=" << (node->lastParticle - node->firstParticle + 1) << "(" << node->firstParticle << "-" << node->lastParticle << ")";
    break;
  case Internal:
    os << "Internal: Size=" << (node->lastParticle - node->firstParticle + 1) << "(" << node->firstParticle << "-" << node->lastParticle << ")";
    break;
  case NonLocal:
    os << "NonLocal: Chare=" << node->remoteIndex; //<< ", Owners=" << first << "-" << last;
    break;
  case NonLocalBucket:
    os << "NonLocalBucket: Chare=" << node->remoteIndex << ", Size=" << node->particleCount; //<< "(" << node->firstParticle << "-" << node->lastParticle << ")";
    break;
  case Boundary:
    os << "Boundary: Totalsize=" << node->particleCount << ", Localsize=" << (node->lastParticle - node->firstParticle) << "(" << node->firstParticle << "-" << node->lastParticle;
    break;
  case Empty:
    os << "Empty "<<node->remoteIndex;
    break;
  default:
      break;
  }
#ifndef HEXADECAPOLE
  if (node->getType() == Bucket || node->getType() == Internal || node->getType() == Boundary || node->getType() == NonLocal || node->getType() == NonLocalBucket)
    os << " V "<<node->moments.soft<<" "<<node->moments.cm.x<<" "<<node->moments.cm.y<<" "<<node->moments.cm.z<<" "<<node->moments.xx<<" "<<node->moments.xy<<" "<<node->moments.xz<<" "<<node->moments.yy<<" "<<node->moments.yz<<" "<<node->moments.zz;
#endif

  os << "\n";

  if(node->getType() == NonLocal || node->getType() == NonLocalBucket || node->getType() == Bucket || node->getType() == Empty)
    return;

  GenericTreeNode* childIterator;
  for(unsigned int i = 0; i < node->numChildren(); ++i) {
    childIterator = node->getChildren(i);
    if(childIterator)
      printGenericTree(childIterator, os);
    else {
      os << "\tnode [color=\"green\"]\n";
      os << "\t\"" << nodeID << i << "\" [label=\"None\"]\n";
      os << "\t\"" << nodeID << "\" -> \"" << nodeID << i << "\";\n";
    }
  }
}

#if COSMO_STATS > 0
CkReduction::reducerType TreePieceStatistics::sum;
#endif

/*
 * Collect treewalking statistics across all TreePieces
 */

void TreePiece::collectStatistics(const CkCallback& cb) {
  LBTurnInstrumentOff();
#if COSMO_DEBUG > 1 || defined CHANGA_REFACTOR_WALKCHECK || defined CHANGA_REFACTOR_WALKCHECK_INTERLIST

checkWalkCorrectness();
#endif

#if COSMO_STATS > 0
  u_int64_t nodeInterRemoteTotal = 0;
  u_int64_t particleInterRemoteTotal = 0;
  for (int i=0; i<numChunks; ++i) {
    nodeInterRemoteTotal += nodeInterRemote[i];
    particleInterRemoteTotal += particleInterRemote[i];
  }
  TreePieceStatistics tps(nodesOpenedLocal, nodesOpenedRemote, numOpenCriterionCalls,
      nodeInterLocal, nodeInterRemoteTotal, particleInterLocal, particleInterRemoteTotal, nActive);
  contribute(sizeof(TreePieceStatistics), &tps, TreePieceStatistics::sum, cb);
#else
  CkAbort("Invalid call, only valid if COSMO_STATS is defined");
#endif
}

// This is invoked when a remote node is received from the CacheManager
// It sets up a tree walk starting at node and initiates it
void TreePiece::receiveNodeCallback(GenericTreeNode *node, int chunk, int reqID, int awi, void *source){
  int targetBucket = decodeReqID(reqID);

  TreeWalk *tw;
  Compute *compute;
  State *state;

#ifdef CHANGA_REFACTOR_INTERLIST_PRINT_BUCKET_START_FIN
  if(source){
    int start, end;
    GenericTreeNode *testSource = (GenericTreeNode *)source;
    getBucketsBeneathBounds(testSource, start, end);
    CkPrintf("[%d] tgt=%d recv node %ld source = %ld(%d - %d) buckRem = %d + %d, remChunk = %d\n",thisIndex,decodeReqID(reqID), node->getKey(), testSource->getKey(), start, end, sRemoteGravityState->counterArrays[0][decodeReqID(reqID)], sLocalGravityState->counterArrays[0][decodeReqID(reqID)], sRemoteGravityState->counterArrays[1][chunk]);

      // check whether source contains target
      GenericTreeNode *target = bucketList[decodeReqID(reqID)];
      CkMustAssert(testSource->contains(target->getKey()), "source does not contain target\n");
  }
#endif
  // retrieve the activewalk record
  CkAssert(awi < activeWalks.size());

  ActiveWalk &a = activeWalks[awi];
  tw = a.tw;
  compute = a.c;
  state = a.s;

  // reassociate objects with each other
  tw->reassoc(compute);
  compute->reassoc(source, compute->getActiveRung(), a.o);

  // resume walk
  tw->resumeWalk(node, state, chunk, reqID, awi);

  // we need source to update the counters in all buckets
  // underneath the source. note that in the interlist walk,
  // the computeEntity of the compute will likely  have changed as the walk continued.
  // however, the resumeWalk function takes care to set it back to 'source'
  // after it is done walking.
  compute->nodeRecvdEvent(this,chunk,state,targetBucket);
}

void TreePiece::receiveParticlesCallback(ExternalGravityParticle *egp, int num, int chunk, int reqID, Tree::NodeKey &remoteBucket, int awi, void *source){
  Compute *c;
  State *state;

  CkAssert(awi < maxAwi);
  
  // retrieve the activewalk record
  ActiveWalk &a = activeWalks[awi];
  //tw = a.tw;
  c = a.c;
  state = a.s;

#ifdef CHANGA_REFACTOR_INTERLIST_PRINT_BUCKET_START_FIN
  if(source){
    int start, end;

    GenericTreeNode *testSource = (GenericTreeNode *)source;
    getBucketsBeneathBounds(testSource, start, end);

    CkPrintf("[%d] tgt=%d recv particles %ld source = %ld (%d - %d) buckRem = %d + %d, remChunk = %d\n",thisIndex,decodeReqID(reqID), remoteBucket, testSource->getKey(), start, end, sRemoteGravityState->counterArrays[0][decodeReqID(reqID)], sLocalGravityState->counterArrays[0][decodeReqID(reqID)], sRemoteGravityState->counterArrays[1][chunk]);

      // check whether source contains target
      GenericTreeNode *target = bucketList[decodeReqID(reqID)];
      CkMustAssert(testSource->contains(target->getKey()), "source does not contain target\n");
  }
#endif
  // Some sanity checks
  if(awi == interListAwi) {
#if INTERLIST_VER > 0
      ListCompute *lc = dynamic_cast<ListCompute *>(c);
      CkAssert(lc != NULL);
#else
      CkAbort("Using ListCompute in non-list version\n");
#endif
      }
  else if(awi == remoteGravityAwi) {
      GravityCompute *gc = dynamic_cast<GravityCompute *>(c);
      CkAssert(gc != NULL);
      }
  else if(awi == prefetchAwi) {
      PrefetchCompute *pc = dynamic_cast<PrefetchCompute *>(c);
      CkAssert(pc != NULL);
      }
  else {
      CkAssert(0);
      }
  
  c->reassoc(source, c->getActiveRung(), a.o);
  c->recvdParticles(egp,num,chunk,reqID,state,this, remoteBucket);
}

void TreePiece::receiveParticlesFullCallback(GravityParticle *gp, int num,
					     int chunk, int reqID,
					     Tree::NodeKey &remoteBucket,
					     int awi, void *source){
  Compute *c;
  State *state;

  // retrieve the activewalk record
  ActiveWalk &a = activeWalks[awi];
  c = a.c;
  state = a.s;

  c->reassoc(source, c->getActiveRung(), a.o);
  c->recvdParticlesFull(gp,num,chunk,reqID,state,this, remoteBucket);
}

void TreePiece::addActiveWalk(int iAwi, TreeWalk *tw, Compute *c, Opt *o,
			     State *s){
    activeWalks.insert(iAwi, ActiveWalk(tw,c,o,s));
}

void TreePiece::freeWalkObjects(){
#ifdef CHECK_WALK_COMPLETIONS
  CkPrintf("[%d]  TreePiece::freeWalkObjects\n", thisIndex);
#endif

  if(sTopDown){
    delete sTopDown;
    sTopDown = NULL;
  }

#if INTERLIST_VER > 0

  if(sInterListWalk) {
    delete sInterListWalk;
    sInterListWalk = NULL;
  }
#endif

  if(sGravity){
      sGravity->reassoc(0,0,sRemote);
#if INTERLIST_VER > 0 && defined CUDA
      if (!bUseCpu) {
        DoubleWalkState *state = (DoubleWalkState *) sRemoteGravityState;
        DoubleWalkState *rstate = (DoubleWalkState *) sInterListStateRemoteResume;
        delete state->particles;
        delete rstate->nodes;
        delete rstate->particles;
      }
#endif
    // remote-no-resume state
    sGravity->freeState(sRemoteGravityState);
    sRemoteGravityState = NULL;

#if INTERLIST_VER > 0
    // remote-resume state
    // overwrite copies of counters shared with sRemoteGravityState to
    // avoid double deletion.  See startGravity()
    sInterListStateRemoteResume->counterArrays[0] = NULL;
    sInterListStateRemoteResume->counterArrays[1] = NULL;
    sGravity->freeState(sInterListStateRemoteResume);
    sInterListStateRemoteResume = NULL;
#endif

    // local state
    sGravity->reassoc(0,0,sLocal);
    sGravity->freeState(sLocalGravityState);
    sLocalGravityState = NULL;

    delete sGravity;
    sGravity = NULL;
  }

  if(sPrefetch) {
    sPrefetch->freeState(sPrefetchState);
    delete sPrefetch;
    delete sPref;
    delete sLocal;
    delete sRemote;
    sPrefetch = NULL;
  }
}

void TreePiece::finishedChunk(int chunk){
  sRemoteGravityState->numPendingChunks--;
  if(sRemoteGravityState->numPendingChunks == 0){
#ifdef CHECK_WALK_COMPLETIONS
    CkPrintf("[%d] finishedChunk %d, calling markWalkDone\n", thisIndex, chunk);
#endif
    markWalkDone();
  }
}

void TreePiece::markWalkDone() {
    
    // There are always two walks to wait for: one saying that all
    // computation for our buckets are done and one saying that all
    // outstanding cache requests are satisfied.

    if (++completedActiveWalks == 2) {
	// At this point this treepiece has completed its walk.  However,
	// there may be outstanding requests by other pieces.  We need to
	// wait for all walks to complete before freeing data structures.
#ifdef CHECK_WALK_COMPLETIONS
        CkPrintf("[%d] inside markWalkDone, completedActiveWalks: %d, activeWalks: %d, contrib finishWalk\n", thisIndex, completedActiveWalks, (int) activeWalks.size());
#endif
    nodeLBMgrProxy.ckLocalBranch()->finishedTPWork();
#ifdef CUDA
    dm->gravityPieceDone();
#endif
    CkAssert(myNumParticles > 0 && getNumActiveParticles() > 0);
	CkCallback cb = CkCallback(CkIndex_TreePiece::finishWalk(), pieces);
	gravityProxy[thisIndex].ckLocal()->contribute(cb);
	}
    }

void TreePiece::finishWalk()
{
  if(verbosity > 1)
      CkPrintf("[%d] current load: %g current particles: %d\n", thisIndex,
	       getObjTime(), myNumParticles);
  completedActiveWalks = 0;
  freeWalkObjects();
#ifdef CACHE_MEM_STATS
  memPostCache = CmiMemoryUsage()/(1024*1024);
#endif
#ifdef CHECK_WALK_COMPLETIONS
  CkPrintf("[%d] inside finishWalk contrib callback\n", thisIndex);
#endif

#ifdef HAPI_TRACE
  if(verbosity > 1) {
      CkPrintf("[%d] (%d) HAPI_TRACE localnode: %lld\n", thisIndex, gravActiveRung, localNodeInteractions);
      CkPrintf("[%d] (%d) HAPI_TRACE remotenode: %lld\n", thisIndex, gravActiveRung, remoteNodeInteractions);
      CkPrintf("[%d] (%d) HAPI_TRACE remoteresumenode: %lld\n", thisIndex, gravActiveRung, remoteResumeNodeInteractions);
      CkPrintf("[%d] (%d) HAPI_TRACE localpart: %lld\n", thisIndex, gravActiveRung, localPartInteractions);
      CkPrintf("[%d] (%d) HAPI_TRACE remotepart: %lld\n", thisIndex, gravActiveRung, remotePartInteractions);
      CkPrintf("[%d] (%d) HAPI_TRACE remoteresumepart: %lld\n", thisIndex, gravActiveRung, remoteResumePartInteractions);
  }
#endif

#ifdef CUDA
  // The first piece of each process reports the process's gravity time
  double rec[DataManager::nGravRecord];
  dm->gravityRecord(rec);
  gravityProxy[thisIndex].ckLocal()->contribute(sizeof(rec), rec,
                                                CkReduction::max_double,
                                                cbGravity);
#else
  gravityProxy[thisIndex].ckLocal()->contribute(cbGravity);
#endif
}

#if INTERLIST_VER > 0
/// \brief get range of bucket numbers beneath a given TreeNode.
/// \param source Given TreeNode
/// \param start Index of first bucket (returned)
/// \param end Index of last bucket (returned)
void TreePiece::getBucketsBeneathBounds(GenericTreeNode *&source, int &start, int &end){
  start = source->startBucket;
  end = start+(source->numBucketsBeneath);
}

// called when missed data is received
void TreePiece::updateBucketState(int start, int end, int n, int chunk, State *state){
#if COSMO_PRINT_BK > 1 
  CkPrintf("[%d] data received book-keep\n", thisIndex);
#endif
  for(int i = start; i < end; i++){
    if(bucketList[i]->rungs >= gravActiveRung){
       state->counterArrays[0][i] -= n;
#if COSMO_PRINT_BK > 1
       CkPrintf("[%d] bucket %d numAddReq: %d,%d\n", thisIndex, i, sRemoteGravityState->counterArrays[0][i], sLocalGravityState->counterArrays[0][i]);
#endif

   // updatebucketstate is only called after we have finished
   // with received nodes/particles (i.e. after stateReady in
   // either case.) therefore, some work requests must already
   // have been issued before it was invoked, so there will
   // be a finishBucket call afterwards to ensure progress.
   if (bUseCpu) finishBucket(i);
    }
  }
  state->counterArrays[1][chunk] -= n;
}

// called on a miss
void TreePiece::updateUnfinishedBucketState(int start, int end, int n, int chunk, State *state){
#if COSMO_PRINT_BK > 1 
  CkPrintf("[%d] data missed book-keep (%d)\n", thisIndex, chunk);
#endif
  for(int i = start; i < end; i++){
    if(bucketList[i]->rungs >= gravActiveRung){
       state->counterArrays[0][i] += n;
#if COSMO_PRINT_BK > 1
       CkPrintf("[%d] bucket %d numAddReq: %d,%d\n", thisIndex, i, sRemoteGravityState->counterArrays[0][i], sLocalGravityState->counterArrays[0][i]);
#endif
    }
  }
  state->counterArrays[1][chunk] += n;
}
#endif // INTERLIST_VER


/* create this chare's portion of the image
   We're lazy, so use the existing DumpFrame framework
*/
 void TreePiece::liveVizDumpFrameInit(liveVizRequestMsg *msg) 
 {
   
   savedLiveVizMsg = msg;
   
   if(thisIndex == 0) {
        ckerr << "Calling liveViz setup on main chare" << endl;
	mainChare.liveVizImagePrep(msg);
   }
 }

/*
 * Utility to turn projections on or off
 * bOn == True => turn on.
 */
void TreePiece::setProjections(int bOn)
{
    if(bOn)
        traceBegin();
    else
        traceEnd();
}

/*
 * Gather memory use statistics recorded during the tree walk
 */
void TreePiece::memCacheStats(const CkCallback &cb) 
{
    int memOut[4];
    memOut[0] = memWithCache;
    memOut[1] = memPostCache;
    memOut[2] = nNodeCacheEntries;
    memOut[3] = nPartCacheEntries;
    contribute(4*sizeof(int), memOut, CkReduction::max_int, cb);
}

void TreePiece::balanceBeforeInitialForces(const CkCallback &cb){
  LDObjHandle handle = myRec->getLdHandle();

#ifdef LB_MANAGER_VERSION
  LBManager *lbMgr = LBManagerObj();
#else
  LBDatabase *lbMgr = LBDatabaseObj();
#endif

  int nlbs = lbMgr->getNLoadBalancers();

  if(nlbs == 0) { // no load balancers.  Skip this
      contribute(cb);
      return;
      }


  Vector3D<float> centroid;
  centroid.x = 0.0;
  centroid.y = 0.0;
  centroid.z = 0.0;
  for(int i = 1; i <= myNumParticles; i++){
    centroid += myParticles[i].position; 
  }
  if(myNumParticles > 0){
    centroid /= myNumParticles;
  }

  TaggedVector3D tv(centroid, handle, myNumParticles, myNumParticles, 0, 0);
  tv.tp = thisIndex;

  /*
  CkPrintf("[%d] centroid %f %f %f\n", 
                      thisIndex,
                      tv.vec.x,
                      tv.vec.y,
                      tv.vec.z
                      );
  */

  string msname("MultistepLB");
  string orb3dname("Orb3dLB");
  string ms_sfcname("MultistepLB_SFC");
  string ms_sfcdistname("MultistepLB_SFC_Dist");
  string ms_notoponame("MultistepLB_notopo");
  string msnode_notoponame("MultistepNodeLB_notopo");
  string orb3d_notoponame("Orb3dLB_notopo");
  string msorb_name("MultistepOrbLB");
  string hierarch_name("HierarchOrbLB");

  BaseLB **lbs = lbMgr->getLoadBalancers();
  int i;
  if(foundLB == Null){
    for(i = 0; i < nlbs; i++){
      if(msname == string(lbs[i]->lbName())){ 
        foundLB = Multistep;
        break;
      }
      else if(orb3dname == string(lbs[i]->lbName())){ 
        foundLB = Orb3d;
        break;
      }
      else if(ms_sfcname == string(lbs[i]->lbName())
              || ms_sfcdistname == string(lbs[i]->lbName())){
          foundLB = Multistep_SFC;
          break;
      }
     else if(ms_notoponame == string(lbs[i]->lbName())){ 
        foundLB = Multistep_notopo;
        break;
      }
     else if(msnode_notoponame == string(lbs[i]->lbName())){ 
        foundLB = MultistepNode_notopo;
        break;
      }
     else if(msorb_name == string(lbs[i]->lbName())){ 
        foundLB = MultistepOrb;
        break;
      }
      else if(orb3d_notoponame == string(lbs[i]->lbName())){
        foundLB = Orb3d_notopo;
        break;
      } else if(hierarch_name == string(lbs[i]->lbName())) {
        foundLB = HierarchOrb;
      }
    }
  }

  if (foundLB != Null) {        // We found an LB that can use the
                                // Treepiece's spacial information
      if (CkpvAccess(_lb_obj_index) != -1) {
          void *data = getObjUserData(CkpvAccess(_lb_obj_index));
          *(TaggedVector3D *)data = tv;
          }
      }
  // this will be called in resumeFromSync()
  callback = cb;
  AtSync();
}

// Choose a piece from among the owners from which to
// request moments in such a way that they are evenly distributed over
// the owners.
int TreePiece::getResponsibleIndex(int first, int last){
    int which = first + (thisIndex % (1 + last - first));
    if(verbosity > 3) 
	CkPrintf("[tp %d] choosing responsible index %d from %d to %d\n",
		 thisIndex,
		 dm->responsibleIndex[which], first, last);
  return dm->responsibleIndex[which];
}

#include "TreePieceReplica.h"

void TreePiece::replicateTreePieces(const CkCallback& cb) {
	acks_count = 0;
	if (root == NULL) {
		contribute(cb);
		return;
	}

	int depth_count = ((Tree::BinaryTreeNode*)root)->countDepth(100000000);
	// CkPrintf("[%d] Depth %d ^^^^ root key %d\n", thisIndex, depth_count, root->getKey());

	for (int i = 0; i < _nTPReplicas; i++) {
		int k = replicaPe(thisIndex, i);

                TreeReplicaMsg *reply = new (depth_count * ALIGN_DEFAULT(sizeof(Tree::BinaryTreeNode)))
                    TreeReplicaMsg(root->getKey(), thisIndex);


		((Tree::BinaryTreeNode*)root)->packNodes((Tree::BinaryTreeNode*)reply->data, depth_count, 0);
		tpReplicaProxy[k].recvTreePiece(reply);

		acks_count++;
	}
	cbrepl = cb;
}

void TreePiece::recvAck() {
	acks_count--;
	if (acks_count == 0) {
		contribute(cbrepl);
	}
}

std::map<NodeKey,NonLocalMomentsClientList>::iterator TreePiece::createTreeBuildMomentsEntry(GenericTreeNode *pickedNode){
  std::pair<std::map<NodeKey,NonLocalMomentsClientList>::iterator,bool> ret;
  ret = nonLocalMomentsClients.insert(make_pair(pickedNode->getKey(),NonLocalMomentsClientList(pickedNode)));
  CkAssert(ret.second);
  return ret.first;
}

#ifdef CUDA
void TreePiece::clearMarkedBuckets(CkVec<GenericTreeNode *> &markedBuckets){
  int len = markedBuckets.length();
  for(int i = 0; i < len; i++){
    markedBuckets[i]->bucketArrayIndex = -1;
  }
}

void TreePiece::clearMarkedBucketsAll(){
  for(int i = 0; i < numBuckets; i++){
    bucketList[i]->bucketArrayIndex = -1;
  }
}

#endif

#ifdef REDUCTION_HELPER
ReductionHelper::ReductionHelper(){
}

ReductionHelper::ReductionHelper(CkMigrateMessage *m) : CBase_ReductionHelper(m){
}

void ReductionHelper::pup(PUP::er &p){
    CBase_ReductionHelper::pup(p);
}

void ReductionHelper::countTreePieces(const CkCallback &cb){
  // count the number of tree pieces on this PE
  senseLocalTreePieces();
  // no tree pieces can have called "reduce()" at this point
  numTreePiecesCheckedIn = 0;

  //CkPrintf("ReductionHelper %d counted %d pieces on PE\n", CkMyPe(), myNumTreePieces);

  contribute(cb);
}

/// The PE-wide bin counts that the local TreePieces add their counts to;
/// zeroed when the first piece of an evaluation asks for it.
int64_t *ReductionHelper::binCountsFor(int nBins){
  if(numTreePiecesCheckedIn == 0){
    myBinCounts.resize(nBins);
    memset(&myBinCounts[0], 0, nBins*sizeof(int64_t));
  }
  CkAssert(nBins == myBinCounts.size());
  return &myBinCounts[0];
}

void ReductionHelper::reduceBinCounts(int nBins, const CkCallback &cb){
  numTreePiecesCheckedIn++;
  
  //CkPrintf("ReductionHelper %d recvd %d/%d contributions\n", CkMyPe(), numTreePiecesCheckedIn, myNumTreePieces);
  CkAssert(nBins == myBinCounts.size());

  // is it time to contribute to PE-wide reduction yet?
  if(numTreePiecesCheckedIn == localTreePieces.presentTreePieces.size()){
    //CkPrintf("ReductionHelper %d contributing to PE-level reduction\n", CkMyPe());
    numTreePiecesCheckedIn = 0;
    contribute(sizeof(int64_t)*myBinCounts.size(), &myBinCounts[0], CkReduction::sum_long, cb);
  }

}

void TreePieceCounter::addLocation(CkLocation &loc){
  const int *indexData = loc.getIndex().data();
  TreePiece *tp = treeProxy[indexData[0]].ckLocal();
  presentTreePieces.push_back(tp);
}

void TreePieceCounter::reset() {
  presentTreePieces.resize(0);
}

void ReductionHelper::senseLocalTreePieces(){
  localTreePieces.reset();                          
  CkLocMgr *mgr = treeProxy.ckLocMgr();        
  mgr->iterate(localTreePieces);              
}

#endif
