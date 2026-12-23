/*
 * Implementation of the "smooth" operations needed for SPH.
 * 
 * "smooth" itself is a search for the kth nearest neighbors.  No
 * calculations can be done until all the neighbors are found since
 * the operations will depend on the distance to the kth nearest neighbor.
 *
 * Proposed strategy for bucketwise smooth (this is different than
 * PKDGRAV, which does a particle at a time): each particle in a bucket
 * maintains its own priority queue.  Disadvantage: each "openCriterion"
 * results in nBucket tests, but most of those tests have to be performed
 * anyway.
 *
 * Priority queues are kept in the NearNeighborState class.
 *
 * How do I keep track of which particles are already in the queues?
 * 
 * Discussion of strategies:
 *
 * PKDGRAV: primes the priority queue with particles in tree order
 * starting with the bucket particles.
 * Once a particle is finished, the nearest unfinished particle in the
 * priority queue is done next ("the snake").
 * This requires: 1) a "smooth done" bit for each particle.  2) This
 * also requires a hash table to know if a particle is already in the
 * queue.
 * 
 * We would like to search more than one particle at once.  
 * That last bit means we need a hash table per particle, which seems
 * overkill.  We could avoid this by using a walk that 1) goes through
 * the particles in order, and 2) skips the preloaded particles.
 * Another way to avoid the hash table is to start the particle
 * priority queue with a single particle that is known not to be in
 * the final list, e.g. the 33rd closest particle. This is what is
 * done below.
 */

#include "ParallelGravity.h"
#include "TreeWalk.h"
#include "DataManager.h"
#include "Opt.h"
#include "smooth.h"
#include "Space.h"
#include "CkLoopAPI.h"
#include "IntraNodeLBManager.h"
#include <float.h>
#include <functional>

/// Point to the smooth parameters during a smooth walk.  This is for
/// use by the EntryTypeSmoothParticle::unpack() method.

SmoothParams *globalSmoothParams;

SmoothProfPe smoothProf[SMOOTHPROF_MAXPE];

/*
 * There is actually not much "work" for the smooth walk.  This method
 * makes the decision about whether to keep a node or not.  If we keep
 * a node, and its a bucket, then we check each particle with
 * bucketCompare().
 */
int SmoothCompute::doWork(GenericTreeNode *node, // Node to test
			  TreeWalk *tw,
			  State *state,
			  int chunk,
			  int reqID, // bucket we are working with
			  bool isRoot, 
			  bool &didcomp, int awi)
{
    // so that we have a quick return in case of empty nodes
    if(node->getType() == Empty || node->getType() == CachedEmpty){
	return DUMP;
	}
    if(!(node->iParticleTypes & params->iType)) {
	return DUMP; // no particles of appropriate type
	}
    // The neighbours in other processes of a bucket in a ball query come
    // with the replies to the query.
    if(bqBucket != NULL && bqBucket[decodeReqID(reqID)] == BQ_QUERY) {
	switch(node->getType()) {
	case NonLocal: case NonLocalBucket: case Cached: case CachedBucket:
	    return DUMP;
	default:
	    break;
	    }
	}
    // check opening criterion
    int open = openCriterion(tp, node, reqID, state);
    // Turn open into an action
    int action = opt->action(open, node);
    // Other ranks' buckets go through the cache so that their particles are
    // only written by their own rank, unless the smooth allows in-place use.
    if(action == KEEP_LOCAL_BUCKET && node->iRank != ownerRank
       && !params->bLocalInPlace())
	action = KEEP_REMOTE_BUCKET;  // treat other rank's buckets as remote.
    if(action == KEEP){
	// Bounds intersect ball; descend to children
	return KEEP;
	}
    else if(action == COMPUTE) {
	CkAssert(0);
	}
    else if(action == KEEP_LOCAL_BUCKET) {
	// Search bucket for contained particles
	GravityParticle *part = node->particlePointer;
	
	for(int i = node->firstParticle; i <= node->lastParticle; i++) {
	    if(!TYPETest(&part[i-node->firstParticle], params->iType))
		continue;
	    // particle is part of search tree.
	    bucketCompare(tp, &part[i-node->firstParticle],
			  (GenericTreeNode *) computeEntity,
			  tp->getParticles(),
			  tp->decodeOffset(reqID),
                          state);
	    }
	return DUMP;
	}
    else if(action == KEEP_REMOTE_BUCKET) {
	if(frontier) {  // walk shared with another PE: the owner fetches it
	    frontier->push_back({node, -1, chunk, reqID});
	    return DUMP;
	    }
	// A recording pass (iNbrs 1) gets copies that are kept as ghosts after
	// the pass, so the saved lists may point into them.
	GravityParticle *part;
	part = tp->requestSmoothParticles(node->getKey(),
				    chunk, 
				    node->remoteIndex, 
				    node->firstParticle, 
				    node->lastParticle, 
				    reqID, awi, computeEntity);
	if(part) {
	    // Particles available; Search for contained.
	    for(int i = node->firstParticle; i <= node->lastParticle; i++) {
		if(!TYPETest(&part[i-node->firstParticle], params->iType))
		    continue;
		// particle is part of search tree.
		bucketCompare(tp, &part[i-node->firstParticle],
			      (GenericTreeNode *) computeEntity,
			      tp->getParticles(),
			      tp->decodeOffset(reqID),
                              state);
		}
	    }
	else {
	    // Missed cache; record this
	    state->counterArrays[0][decodeReqID(reqID)]
		+= node->lastParticle - node->firstParticle+1;
	    }
	
	return DUMP;
	}
    else if(action == DUMP) {
	return DUMP;
	}
    CkAbort("SmoothCompute: bad walk");
    return -1;
    }

/*
 * reassociate bucket
 */
void SmoothCompute::reassoc(void *ce, int ar, Opt *o){
  computeEntity = ce; 
  activeRung = ar;
  opt = o;
}

void SmoothCompute::nodeMissedEvent(int reqID, int chunk, State *state, TreePiece *tp)
{
    int reqIDlist = decodeReqID(reqID);
    state->counterArrays[0][reqIDlist]++;
    }

// called after constructor, so tp should be set
State *KNearestSmoothCompute::getNewState(int nBuckets){
  int iFirst, iLast;
  tp->smoothActiveRange(iFirst, iLast);
  NearNeighborState *state = new NearNeighborState(iFirst, iLast);
  state->targets.layout(tp->bucketNSmoothActive);
  // array to keep track of outstanding requests
  state->counterArrays[0] = new int [nBuckets];
  state->counterArrays[1] = 0;

  for(int j = 0; j < nBuckets; ++j){
    state->counterArrays[0][j] = 1;	// so we know that the local
					// walk is not finished.
    }
  state->started = true;
  CkAssert(tp->myTreeParticles >= 0);
  state->nParticlesPending = tp->myTreeParticles;
  state->currentBucket = 0;
  state->bWalkDonePending = 0;
  return state;
}

/*
 * Return true if a sphere centered at pos with radius^2 of rsq
 * intersects the bounding box of node.
 * This is being used instead of the Space intersect method so we can use
 * radius^2 for efficiency.
 */
static inline bool
intersect(OrientedBox<cosmoType>& box, Vector3D<cosmoType> pos, cosmoType rsq)
{
    cosmoType dsq = 0.0;
    cosmoType delta;
    
    if((delta = box.lesser_corner.x - pos.x) > 0)
	dsq += delta * delta;
    else if((delta = pos.x - box.greater_corner.x) > 0)
	dsq += delta * delta;
    if(rsq < dsq)
	return false;
    if((delta = box.lesser_corner.y - pos.y) > 0)
	dsq += delta * delta;
    else if((delta = pos.y - box.greater_corner.y) > 0)
	dsq += delta * delta;
    if(rsq < dsq)
	return false;
    if((delta = box.lesser_corner.z - pos.z) > 0)
	dsq += delta * delta;
    else if((delta = pos.z - box.greater_corner.z) > 0)
	dsq += delta * delta;
    return (dsq <= rsq);
    }

/// Whether an active particle of bucket b
/// (squared search radius t.r2) at position - offset needs a node: its
/// ball may intersect the box ball, or, if inv is given, the box inv
/// contains it.  On SIMD lanes, with the same arithmetic as intersect().
static bool targetsOpen(const SmoothTargets &t, int b,
                        const OrientedBox<cosmoType> *ball,
                        const OrientedBox<double> *inv,
                        const Vector3D<double> &offset)
{
    const SimdDouble lane = laneGen<SimdDouble>([](int l) { return l; });
    double lo[3] = {0.0, 0.0, 0.0}, hi[3] = {0.0, 0.0, 0.0};
    if(ball) {
        lo[0] = ball->lesser_corner.x; lo[1] = ball->lesser_corner.y;
        lo[2] = ball->lesser_corner.z;
        hi[0] = ball->greater_corner.x; hi[1] = ball->greater_corner.y;
        hi[2] = ball->greater_corner.z;
        }
    const int first = t.base[b];
    const int end = first + t.count[b];
    for(int kb = first; kb < end; kb += simdDoubleWidth) {
        const SimdDouble pos[3] = {simdLoadU(&t.x[kb]) - offset.x,
                                   simdLoadU(&t.y[kb]) - offset.y,
                                   simdLoadU(&t.z[kb]) - offset.z};
        const SimdDouble r2 = simdLoadU(&t.r2[kb]);
        decltype(r2 < 0.0) bOpen(false);
        if(ball) {
            SimdDouble dsq = 0.0;
            for(int k = 0; k < 3; ++k) {
                const SimdDouble dLow = lo[k] - pos[k];
                const SimdDouble dHigh = pos[k] - hi[k];
                const SimdDouble delta = select(dLow > 0.0, dLow,
                                                select(dHigh > 0.0, dHigh,
                                                       SimdDouble(0.0)));
                dsq += delta*delta;
                }
            bOpen = dsq <= r2;
            }
        if(inv)
            bOpen = bOpen || (pos[0] >= inv->lesser_corner.x && pos[0] <= inv->greater_corner.x
                && pos[1] >= inv->lesser_corner.y && pos[1] <= inv->greater_corner.y
                && pos[2] >= inv->lesser_corner.z && pos[2] <= inv->greater_corner.z);
        if(any_of(bOpen && lane < double(end - kb)))
            return true;
        }
    return false;
}

/**
 * Opening criterion for the smoothBucket walk.
 * Return true if we must open the node.
 */
int KNearestSmoothCompute::openCriterion(TreePiece *ownerTP, 
				  GenericTreeNode *node, // Node to test
				  int reqID, State *state) {
    GenericTreeNode *myNode = (GenericTreeNode *) computeEntity;
    Vector3D<cosmoType> offset = ownerTP->decodeOffset(reqID);
    NearNeighborState *nstate = (NearNeighborState *)state;
    
    double rBucket = myNode->sizeSm + myNode->fKeyMax;
    if(!intersect(node->boundingBox, myNode->centerSm - offset,
		  rBucket*rBucket))
	return 0;

    return targetsOpen(nstate->targets, myNode->startBucket,
                       &node->boundingBox, nullptr, offset);
}

inline double sqr(double x) { return x*x; }

/// The kNN ball of a particle has reached the h_min floor: its radius is the
/// floor from now on.  The radius goes on a sentinel (p == NULL) at Q[0], so
/// that no neighbour's distance is overwritten: an existing sentinel is
/// swapped in, else the neighbour at Q[0] moves to the end.
static inline void knnFloorRadius(CkVec<pqSmoothNode> &Q, double dFloor2)
{
    if(Q[0].p != NULL) {
	size_t i = 1;
	while(i < Q.size() && Q[i].p != NULL)
	    i++;
	if(i < Q.size())
	    std::swap(Q[0], Q[i]);
	else {
	    pqSmoothNode pqOld = Q[0];
	    Q[0].p = NULL;
	    Q.push_back(pqOld);
	    }
	}
    Q[0].fKey = dFloor2;
}

/**
 * Test a given particle against all the priority queues in the
 * bucket.
 */

void KNearestSmoothCompute::bucketCompare(TreePiece *ownerTP,
				  GravityParticle *p,  // Particle to test
				  GenericTreeNode *node, // bucket
				  GravityParticle *particles, // local
							      // particle data
				  Vector3D<double> offset,
                                  State *state
				  ) 
{
    NearNeighborState *nstate = (NearNeighborState *)state;
    Vector3D<double> rp = offset + p->position;
    Vector3D<double> drBucket = node->centerSm - rp;
    if(sqr(node->sizeSm + node->fKeyMax) < drBucket.lengthSquared())
	return;		// particle is outside all smoothing radii
    SmoothTargets &t = nstate->targets;
    const int first = t.base[node->startBucket];
    const int end = first + t.count[node->startBucket];
    bool bChanged = false;
    for(int kb = first; kb < end; kb += simdDoubleWidth) {
      // On SIMD lanes, the targets this particle may be a neighbour of
      const SimdDouble dx = simdLoadU(&t.x[kb]) - rp.x;
      const SimdDouble dy = simdLoadU(&t.y[kb]) - rp.y;
      const SimdDouble dz = simdLoadU(&t.z[kb]) - rp.z;
      const auto bNear = dx*dx + dy*dy + dz*dz
          <= simdLoadU(&t.r2[kb])*(1.0 + dTargetSlack);
      if(none_of(bNear))
	continue;
      for(int k = kb; k < kb + simdDoubleWidth && k < end; ++k) {
	if(!laneTest(bNear, k - kb))
	    continue;
	const int j = t.idx[k];
	if(!params->isSmoothActive(&particles[j]))
	    continue;
	CkVec<pqSmoothNode> &Q = nstate->Q(j);
	double rOld2 = Q[0].fKey; // Ball radius
	Vector3D<double> dr = particles[j].position - rp;
	
	// include particle if less than the current search radius, or
	// less than the h_min limit set by softening.
	if(rOld2 >= dr.lengthSquared()) {
	    pqSmoothNode pqNew;
	    pqNew.fKey = dr.lengthSquared();
	    pqNew.dx = dr;
	    pqNew.p = p;
	    // Perform replacement if we've got enough particles and
	    // we are not hitting the h_min limit.
	    const double dFloor2 = dfBall2OverSoft2*sqr(particles[j].soft);
	    if(iLowhFix && rOld2 <= dFloor2) {
		knnFloorRadius(Q, dFloor2);
		Q.push_back(pqNew);
		}
	    else {
		if(Q.size() >= nSmooth) {
		    std::pop_heap(&(Q[0]) + 0, &(Q[0]) + nSmooth);
		    Q.resize(Q.size()-1); 	// pop if list is full
		    }
		Q.push_back(pqNew);
		std::push_heap(&(Q[0]) + 0, &(Q[0]) + Q.size());
		// Nor may the ball shrink below the floor: the walk would
		// pass over the nodes between the two radii, and the
		// finish would keep the smaller one.
		if(iLowhFix && Q[0].fKey <= dFloor2)
		    knnFloorRadius(Q, dFloor2);
		}
	    t.r2[k] = Q[0].fKey;
	    bChanged = true;
	    }
	}
      }
    if(!bChanged)
	return;
    double dKeyMaxBucket = 0.0;
    for(int k = first; k < end; ++k)
	if(t.r2[k] > dKeyMaxBucket)
	    dKeyMaxBucket = t.r2[k];
    node->fKeyMax = sqrt(dKeyMaxBucket);
    }


/**
 * Process particles received from missed Cache request
 */
void KNearestSmoothCompute::recvdParticlesFull(GravityParticle *part,
				   int num, int chunk,int reqID, State *state,
				   TreePiece *tp, Tree::NodeKey &remoteBucket){

  Vector3D<cosmoType> offset = tp->decodeOffset(reqID);
  int reqIDlist = decodeReqID(reqID);
  CkAssert(num > 0);
  state->counterArrays[0][reqIDlist] -= num;

  GenericTreeNode* reqnode = tp->bucketList[reqIDlist];

  for(int i=0;i<num;i++){
      if(!TYPETest(&part[i], params->iType))
	  continue;
      bucketCompare(tp, &part[i], reqnode, tp->myParticles, offset, state);
      }
  ((NearNeighborState *)state)->finishBucketSmooth(reqIDlist, tp);
}

void KNearestSmoothCompute::nodeRecvdEvent(TreePiece *owner, int chunk, State *state,
				  int reqIDlist){
  state->counterArrays[0][reqIDlist]--;
  ((NearNeighborState *)state)->finishBucketSmooth(reqIDlist, owner);
}

void TreePiece::setupSmooth() {

  // XXX I don't believe any of the Chunks are used in the smooth walk.
  dm->getChunks(numChunks, prefetchRoots);
  CkArrayIndexMax idxMax = CkArrayIndex1D(thisIndex);
  if (numChunks == 0 && myNumParticles == 0) numChunks = 1;
  cacheSmoothPart.ckLocalBranch()->cacheSync(numChunks, idxMax, localIndex);
  // No merged tree on this process (no piece holds particles): no node-cache
  // phase, see TreePiece::startGravity()
  if (dm->getRoot() != NULL)
    cacheNode.ckLocalBranch()->cacheSync(numChunks, idxMax, localIndex);
  
  // The following if is necessary to prevent nodes containing only TreePieces
  // without particles from getting stuck and crashing.
  if (myNumParticles == 0) {
    // No particles assigned to this TreePiece
      for (int i=0; i< numChunks; ++i) {
	  cacheSmoothPart[CkMyPe()].finishedChunk(i, 0);
	  }
      return;
  }
  
}

// Start tree walk and smooth calculation

void TreePiece::startSmooth(// type of smoothing and parameters
				     SmoothParams* params,
				     int iLowhFix,
				     int nSmooth,
				     double dfBall2OverSoft2,
				     const CkCallback& cb) {

  LBTurnInstrumentOn();         // Be sure the Load Balancer is running.
  CkAssert(nSmooth > 0);
  smoothLocalBegin();
  if (myNumParticles > 0)
      CkAssert(root->nSPH == nTotalSPH);
  cbSmooth = cb;
  activeRung = params->activeRung;
  if(params->bRaisesRungs()) clearRungBounds();
  iSmoothKind = SMOOTH_KNN;
  const bool bBarrier = params->bSetupBarrier();

  try {
  setupSmooth();
  if (myNumParticles == 0) {
      smoothLocalDone();
      if(bBarrier)
          smoothSetupBarrier();
      else
          markSmoothWalkDone();
      return;
      }

  // Create objects that are reused by all buckets
  twSmooth = new BottomUpTreeWalk;
  sSmooth = new KNearestSmoothCompute(this, params, nSmooth, iLowhFix,
				      dfBall2OverSoft2);
      
  initBucketsSmooth(sSmooth);

  // creates and initializes nearneighborstate object
  sSmoothState = sSmooth->getNewState(numBuckets);
  optSmooth = new SmoothOpt;
  processReqSmoothParticles();

  activeWalks.reserve(maxAwi);
  addActiveWalk(smoothAwi, twSmooth,sSmooth,optSmooth,sSmoothState);
#ifdef CHECK_WALK_COMPLETIONS
  CkPrintf("[%d] addActiveWalk smooth (%d)\n", thisIndex, activeWalks.length());
#endif

  if(bBarrier)
      smoothSetupBarrier();
  else if(sSmooth->nActive == 0)
      smoothIdleDone();
  else
      calculateSmoothLocal();
  }
  catch (std::bad_alloc) {
	CkAbort("Out of memory in startSmooth");
	}
}

// Initialize particles in bucket and bucket bookkeeping
// Template for both SmoothCompute and ReSmoothCompute types.

template <class Tsmooth>
void TreePiece::initBucketsSmooth(Tsmooth tSmooth) {
  tSmooth->nActive = 0;
  bucketNSmoothActive.assign(numBuckets, 0);
  const int bGasOnly = tSmooth->params->bActiveGasOnly();
  // Smooths of flagged particles skip the buckets that the record of an
  // earlier one shows without a flag, else they record the flags.  Only
  // gas is ever flagged.
  const bool bFlagActive = tSmooth->params->bNbrFlagActive();
  const bool bUseRecord = bFlagActive && bNbrFlagRecord;
  const bool bRecord = bFlagActive && !bNbrFlagRecord;
  // The marking's record bounds the flagged buckets: the others need no
  // look at their particles
  const bool bGeo = bRecord && bGeoFlagRecord
      && bucketGeoFlagged.size() == numBuckets;
  bGeoFlagRecord = false;
  if (bRecord)
      bucketNbrFlagged.assign(numBuckets, 0);
  bNbrFlagRecord = bFlagActive;
  for (unsigned int j=0; j<numBuckets; ++j) {
    GenericTreeNode* node = bucketList[j];
    if (bUseRecord && !bucketNbrFlagged[j])
        continue;  // no flagged particle
    if (bGeo && !bucketGeoFlagged[j]) {
#ifdef GEO_RECORD_CHECK
        for(int i = node->firstParticle; i <= node->lastParticle; ++i)
            if(TYPETest(&myParticles[i], TYPE_NbrOfACTIVE))
                CkAbort("GEO_RECORD_CHECK: flagged particle in a bucket outside the marking's record");
#endif
        continue;  // no flagged particle
        }
    if (bGasOnly && node->nSPH == 0)
        continue;  // no particle to set up
    if (bRungBounds && tSmooth->params->bBucketIdle(node->rungs,
                           bBucketTypes ? node->iParticleTypes : ~0u)) {
        if (bRecord && node->nSPH > 0)
            bucketNbrFlagged[j] = 1;  // flags not looked at
        continue;  // no active particle and nothing to set up
        }

    // TODO: active bounds may give a performance boost in the
    // multi-timstep regime.
    // node->boundingBox.reset();  // XXXX dangerous should have separate
				// Active bounds
    for(int i = node->firstParticle; i <= node->lastParticle; ++i) {
	if(tSmooth->params->isSmoothActive(&myParticles[i])) {
	    tSmooth->params->initSmoothParticle(&myParticles[i]);
	    // node->boundingBox.grow(myParticles[i].position);
	    }
	else if (TYPETest(&myParticles[i], tSmooth->params->iType)) {
	    tSmooth->params->initTreeParticle(&myParticles[i]);
	    }
	// Count after the init: it can make a particle active (the hot gas
	// promotion clears TYPE_PROMOTED there).
	if(tSmooth->params->isSmoothActive(&myParticles[i])) {
	    tSmooth->nActive++;
	    bucketNSmoothActive[j]++;
	    }
	if(bRecord && TYPETest(&myParticles[i], TYPE_NbrOfACTIVE))
	    bucketNbrFlagged[j] = 1;
	}
    }
  bBucketTypes = false;  // the pass may flag particles
}

/// @brief Whether a box reaches particles of type iType that are not in
/// the process tree under node (other processes' nodes are NonLocal).
static bool boxReachesRemote(GenericTreeNode *node,
                             const OrientedBox<double> &box, int iType)
{
    if(node == NULL || !(node->iParticleTypes & iType))
        return false;
    switch(node->getType()) {
    case Empty: case CachedEmpty: case Bucket: case Internal:
        return false;  // in a piece of this process
    default:
        break;
    }
    if(!Space::intersect(node->boundingBox, box))
        return false;
    switch(node->getType()) {
    case NonLocal: case NonLocalBucket: case Cached: case CachedBucket:
        return true;
    default:
        break;
    }
    for(int i = 0; i < node->numChildren(); i++)
        if(boxReachesRemote(node->getChildren(i), box, iType))
            return true;
    return false;
}

/// @brief Whether the balls of this piece's active particles reach
/// particles of other processes, which the walks fetch through the cache.
bool TreePiece::smoothReachesRemote(SmoothParams *params)
{
    OrientedBox<double> box;
    for(unsigned int j = 0; j < numBuckets; j++) {
        if(!bucketSmoothActive(j))
            continue;
        for(int i = bucketList[j]->firstParticle;
            i <= bucketList[j]->lastParticle; i++) {
            GravityParticle *p = &myParticles[i];
            if(!params->isSmoothActive(p))
                continue;
            Vector3D<double> pos(p->position.x, p->position.y, p->position.z);
            Vector3D<double> r(p->fBall, p->fBall, p->fBall);
            box.grow(pos - r);
            box.grow(pos + r);
            }
        }
    if(box.lesser_corner.x > box.greater_corner.x)
        return false;  // no active particle
    for(int cr = 0; cr < numChunks; cr++) {
        GenericTreeNode *chunkRoot = dm->chunkRootToNode(prefetchRoots[cr]);
        for(int x = -nReplicas; x <= nReplicas; x++)
            for(int y = -nReplicas; y <= nReplicas; y++)
                for(int z = -nReplicas; z <= nReplicas; z++) {
                    Vector3D<double> off(x*fPeriod.x, y*fPeriod.y,
                                         z*fPeriod.z);
                    OrientedBox<double> b;
                    b.lesser_corner = box.lesser_corner + off;
                    b.greater_corner = box.greater_corner + off;
                    if(boxReachesRemote(chunkRoot, b, params->iType))
                        return true;
                    }
        }
    return false;
}

/// @brief Priority of the piece's walk messages: above gravity, and pieces
/// that fetch from other processes before the others, so that the fetches
/// and the parts of shared walks only the owner can do overlap other walks.
int TreePiece::smoothWalkPriority(SmoothParams *params)
{
    return thisIndex + 1
        - (smoothReachesRemote(params) ? numTreePieces : 0);
}

// Start the smoothing

void TreePiece::calculateSmoothLocal() {
    dummyMsg *msg = new (8*sizeof(int)) dummyMsg;
    // Give smooths higher priority than gravity
    *((int *)CkPriorityPtr(msg)) = smoothWalkPriority(sSmooth->params);
    CkSetQueueing(msg,CK_QUEUEING_IFIFO);
    // msg->val=0;
    thisProxy[thisIndex].nextBucketSmooth(msg);
    }

//
// Do the next set of buckets
//
void TreePiece::nextBucketSmooth(dummyMsg *msg){
  if(smoothShareBatch(SMOOTH_KNN)) {
    if(sSmoothState->currentBucket < numBuckets)
      thisProxy[thisIndex].nextBucketSmooth(msg);
    else {
      smoothLocalDone();
      delete msg;
      }
    return;
    }
  unsigned int i=0;

  int currentBucket = sSmoothState->currentBucket;
  
  // smooths are faster than gravity, and they need cache messages to
  // get through.  Therefore yield after every bucket.
  while(i<1 && currentBucket<numBuckets){
    // A bucket with no active particle only does bookkeeping: do not yield
    // after it, so few-active passes do not cost a message per bucket.
    const bool bWork = bucketSmoothActive(currentBucket);
    smoothNextBucket();
    currentBucket++;
    sSmoothState->currentBucket++;
    if(bWork) i++;
  }

  if (currentBucket<numBuckets) {	// Queue up the next set
    thisProxy[thisIndex].nextBucketSmooth(msg);
  } else {
    smoothLocalDone();  // its PE may now help other pieces' walks
    delete msg;
  }
}

void KNearestSmoothCompute::initSmoothPrioQueue(int iBucket, State *state) 
{
  // Prime the queues
  GenericTreeNode *myNode = tp->bucketList[iBucket];
  // state is passed in to function now. 
  NearNeighborState *nstate = (NearNeighborState *)state;
  
  if(!tp->bucketSmoothActive(iBucket)) // none active at the start of the smooth
      return;
  int bucketActive = 0;
  for(int j = myNode->firstParticle; j <= myNode->lastParticle; ++j) {
      if(params->isSmoothActive(&tp->myParticles[j]))
	  bucketActive++;
      }

  if(!bucketActive) // No particles in this bucket are active.
      return;
  
  //
  // Get nearest nSmooth particles in tree order
  //
  int firstQueue = myNode->firstParticle;
  int iCount = 0;
  int lastQueue = firstQueue;
  // Find only particles of interest
  // First search from the start of the bucket to the end of this treepiece
  // N.B. We are searching for nSmooth+1 particles.
  for(lastQueue = firstQueue;
      iCount <= nSmooth && lastQueue <= tp->myNumParticles;
      lastQueue++) {
      if(TYPETest(&tp->myParticles[lastQueue], params->iType))
	  iCount++;
      }
  
  // We still don't have enough particles.  Search back to the start of the
  // treepiece
  int bEnough = 1;	// Do we have enough particles on piece to get a limit?
  if(lastQueue > tp->myNumParticles) 
      {
	  firstQueue = myNode->firstParticle;
          // N.B. We are searching for nSmooth+1 particles.
          while(iCount <= nSmooth) {
              firstQueue--;
	      if(firstQueue == 0) {
		  bEnough = 0; // Ran out of particles
		  firstQueue++;
		  break;
		  }
	      if(TYPETest(&tp->myParticles[firstQueue], params->iType))
		  iCount++;
	      }
	  }
  CkMustAssert(!(bEnough && ((lastQueue - firstQueue) <= nSmooth)), "Missing particles");
	  
  CkAssert(firstQueue > 0);
  CkAssert(lastQueue <= tp->myNumParticles+1);
  OrientedBox<double> bndSmoothAct; // bounding box for smoothActive particles
  double dKeyMaxBucket = 0.0;
  
  double dSearchMax = DBL_MAX;
  CkMustAssert(myNode->startBucket == iBucket, "bucket index");
  nstate->targets.clear(iBucket);
  
  if(!bEnough) {
#if 0
/// This optimization is specific to the "Distribute Stellar
/// Feedback".  It might not be necessary because the next
/// optimization (largest node containing enough particles) is good
/// enough and more general.
      int bStarSrc = 0;
      OrientedBox<double> bndSmoothTmp; // bounding box for smoothActive particles
      for(int j = myNode->firstParticle; j <= myNode->lastParticle; ++j) {
          GravityParticle *p = &tp->myParticles[j];
          if(params->isSmoothActive(p) && p->isStar()) {
              bStarSrc = 1;
              bndSmoothTmp.grow(p->position);
              }
          }
      // doing stars -> gas
      // Set maximum search to largest gas search plus safety margin
      if(bStarSrc && (params->iType == TYPE_GAS) && (tp->myNumSPH > 0)) {
          double dGasBallMax = 0.0;
          for(int k = firstQueue; k < lastQueue; k++) {
	      if(!TYPETest(&tp->myParticles[k], params->iType))
		  continue;
              double dGasBall = tp->myParticles[k].fBall;
              if(dGasBall > dGasBallMax)
                  dGasBallMax = dGasBall;
	      }
          if(dGasBallMax > 0.0)
              dSearchMax = pow(dGasBallMax*4.0 + (bndSmoothTmp.size()).length(), 2);
          }
#endif
      // Search for largest node containing enough particles.
      if(params->iType == TYPE_GAS) {
          GenericTreeNode *parent = tp->root;
          int which = parent->whichChild(myNode->getKey());
          GenericTreeNode *node = parent->getChildren(which);
          while(node->nSPH > nSmooth) {
              parent = node;
              which = parent->whichChild(myNode->getKey());
              node = parent->getChildren(which);
              }
          double dNodeSize = (parent->boundingBox.size()).lengthSquared();
          if(dNodeSize < dSearchMax)
              dSearchMax = dNodeSize;
          }
      }
  
  for(int j = myNode->firstParticle; j <= myNode->lastParticle; ++j) {
      if(!params->isSmoothActive(&tp->myParticles[j]))
	  continue;
      GravityParticle *p = &tp->myParticles[j];
      bndSmoothAct.grow(p->position);

      CkVec<pqSmoothNode> *Q = &nstate->Q(j);
      Q->reserve(nSmooth);
      //
      // Find maximum of nearest neighbors
      //
      double drMax2 = 0.0;
#ifdef NSMOOTHINNER
      int nInner = 0;
      CkVec<double> isort;
#endif
      for(int k = firstQueue; k < lastQueue; k++) 
	  {
	      if(!TYPETest(&tp->myParticles[k], params->iType))
		  continue;
          Vector3D<double> dr = tp->myParticles[k].position - p->position;
#ifdef NSMOOTHINNER
          if(dr.lengthSquared() <= 0.5*p->fBall) nInner++;
          isort.push_back(dr.lengthSquared());
#endif
	      if(dr.lengthSquared() > drMax2) {
		  drMax2 = dr.lengthSquared();
		  }
	      }
      CkAssert(Q->size() == 0);
      pqSmoothNode pqNew;
      if(bEnough)
	  pqNew.fKey = drMax2;
      else
	  pqNew.fKey = dSearchMax;
#ifdef NSMOOTHINNER
#error NSMOOTHINNER is not fully implemented
      if (nInner < 0.2828*nSmooth)
      {
          isort.quickSort();
          if (isort.length() > 0.3536*nSmooth)
          {
              pqNew.fKey = 2*isort[(int) (0.3536*nSmooth-1)];
          }
          else
          {
              pqNew.fKey = 2*isort[isort.length()-1];
          }
      }
#endif
      //
      // For FastGas, we have a limit on the size of the search ball.
      //
      if(params->bUseBallMax && p->isGas() && p->fBallMax() > 0.0
         && pqNew.fKey > p->fBallMax()*p->fBallMax())
          pqNew.fKey = p->fBallMax()*p->fBallMax();
      
      if(iLowhFix && pqNew.fKey < dfBall2OverSoft2*p->soft*p->soft)
          pqNew.fKey = dfBall2OverSoft2*p->soft*p->soft;

      if(pqNew.fKey > dKeyMaxBucket)
	  dKeyMaxBucket = pqNew.fKey;
      pqNew.p = NULL;
      Q->push_back(pqNew);
      std::push_heap(&((*Q)[0]) + 0, &((*Q)[0]) + 1); 
      nstate->targets.add(iBucket, j, p->position, pqNew.fKey);
      }
  myNode->centerSm = bndSmoothAct.center();
  myNode->sizeSm = .5*(bndSmoothAct.size()).length();
  myNode->fKeyMax = sqrt(dKeyMaxBucket);
  }

void TreePiece::smoothBucketComputation() {
  int currentBucket = sSmoothState->currentBucket;
  int bucketActive = 0;
  // Buckets with no active particle at the start of the smooth only count
  // down.  The others are checked again: a smooth may deactivate particles.
  if (bucketSmoothActive(currentBucket)) {
    twSmooth->init(sSmooth, this);
    GenericTreeNode *myNode = bucketList[currentBucket];
    sSmooth->init(myNode, activeRung, optSmooth);
    for(int j = myNode->firstParticle; j <= myNode->lastParticle; ++j) {
      if(sSmooth->params->isSmoothActive(&myParticles[j]))
	  bucketActive += 1;
      }
    }

  // start the tree walk from the tree built in the cache
  if (bucketActive)
    smoothWalkBucket(twSmooth, sSmoothState, currentBucket);
  sSmoothState->counterArrays[0][currentBucket]--;
} 

/// @brief Walk the tree for bucket iBucket from every chunk root and
/// periodic replica.
void TreePiece::smoothWalkBucket(TreeWalk *tw, State *state, int iBucket) {
  for(int cr = 0; cr < numChunks; cr++){
    GenericTreeNode *chunkRoot = dm->chunkRootToNode(prefetchRoots[cr]);
    if(!chunkRoot){
      continue;
      }
    tw->walk(chunkRoot, state, cr, encodeOffset(iBucket, 0,0,0), smoothAwi);
    for(int x = -nReplicas; x <= nReplicas; x++) {
      for(int y = -nReplicas; y <= nReplicas; y++) {
        for(int z = -nReplicas; z <= nReplicas; z++) {
	    if(x || y || z)
		tw->walk(chunkRoot, state, cr, encodeOffset(iBucket, x,y,z),
			 smoothAwi);
	    }
	  }
	}
      }
}

bool TreePiece::bucketSmoothActive(int iBucket) {
  return bucketNSmoothActive[iBucket] > 0;
}

void TreePiece::smoothActiveRange(int &iFirst, int &iLast) {
  iFirst = 1;
  iLast = 0;
  for(unsigned int j = 0; j < numBuckets; ++j)
    if(bucketSmoothActive(j)) {
      if(iLast < iFirst)
        iFirst = bucketList[j]->firstParticle;
      iLast = bucketList[j]->lastParticle;
    }
}

void TreePiece::smoothNextBucket() {
  int currentBucket = sSmoothState->currentBucket;
  if(currentBucket >= numBuckets)
    return;
  ((KNearestSmoothCompute *)sSmooth)->initSmoothPrioQueue(currentBucket,
							  sSmoothState);
  smoothBucketComputation();
  ((NearNeighborState *)sSmoothState)->finishBucketSmooth(currentBucket, this);
}

void NearNeighborState::finishBucketSmooth(int iBucket, TreePiece *tp) {
  GenericTreeNode *node = tp->bucketList[iBucket];

  if(counterArrays[0][iBucket] == 0) {
    if(tp->bucketSmoothActive(iBucket))
	tp->sSmooth->walkDone(this);
    if(verbosity>4)
	CkPrintf("[%d] TreePiece %d finished smooth with bucket %d\n",CkMyPe(),
		 tp->thisIndex,iBucket);
    nParticlesPending -= node->particleCount;
    if(started && nParticlesPending == 0) {
      started = false;
#ifdef CACHE_MEM_STATS
      tp->memWithCache = CmiMemoryUsage()/(1024*1024);
#endif
      tp->nNodeCacheEntries = cacheNode.ckLocalBranch()->getCache()->size();
      tp->nPartCacheEntries = cacheSmoothPart.ckLocalBranch()->getCache()->size();
      cacheSmoothPart[CkMyPe()].finishedChunk(0, 0);
#ifdef CHECK_WALK_COMPLETIONS
      CkPrintf("[%d] markWalkDone NearNeighborState\n", tp->getIndex());
#endif
      tp->markSmoothWalkDone();
      if(verbosity > 1)
	ckerr << "TreePiece " << tp->thisIndex << ": My particles are done"
	     << endl;
    }
  }
}

void TreePiece::markSmoothWalkDone() 
{
	CkCallback cb = CkCallback(CkIndex_TreePiece::finishSmoothWalk(),
				   pieces);
	// Use shadow array to avoid reduction conflict
	smoothProxy[thisIndex].ckLocal()->contribute(cb);
    }

void TreePiece::finishSmoothWalk()
{
  smoothLocalDone();
  // Furthermore, we need to wait for outstanding flushes to be
  // processed for the combiner cache.
  if(sSmooth && nCacheAccesses > 0) {
    sSmoothState->bWalkDonePending = 1;
    return;
  }

  // At this point, this piece has finished its walk, and all particle
  // requests from other processors have been flushed back through the
  // combiner.

  // Particles flagged short by this ball gather finish in their kNN pass.
  const unsigned int iSkip = sSmooth && sSmooth->params->nSmoothMinBall > 0
      ? TYPE_SMOOTHSHORT : 0;
  if(myNumParticles != 0 && !sSmooth->params->bPostTreeNoop()) {
      // Only the buckets of the flag record can hold a particle that
      // postTreeParticle() changes
      const bool bFlagged = sSmooth->params->bPostTreeFlagged()
          && bRungBounds && bNbrFlagRecord
          && bucketNbrFlagged.size() == numBuckets;
      auto postTree = [&](int iFirst, int iLast) {
          for(int i = iFirst; i <= iLast; i++) {
              if(!TYPETest(&myParticles[i], iSkip))
                  sSmooth->params->postTreeParticle(&myParticles[i]);
              }
          };
      if(!bFlagged)
          postTree(1, myNumParticles);
      else
          for(unsigned int j = 0; j < numBuckets; ++j) {
              if(!bucketNbrFlagged[j]) {
#ifdef CORR_LIST_CHECK
                  for(int i = bucketList[j]->firstParticle;
                      i <= bucketList[j]->lastParticle; ++i)
                      if(TYPETest(&myParticles[i], TYPE_NbrOfACTIVE))
                          CkAbort("CORR_LIST_CHECK: flagged particle outside the flag record (post tree)");
#endif
                  continue;
                  }
              postTree(bucketList[j]->firstParticle,
                       bucketList[j]->lastParticle);
              }
      }
#ifdef CACHE_MEM_STATS
  memPostCache = CmiMemoryUsage()/(1024*1024);
#endif
  nCacheAccesses = 0; // reset for next walk.

  if(myNumParticles != 0) {
      sSmooth->freeState(sSmoothState);
      delete sSmooth;
      delete optSmooth;
      delete twSmooth;
      sSmooth = 0;
      delete bq;
      bq = NULL;
      }
  
#ifdef CHECK_WALK_COMPLETIONS
  CkPrintf("[%d] inside finishSmoothWalk contrib callback\n", thisIndex);
#endif
  contributeSmoothDone(cbSmooth);
}

/// @brief End of a smooth pass on this piece: contribute to cb, with the
/// number of particles of type iSmoothCountType if the pass asked for it.
/// The combiner writebacks to this piece are in, so the flags are final.
void TreePiece::contributeSmoothDone(const CkCallback &cb)
{
  if(iSmoothCountType == 0) {
      smoothProxy[thisIndex].ckLocal()->contribute(cb);
      return;
      }
  int n = 0;
  auto count = [&](int iFirst, int iLast) {
      for(int i = iFirst; i <= iLast; ++i)
          if(TYPETest(&myParticles[i], iSmoothCountType))
              n++;
      };
  // The counted particles are centres of the pass: in the buckets of the
  // flag record if its centres are the flagged particles
  if(bSmoothCountFlagged && bRungBounds && bNbrFlagRecord
     && bucketNbrFlagged.size() == numBuckets) {
      for(unsigned int j = 0; j < numBuckets; ++j)
          if(bucketNbrFlagged[j])
              count(bucketList[j]->firstParticle, bucketList[j]->lastParticle);
      }
  else if(myNumParticles > 0)
      count(1, myNumParticles);
  iSmoothCountType = 0;
  smoothProxy[thisIndex].ckLocal()->contribute(sizeof(int), &n,
                                               CkReduction::sum_int, cb);
}

void KNearestSmoothCompute::walkDone(State *state) {
  GenericTreeNode *node = (GenericTreeNode *) computeEntity;
  GravityParticle *part = node->particlePointer;

  for(int i = node->firstParticle; i <= node->lastParticle; i++) {
      GravityParticle *p = &part[i-node->firstParticle];
      if(!params->isSmoothActive(p))
	  continue;
      NearNeighborState *nstate = (NearNeighborState *)state;
      CkVec<pqSmoothNode> &Q = nstate->Q(i);
      double h = sqrt(Q[0].fKey); // Ball radius
      int nCnt = Q.size();
      if(Q[0].p == NULL) { // This can happen if iLowhFix is
			      // operating
	  CkAssert(iLowhFix != 0);
	  std::pop_heap(&(Q[0]) + 0, &(Q[0]) + nCnt);
	  nCnt--;
	  }
      // The following assert() is not valid with the FastGas optimization.
      // CkAssert(nCnt >= nSmooth);
      // Limit fBall growth to help stability and inverse neighbor finding.
      if(!(iLowhFix && h*h <= dfBall2OverSoft2*p->soft*p->soft)
	 && params->bUseBallMax && p->isGas() && p->fBallMax() > 0.0
	 && h > p->fBallMax()) {
	  h = p->fBallMax();
	  // With round-off, we might be in the LowhFix regime and
	  // Q might not be in heap order.
	  std::make_heap(&(Q[0]) + 0, &(Q[0]) + nCnt);
	  while(Q[0].fKey > h*h) {
	      std::pop_heap(&(Q[0]) + 0, &(Q[0]) + nCnt);
	      nCnt--;
	      }
	  }
      p->fBall = h;
      params->fcnSmooth(p, nCnt, &(Q[0]));
      Q.clear();
      }
      // XXX jetley - the nearneighborstate allocated for this compute
      // may be deleted after this function is called. 
}

// From here down are "ReSmooth" methods.

/// @brief Allocate ReNearNeighborState
///
/// called after constructor, so tp should be set
State *ReSmoothCompute::getNewState(int nBucket){
  int iFirst, iLast;
  tp->smoothActiveRange(iFirst, iLast);
  ReNearNeighborState *state = new ReNearNeighborState(iFirst, iLast);
  state->targets.layout(tp->bucketNSmoothActive);
  // array to keep track of outstanding requests
  state->counterArrays[0] = new int [nBucket];
  state->counterArrays[1] = 0;
  for (int j = 0; j < nBucket; ++j) {
    state->counterArrays[0][j] = 1;	// so we know that the local
					// walk is not finished.
    }
  state->started = true;
  CkAssert(tp->myTreeParticles >= 0);
  state->nParticlesPending = tp->myTreeParticles;
  state->currentBucket = 0;
  state->bWalkDonePending = 0;
  return state;
}

/// Whether the reSmoothBucket walk of a bucket opens node: the bucket's
/// active particles are in the slots iBucket of t, their centre, extent and
/// largest ball are centerSm, sizeSm and fKeyMax, and offset is the walk's
/// periodic offset.
static inline int reSmoothOpen(GenericTreeNode *node,
                               const Vector3D<double> &centerSm,
                               double sizeSm, double fKeyMax,
                               const SmoothTargets &t, int iBucket,
                               const Vector3D<cosmoType> &offset,
                               bool bSymmetric)
{
    double rBucket = sizeSm + fKeyMax;
    const bool bBall = intersect(node->boundingBox, centerSm - offset,
                                 rBucket*rBucket);
    // Symmetric walk: also nodes with a particle whose ball reaches the
    // bucket (bndBoxBall bounds the balls, as in MarkSmoothCompute).
    const bool bInverse = bSymmetric
        && intersect(node->bndBoxBall, centerSm - offset, sizeSm*sizeSm);
    if(!bBall && !bInverse)
	return 0;
    return targetsOpen(t, iBucket,
                       bBall ? &node->boundingBox : nullptr,
                       bInverse ? &node->bndBoxBall : nullptr, offset);
}

/**
 * Opening criterion for the reSmoothBucket walk.
 * Return true if we must open the node.
 */
int ReSmoothCompute::openCriterion(TreePiece *ownerTP,
				  GenericTreeNode *node, ///< Node to test
				  int reqID, State *state) {
    GenericTreeNode *myNode = (GenericTreeNode *) computeEntity;
    ReNearNeighborState *nstate = (ReNearNeighborState *)state;

    return reSmoothOpen(node, myNode->centerSm, myNode->sizeSm,
                        myNode->fKeyMax, nstate->targets, myNode->startBucket,
                        ownerTP->decodeOffset(reqID),
                        params->bSymmetricWalk());
}

/**
 * Test a given particle against all the priority queues in the
 * bucket.
 */

void ReSmoothCompute::bucketCompare(TreePiece *ownerTP,
                                  GravityParticle *p,  ///< Particle to test
                                  GenericTreeNode *node, ///< bucket
                                  GravityParticle *particles, ///< local
                                                              /// particle data
                                  Vector3D<double> offset,  ///< periodic offset
                                  State *state
				  )
{
    const double dSearchEps = RESMOOTH_SEARCH_EPS;  // Slop to insure farthest neighbor is
				     // found.
    ReNearNeighborState *nstate = (ReNearNeighborState *)state;
    int nSmoothMax = params->nSmoothMax;
    Vector3D<double> rp = offset + p->position;
    // Symmetric walk: p is also a neighbour where its own ball reaches.
    const bool bSymmetric = params->bSymmetricWalk();
    const double rP2 = bSymmetric ? p->fBall*p->fBall : 0.0;

    Vector3D<double> drBucket = node->centerSm - rp;
    const double rReach = bSymmetric ? std::max(node->fKeyMax, (double)p->fBall)
                                     : node->fKeyMax;
    if(sqr(node->sizeSm + rReach)*(1.+dSearchEps) < drBucket.lengthSquared())
	return;		// particle is outside all smoothing radii

    bool bShrunk = false;
    SmoothTargets &t = nstate->targets;
    const int first = t.base[node->startBucket];
    const int end = first + t.count[node->startBucket];
    for(int kb = first; kb < end; kb += simdDoubleWidth) {
      // On SIMD lanes, the targets this particle may be a neighbour of
      const SimdDouble dx = simdLoadU(&t.x[kb]) - rp.x;
      const SimdDouble dy = simdLoadU(&t.y[kb]) - rp.y;
      const SimdDouble dz = simdLoadU(&t.z[kb]) - rp.z;
      const SimdDouble r2 = simdLoadU(&t.r2[kb]);
      const auto bNear = dx*dx + dy*dy + dz*dz
          <= vmax(r2, SimdDouble(rP2))*((1. + dSearchEps)*(1.0 + dTargetSlack));
      if(none_of(bNear))
	continue;
      for(int k = kb; k < kb + simdDoubleWidth && k < end; ++k) {
	if(!laneTest(bNear, k - kb))
	    continue;
	const int j = t.idx[k];
	if(!params->isSmoothActive(&particles[j]))
	    continue;
	CkVec<pqSmoothNode> &Q = nstate->Q(j);
	double rOld2 = (nSmoothMax > 0) ? nstate->fBall2(j)
	                                 : particles[j].fBall * particles[j].fBall;
	// The symmetric walk forms dr so that the pair's other gather gets
	// exactly -dr, also across a periodic offset.
	Vector3D<double> dr = bSymmetric
	    ? Vector3D<double>(particles[j].position - p->position) - offset
	    : Vector3D<double>(particles[j].position - rp);
	double fDist2 = dr.lengthSquared();

	if(rOld2*(1.+dSearchEps) < fDist2 && rP2*(1.+dSearchEps) < fDist2)
	    continue;

	pqSmoothNode pqNew;
	pqNew.fKey = fDist2;
	pqNew.dx = dr;
	pqNew.p = p;

	if(nSmoothMax > 0 && (int)Q.size() >= nSmoothMax) {
	    // Heap full: replace farthest if this candidate is closer
	    if(fDist2 < Q[0].fKey) {
		std::pop_heap(&Q[0], &Q[0] + nSmoothMax);
		Q.resize(Q.size() - 1);
		Q.push_back(pqNew);
		std::push_heap(&Q[0], &Q[0] + Q.size());
		nstate->fBall2(j) = Q[0].fKey;
		t.r2[k] = Q[0].fKey;
		bShrunk = true;
		}
	    } else {
	    if(Q.size() == 0)
		Q.reserve(nstate->nReserve);
	    Q.push_back(pqNew);
	    if(nSmoothMax > 0)
		std::push_heap(&Q[0], &Q[0] + Q.size());
	    }
	}
      }

    if(bShrunk) {
	double dKeyMaxBucket = 0.0;
	for(int j = node->firstParticle; j <= node->lastParticle; ++j) {
	    if(!params->isSmoothActive(&particles[j]))
		continue;
	    if(nstate->fBall2(j) > dKeyMaxBucket)
		dKeyMaxBucket = nstate->fBall2(j);
	    }
	node->fKeyMax = sqrt(dKeyMaxBucket);
	}
    }

/*
 * Process particles received from missed Cache request
 */
void ReSmoothCompute::recvdParticlesFull(GravityParticle *part,
				   int num, int chunk,int reqID, State *state,
				   TreePiece *tp, Tree::NodeKey &remoteBucket){
  SmoothProfTimer prof(SP_RECV);

  Vector3D<cosmoType> offset = tp->decodeOffset(reqID);
  int reqIDlist = decodeReqID(reqID);
  CkAssert(num > 0);
  state->counterArrays[0][reqIDlist] -= num;

  GenericTreeNode* reqnode = tp->bucketList[reqIDlist];

  for(int i=0;i<num;i++){
      if(!TYPETest(&part[i], params->iType))
	  continue;
      bucketCompare(tp, &part[i], reqnode, tp->myParticles, offset, state);
      }
  ((ReNearNeighborState *)state)->finishBucketSmooth(reqIDlist, tp);
}

void ReSmoothCompute::nodeRecvdEvent(TreePiece *owner, int chunk, State *state,
				  int reqIDlist){
  state->counterArrays[0][reqIDlist]--;
  ((ReNearNeighborState *)state)->finishBucketSmooth(reqIDlist, owner);
}

// Start tree walk and smooth calculation

void TreePiece::startReSmooth(SmoothParams* params,
				       const CkCallback& cb) {
  if (params->iNbrs == 2) {
      reSmoothSaved(params, cb);
      return;
      }
  SmoothProfTimer prof(SP_START);
  smoothLocalBegin();

  cbSmooth = cb;
  activeRung = params->activeRung;
  if(params->bRaisesRungs()) clearRungBounds();
  iSmoothKind = SMOOTH_RE;
  iSmoothCountType = params->iCountTypeAfter();
  bSmoothCountFlagged = params->bNbrFlagActive();
  const bool bBarrier = params->bSetupBarrier();

  setupSmooth();
  if (myNumParticles == 0) {
      smoothLocalDone();
      if(bBarrier)
          smoothSetupBarrier();
      else
          markSmoothWalkDone();
      return;
      }

  //for (int i=0; i<numChunks; ++i) remaining Chunk[i] = myNumParticles;

  // Create objects that are reused by all buckets
  twSmooth = new TopDownTreeWalk;
  sSmooth = new ReSmoothCompute(this, params);

  initBucketsSmooth(sSmooth);
  if (params->iNbrs == 1) {
      delete savedNbrs;
      savedNbrs = new SavedNbrLists(myNumParticles + 2, sSmooth->nActive,
                                    params->bSymmetricWalk(), bPeriodic,
                                    fPeriod);
      if(dm == NULL)
	  dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
      CmiLock(dm->lockSavedReplay);
      dm->savedReplayPieces.push_back(std::make_pair(CkMyRank(), this));
      CmiUnlock(dm->lockSavedReplay);
      }

  // creates and initializes nearneighborstate object
  sSmoothState = sSmooth->getNewState(numBuckets);
  optSmooth = new SmoothOpt;
  processReqSmoothParticles();

  activeWalks.reserve(maxAwi);
  addActiveWalk(smoothAwi, twSmooth,sSmooth,optSmooth,sSmoothState);
#ifdef CHECK_WALK_COMPLETIONS
  CkPrintf("[%d] addActiveWalk reSmooth (%d)\n", thisIndex, activeWalks.length());
#endif

  if(params->nBallQuery > 0 && !bBarrier && sSmooth->nActive > 0)
      ballQueryStart();

  if(bBarrier)
      smoothSetupBarrier();
  else if(sSmooth->nActive == 0)
      smoothIdleDone();
  else
      thisProxy[thisIndex].calculateReSmoothLocal();
}

/// ReSmooth over the neighbour lists that an earlier walk of the same,
/// unmoved particles saved (SmoothParams::iNbrs = 2): no walk, no cache.
/// With CkLoop, if fcnSmooth() may run on any PE of the process
/// (bLocalInPlace()) and nothing follows it per piece, the last piece of the
/// process to set up runs the lists of all its pieces with all its PEs
/// (savedReplayShare()); the other pieces are done once set up.
void TreePiece::reSmoothSaved(SmoothParams* params, const CkCallback& cb) {
  const bool bShare = bUseCkLoopPar && CkMyNodeSize() > 1
      && params->bLocalInPlace() && params->bPostTreeNoop()
      && params->iCountTypeAfter() == 0;
  {
  SmoothProfTimer prof(SP_WALK);

  params->tp = this;
  reSmoothSavedInit(params);
  if(!bShare) {
      reSmoothSavedRange(params, 1, myNumParticles);
      if(!params->bPostTreeNoop())
      for(unsigned int i = 1; i <= myNumParticles; ++i)
	  params->postTreeParticle(&myParticles[i]);
      }
  }
  if(bShare) {
      if(dm == NULL)
	  dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
      std::vector<std::pair<int, TreePiece *> > pieces;
      if(dm->savedReplayArrive(this, pieces))
	  savedReplayShare(params, pieces);
      }
  iSmoothCountType = params->iCountTypeAfter();
  bSmoothCountFlagged = params->bNbrFlagActive();
  delete params;
  contributeSmoothDone(cb);
}

/// The set-up of this piece for a ReSmooth over its saved lists, before
/// any of the process's lists are replayed.  Touches only this piece (any
/// PE may run it).
void TreePiece::reSmoothSavedInit(SmoothParams* params) {
  activeRung = params->activeRung;
  if(params->bRaisesRungs()) clearRungBounds();
  bBucketTypes = false;  // the pass may flag particles
  if(!params->bNbrFlagActive()) bNbrFlagRecord = false;
  if(!params->bInitInPlace())
      for(unsigned int i = 1; i <= myNumParticles; ++i) {
	  if(params->isSmoothActive(&myParticles[i]))
	      params->initSmoothParticle(&myParticles[i]);
	  else if(TYPETest(&myParticles[i], params->iType))
	      params->initTreeParticle(&myParticles[i]);
	  }
  if(myNumParticles > 0 && savedNbrs == NULL)
      CkAbort("reSmoothSaved: no saved neighbour lists");
  if(savedNbrs != NULL)
      savedNbrs->doneSaving();
  if(dm == NULL)
      dm = (DataManager*)CkLocalNodeBranch(dataManagerID);
}

/// fcnSmooth() of the active particles iFirst to iLast over their saved
/// neighbour lists.
void TreePiece::reSmoothSavedRange(SmoothParams *params, int iFirst,
                                   int iLast) {
  if(iLast >= iFirst
     && params->fcnSmoothSavedRange(this, *savedNbrs, iFirst, iLast))
      return;
  static thread_local std::vector<pqSmoothNode> nbr;  // of this PE
  for(int i = iFirst; i <= iLast; ++i) {
      GravityParticle *p = &myParticles[i];
      if(!params->isSmoothActive(p))
	  continue;
      if(params->bInitInPlace())
	  params->initSmoothParticle(p);
      savedNbrs->get(i, p, nbr);
      params->fcnSmooth(p, nbr.size(), nbr.empty() ? NULL : &nbr[0]);
      }
}

SavedNbrLists::SavedNbrLists(int nList, int nActive, int bSymmetric,
                             int bPeriodic, Vector3D<cosmoType> fPeriod)
    : bSymmetric(bSymmetric), bPeriodic(bPeriodic), fPeriod(fPeriod),
      nActive(nActive), iFirst(nList, 0), nCount(nList, 0) {}

/// The offset of code iCode, formed as TreePiece::decodeOffset() forms it
Vector3D<cosmoType> SavedNbrLists::decode(int iCode) const {
    int x = (iCode & 0x7) - 3;
    int y = ((iCode >> 3) & 0x7) - 3;
    int z = ((iCode >> 6) & 0x7) - 3;
    return Vector3D<cosmoType>(x*fPeriod.x, y*fPeriod.y, z*fPeriod.z);
}

static inline uint64_t savedNbrHash(const GravityParticle *p, int iCode) {
    return (((uint64_t)(uintptr_t)p ^ ((uint64_t)iCode << 52))
            * 0x9E3779B97F4A7C15ull) >> 20;
}

/// Index in part of neighbour p at offset iCode; adds it if it is new
uint32_t SavedNbrLists::find(GravityParticle *p, int iCode) {
    if(2*(part.size() + 1) > slot.size()) {  // at most half full
        std::vector<uint32_t> old(std::max<size_t>(1024, 2*slot.size()), 0);
        slot.swap(old);
        const uint64_t mask = slot.size() - 1;
        for(uint32_t k : old)
            if(k != 0) {
                uint64_t h = savedNbrHash(part[k - 1], offset[k - 1]) & mask;
                while(slot[h] != 0)
                    h = (h + 1) & mask;
                slot[h] = k;
                }
        }
    const uint64_t mask = slot.size() - 1;
    for(uint64_t h = savedNbrHash(p, iCode) & mask;; h = (h + 1) & mask) {
        const uint32_t k = slot[h];
        if(k == 0) {
            part.push_back(p);
            offset.push_back(iCode);
            slot[h] = part.size();
            return part.size() - 1;
            }
        if(part[k - 1] == p && offset[k - 1] == iCode)
            return k - 1;
        }
}

void SavedNbrLists::save(int i, const GravityParticle *target,
                         const pqSmoothNode *nList, int n) {
    static const bool bCheck = getenv("CHANGA_NBRCHECK") != NULL;
    // Room for the lists of all active particles, if they are about as long
    // as the first: no doubling of a full array while the pass runs
    if(!bWide && nbr16.capacity() == 0 && n > 0)
        nbr16.reserve((size_t)n*nActive + (size_t)n*nActive/8);
    iFirst[i] = pairs();
    nCount[i] = n;
    for(int k = 0; k < n; k++) {
        const pqSmoothNode &q = nList[k];
        int ix = 0, iy = 0, iz = 0;
        if(bPeriodic) {  // the offset is target - neighbour - dx, whole periods
            const Vector3D<double> d
                = Vector3D<double>(target->position - q.p->position) - q.dx;
            ix = std::max(-3, std::min(3, (int)lround(d.x/fPeriod.x)));
            iy = std::max(-3, std::min(3, (int)lround(d.y/fPeriod.y)));
            iz = std::max(-3, std::min(3, (int)lround(d.z/fPeriod.z)));
            }
        const uint32_t j = find(q.p, (ix + 3) | (iy + 3) << 3 | (iz + 3) << 6);
        if(!bWide && j > 0xffff)
            widen();
        if(bWide)
            nbr32.push_back(j);
        else
            nbr16.push_back(j);
        }
    if(bCheck) {
        std::vector<pqSmoothNode> list;
        get(i, target, list);
        for(int k = 0; k < n; k++)
            if(memcmp(&list[k].fKey, &nList[k].fKey, sizeof(double))
               || memcmp(&list[k].dx, &nList[k].dx, sizeof(Vector3D<double>))
               || list[k].p != nList[k].p)
                CkAbort("CHANGA_NBRCHECK: particle %d neighbour %d: fKey %.17g"
                        " dx %.17g %.17g %.17g saved as %.17g %.17g %.17g %.17g\n",
                        i, k, nList[k].fKey, nList[k].dx.x, nList[k].dx.y,
                        nList[k].dx.z, list[k].fKey, list[k].dx.x,
                        list[k].dx.y, list[k].dx.z);
        }
}

void SavedNbrLists::get(int i, const GravityParticle *target,
                        std::vector<pqSmoothNode> &out) const {
    const int n = nCount[i];
    out.resize(n);
    auto fill = [&](const auto *idx) {
        for(int k = 0; k < n; k++) {
            GravityParticle *p = part[idx[k]];
            const Vector3D<double> off = decode(offset[idx[k]]);
            // as ReSmoothCompute::bucketCompare() forms them
            Vector3D<double> rp = off + p->position;
            Vector3D<double> dr = bSymmetric
                ? Vector3D<double>(target->position - p->position) - off
                : Vector3D<double>(target->position - rp);
            out[k].fKey = dr.lengthSquared();
            out[k].dx = dr;
            out[k].p = p;
            }
        };
    if(bWide)
        fill(nbr32.data() + iFirst[i]);
    else
        fill(nbr16.data() + iFirst[i]);
}

/// More than 65536 distinct neighbours: the saved indices become 4 bytes
void SavedNbrLists::widen() {
    nbr32.reserve(nbr16.capacity());
    nbr32.assign(nbr16.begin(), nbr16.end());
    std::vector<uint16_t>().swap(nbr16);
    bWide = true;
}

int64_t SavedNbrLists::bytes() const {
    return nbr16.capacity()*sizeof(uint16_t) + nbr32.capacity()*sizeof(uint32_t)
        + iFirst.capacity()*sizeof(int64_t)
        + nCount.capacity()*sizeof(int)
        + part.capacity()*sizeof(GravityParticle *)
        + offset.capacity()*sizeof(uint16_t) + slot.capacity()*sizeof(uint32_t);
}

void SavedNbrLists::doneSaving() {
    std::vector<uint32_t>().swap(slot);
    nbr16.shrink_to_fit();
    nbr32.shrink_to_fit();
    part.shrink_to_fit();
    offset.shrink_to_fit();
}

struct SavedReplayData {
    SmoothParams *params;
    std::vector<SavedReplayChunk> *chunks;
    const std::vector<int> *first;  ///< first chunk of each rank
    /// if set, the chunks are whole pieces to run this on
    const std::function<void(TreePiece *)> *fPiece = nullptr;
    int iProfSlot = SP_WALK;  ///< the smooth profile's slot, -1 = none
};

/// Runs chunk c unless another PE has taken it.
static void savedReplayTake(SavedReplayChunk &c, const SavedReplayData *d)
{
    if(__atomic_load_n(&c.bTaken, __ATOMIC_RELAXED)
       || __atomic_exchange_n(&c.bTaken, 1, __ATOMIC_ACQ_REL))
        return;
    const double t0 = CkWallTimer();
    if(d->fPiece)
        (*d->fPiece)(c.tp);
    else
        c.tp->reSmoothSavedRange(d->params, c.iFirst, c.iLast);
    c.t = CkWallTimer() - t0;
}

/// A CkLoop chunk runs the chunks of its PE's pieces front to back, then
/// what is left of the other PEs' chunks, nearest rank first and from the
/// back, so that most particles stay on the PE (and in the caches) that
/// updates them.  On the helper PEs the load balancer does not count the
/// time: it goes to the pieces (savedReplayShare()).
static void savedReplayChunk(int start, int end, void *result, int pnum,
                             void *param)
{
    SavedReplayData *d = (SavedReplayData *)param;
#if CMK_LBDB_ON
    const bool bStats = LBManager::Object()->StatsOn();
    if(bStats) LBTurnInstrumentOff();
#endif
    {
    SmoothProfTimer prof(d->iProfSlot);
    std::vector<SavedReplayChunk> &c = *d->chunks;
    const std::vector<int> &first = *d->first;
    const int nRank = (int)first.size() - 1;
    const int r = CkMyRank();
    for(int k = first[r]; k < first[r + 1]; k++)
        savedReplayTake(c[k], d);
    for(int dr = 1; dr < nRank; dr++)
        for(int v : {r + dr, r - dr})
            if(v >= 0 && v < nRank)
                for(int k = first[v + 1] - 1; k >= first[v]; k--)
                    savedReplayTake(c[k], d);
    }
#if CMK_LBDB_ON
    if(bStats) LBTurnInstrumentOn();
#endif
}

/// @brief The last piece of the process to set up a ReSmooth over saved
/// lists runs the lists of all the process's pieces (in pieces, with the
/// ranks of their PEs) with all its PEs.  fcnSmooth() writes only its
/// particle, and the neighbours only atomically (bLocalInPlace()), so any PE
/// may run any particle.  The particles are cut into chunks of about equal
/// pair count (savedReplayChunk()).
void TreePiece::savedReplayShare(SmoothParams *params,
                                 std::vector<std::pair<int, TreePiece *> > &pieces) {
  std::vector<SavedReplayChunk> &chunks = dm->savedReplayChunks;
  std::vector<int> &first = dm->savedReplayFirst;
  if(chunks.empty()) {
      // First pass over these lists: the pieces of each PE in key order, in
      // chunks of about 1/32 of a PE's share of the process's pairs
      auto key = [](const TreePiece *tp) {
          return tp->myNumParticles > 0 ? tp->myParticles[1].key : KeyType(0);
          };
      std::sort(pieces.begin(), pieces.end(),
                [&key](const std::pair<int, TreePiece *> &a,
                       const std::pair<int, TreePiece *> &b) {
                    if(a.first != b.first)
                        return a.first < b.first;
                    return key(a.second) < key(b.second); });
      int64_t nPairs = 0;
      for(auto &rp : pieces)
          for(unsigned int i = 1; i <= rp.second->myNumParticles; ++i)
              nPairs += rp.second->savedNbrs->count(i);
      const int64_t nChunkPairs = std::max<int64_t>(
          nPairs/(32*CkMyNodeSize()), 1);
      first.assign(CkMyNodeSize() + 1, 0);
      for(auto &rp : pieces) {
          TreePiece *tp = rp.second;
          int64_t n = 0;
          int iFirst = 1;
          for(unsigned int i = 1; i <= tp->myNumParticles; ++i) {
              n += tp->savedNbrs->count(i);
              if(n >= nChunkPairs || i == tp->myNumParticles) {
                  chunks.push_back({tp, iFirst, (int)i, 0.0, 0});
                  first[rp.first + 1]++;
                  iFirst = i + 1;
                  n = 0;
                  }
              }
          }
      for(int r = 0; r < CkMyNodeSize(); r++)
          first[r + 1] += first[r];
      }
  for(SavedReplayChunk &c : chunks)
      c.bTaken = 0;
  SavedReplayData d;
  d.params = params;
  d.chunks = &chunks;
  d.first = &first;
  const int nHelp = std::min(CkMyNodeSize(), 64);
#if CMK_LBDB_ON
  // Each piece's load gets the time of its chunks (divBCleanStep()), as if
  // it had run them itself
  const bool bStats = LBManager::Object()->StatsOn();
  if(bStats) LBTurnInstrumentOff();
#endif
  CkLoop_Parallelize(savedReplayChunk, 1, &d, nHelp, 0, nHelp - 1);
#if CMK_LBDB_ON
  if(bStats) {
      LBTurnInstrumentOn();
      for(const SavedReplayChunk &c : chunks)
          c.tp->dSavedReplayLoad += c.t;
      }
#endif
}

/// f(tp) for each piece of this process in pieces (with their PEs' ranks),
/// spread over the PEs with CkLoop: each PE takes its own pieces first,
/// then helps the others (with one PE, in turn).  The time of each goes to
/// the piece's load, and to the smooth profile's walk if bSmoothProf.
void TreePiece::forPiecesNode(std::vector<std::pair<int, TreePiece *> > &pieces,
                              const std::function<void(TreePiece *)> &f,
                              bool bSmoothProf) {
  const int iProfSlot = bSmoothProf ? SP_WALK : -1;
  if(!(bUseCkLoopPar && CkMyNodeSize() > 1)) {
      SmoothProfTimer prof(iProfSlot);
      for(auto &rp : pieces) {
          double t0 = CkWallTimer();
          f(rp.second);
          rp.second->dSavedReplayLoad += CkWallTimer() - t0;
          }
      return;
      }
  std::vector<SavedReplayChunk> c(pieces.size());
  std::vector<int> first(CkMyNodeSize() + 1, 0);
  for(auto &rp : pieces)
      first[rp.first + 1]++;
  for(int r = 0; r < CkMyNodeSize(); r++)
      first[r + 1] += first[r];
  std::vector<int> next(first.begin(), first.end() - 1);
  for(auto &rp : pieces)
      c[next[rp.first]++] = {rp.second, 0, 0, 0.0, 0};
  SavedReplayData d;
  d.params = NULL;
  d.chunks = &c;
  d.first = &first;
  d.fPiece = &f;
  d.iProfSlot = iProfSlot;
  const int nHelp = std::min(CkMyNodeSize(), 64);
  CkLoop_Parallelize(savedReplayChunk, 1, &d, nHelp, 0, nHelp - 1);
  for(const SavedReplayChunk &k : c)
      k.tp->dSavedReplayLoad += k.t;
}

/// A ReSmooth over the saved lists of all the pieces of this process
/// (those that saved lists, with their PEs' ranks) in one entry: the
/// set-up of every piece, then the lists, both spread over the PEs with
/// CkLoop (with one PE, in turn).  Saves the per-piece entries and
/// contributions of reSmoothSaved().  Requires what savedReplayShare()
/// requires of the pass.
void TreePiece::reSmoothSavedNode(SmoothParams* params,
                                  std::vector<std::pair<int, TreePiece *> > &pieces) {
  if(pieces.empty())
      return;
  // the set-up of each piece first (their particles then are in its PE's
  // cache for its own chunks of the replay)
  forPiecesNode(pieces, [params](TreePiece *tp) {
      tp->reSmoothSavedInit(params);
      }, true);
  if(bUseCkLoopPar && CkMyNodeSize() > 1) {
      pieces[0].second->savedReplayShare(params, pieces);
      return;
      }
  SmoothProfTimer prof(SP_WALK);
  for(auto &rp : pieces) {
      TreePiece *tp = rp.second;
      double t0 = CkWallTimer();
      tp->reSmoothSavedRange(params, 1, tp->myNumParticles);
      tp->dSavedReplayLoad += CkWallTimer() - t0;  // as savedReplayShare()
      }
}

#ifdef MHD
void DataManager::reSmoothSavedNode(CkPointer<SmoothParams> p,
                                    const CkCallback& cb) {
  SmoothParams *params = p;
  std::vector<std::pair<int, TreePiece *> > pieces = savedReplayPieces;
  TreePiece::reSmoothSavedNode(params, pieces);
  delete params;
  contribute(cb);
}
#endif

// Start the smoothing

void TreePiece::calculateReSmoothLocal() {
    dummyMsg *msg = new (8*sizeof(int)) dummyMsg;
    // Give smooths higher priority than gravity
    *((int *)CkPriorityPtr(msg)) = smoothWalkPriority(sSmooth->params);
    CkSetQueueing(msg,CK_QUEUEING_IFIFO);
    // msg->val=0;
    thisProxy[thisIndex].nextBucketReSmooth(msg);
    }

//
// Do the next set of buckets
//
void TreePiece::nextBucketReSmooth(dummyMsg *msg){
  SmoothProfTimer prof(SP_WALK);
  if(smoothShareBatch(SMOOTH_RE)) {
    if(sSmoothState->currentBucket < numBuckets)
      thisProxy[thisIndex].nextBucketReSmooth(msg);
    else {
      smoothLocalDone();
      delete msg;
      }
    return;
    }
  unsigned int i=0;
  int currentBucket = sSmoothState->currentBucket;
  
  while(i<_yieldPeriod && currentBucket<numBuckets){
    // A bucket with no active particle only does bookkeeping: do not yield
    // after it, so few-active passes do not cost a message per bucket.
    const bool bWork = bucketSmoothActive(currentBucket);
    reSmoothNextBucket();
    currentBucket++;
    sSmoothState->currentBucket++;
    if(bWork) i++;
  }

  if (currentBucket<numBuckets) {	// Queue up the next set
    thisProxy[thisIndex].nextBucketReSmooth(msg);
  } else {
    smoothLocalDone();  // its PE may now help other pieces' walks
    delete msg;
  }
}

void TreePiece::reSmoothNextBucket() {
  int currentBucket = sSmoothState->currentBucket;
  if(currentBucket >= numBuckets)
      return;

  reSmoothBucketSetup(currentBucket);
  smoothBucketComputation();
  ((ReNearNeighborState *)sSmoothState)->finishBucketSmooth(currentBucket, this);
}

/// @brief Set the search quantities of bucket iBucket for a ReSmooth walk.
void TreePiece::reSmoothBucketSetup(int iBucket) {
  GenericTreeNode *myNode = bucketList[iBucket];
  OrientedBox<double> bndSmoothAct; // bounding box for smoothActive particles
  double dKeyMaxBucket = 0.0;
  int bucketActive = 0;
  ReNearNeighborState *nstate = (ReNearNeighborState *)sSmoothState;
  ReNearNeighborState *nstateInit = (sSmooth->params->nSmoothMax > 0)
      ? nstate : nullptr;
  CkMustAssert(myNode->startBucket == iBucket, "bucket index");
  nstate->targets.clear(iBucket);
  if(bucketSmoothActive(iBucket))
  for(int j = myNode->firstParticle; j <= myNode->lastParticle; ++j) {
      if(!sSmooth->params->isSmoothActive(&myParticles[j]))
        continue;
      bucketActive++;
      bndSmoothAct.grow(myParticles[j].position);
      if(myParticles[j].fBall > dKeyMaxBucket)
	  dKeyMaxBucket = myParticles[j].fBall;
      if(nstateInit)
          nstateInit->fBall2(j) = myParticles[j].fBall * myParticles[j].fBall;
      nstate->targets.add(iBucket, j, myParticles[j].position,
                          myParticles[j].fBall * myParticles[j].fBall);
      }
  if (bucketActive != 0) {
    myNode->centerSm = bndSmoothAct.center();
    myNode->sizeSm = .5*(bndSmoothAct.size()).length();
    myNode->fKeyMax = dKeyMaxBucket;
  }
}

struct DeferredSmoothData {
    SmoothParams *params;
    GravityParticle *particles;
    ReNearNeighborState *nstate;
    const int *iPart;
};

static void deferredSmoothChunk(int start, int end, void *result, int pnum,
                                void *param)
{
    DeferredSmoothData *d = (DeferredSmoothData *)param;
    double tStart = CkWallTimer();
    for(int j = start; j <= end; j++) {
        const int i = d->iPart[j];
        CkVec<pqSmoothNode> &Q = d->nstate->Q(i);
        const int nCnt = Q.size();
        d->params->fcnSmooth(&d->particles[i], nCnt, nCnt > 0 ? &Q[0] : NULL);
        }
    *(double *)result = CkWallTimer() - tStart;
}

/// @brief fcnSmooth() of the particles deferred by walkDone(), shared among
/// the idle PEs of the process: the cache copies of the neighbours stay
/// valid until finishedChunk().
void ReNearNeighborState::smoothDeferred(TreePiece *tp) {
  SmoothParams *params = tp->sSmooth->params;
  // Two chunks per PE (the CkLoop library takes at most 64), at least four
  // particles each
  const int nChunk = std::min(std::min(2*CkMyNodeSize(), 64),
                              (int)iDeferred.size()/4);
  DeferredSmoothData d = {params, tp->myParticles, this, iDeferred.data()};
  if(bUseCkLoopPar && nChunk >= 2 && tp->otherIdlePesAvail()) {
      // The load balancer gets the CPU time of all chunks
      double timeBefore = tp->getObjTime();
      double timeLoop;
      LBTurnInstrumentOff();
      CkLoop_Parallelize(deferredSmoothChunk, 1, &d, nChunk, 0,
                         (int)iDeferred.size() - 1, 1, &timeLoop,
                         CKLOOP_DOUBLE_SUM);
      tp->setObjTime(timeBefore + timeLoop);
      LBTurnInstrumentOn();
      }
  else {
      double t;
      deferredSmoothChunk(0, (int)iDeferred.size() - 1, &t, 1, &d);
      }
  for(int i : iDeferred)
      Q(i).clear();
  iDeferred.clear();
}

void ReNearNeighborState::finishBucketSmooth(int iBucket, TreePiece *tp) {
  GenericTreeNode *node = tp->bucketList[iBucket];

  if(counterArrays[0][iBucket] == 0) {
      if(tp->ballQueryCheck(iBucket))
	return;  // not finished: walked again
      if(tp->bucketSmoothActive(iBucket))
	tp->sSmooth->walkDone(this);
    nParticlesPending -= node->particleCount;
  if(verbosity>4)
	CkPrintf("[%d] TreePiece %d finished resmooth with bucket %d, %d Pending\n",CkMyPe(),
		 tp->thisIndex,iBucket,nParticlesPending);
    if(started && nParticlesPending == 0) {
      started = false;
      if(!iDeferred.empty())
	  smoothDeferred(tp);
#ifdef CACHE_MEM_STATS
      tp->memWithCache = CmiMemoryUsage()/(1024*1024);
#endif
      cacheSmoothPart[CkMyPe()].finishedChunk(0, 0);
#ifdef CHECK_WALK_COMPLETIONS
      CkPrintf("[%d] markWalkDone ReNearNeighborState\n", tp->getIndex());
#endif
      if(!tp->ballQueryWriteback())
	  tp->markSmoothWalkDone();
      if(verbosity > 1)
	ckerr << "TreePiece " << tp->thisIndex << ": My particles are done"
	     << endl;
    }
  }
}

/// @brief execute SmoothParams::fcnSmooth() for all particles in the bucket.
void ReSmoothCompute::walkDone(State *state) {
  GenericTreeNode *node = (GenericTreeNode *) computeEntity;
  GravityParticle *part = node->particlePointer;
  ReNearNeighborState *nstate = (ReNearNeighborState *)state;
  int nSmoothMax = params->nSmoothMax;

  for(int i = node->firstParticle; i <= node->lastParticle; i++) {
      GravityParticle *p = &part[i-node->firstParticle];
      if(!params->isSmoothActive(p))
	  continue;
      CkVec<pqSmoothNode> &Q = nstate->Q(i);
      if((int)Q.size() < params->nSmoothMinBall) {
	  TYPESetAtomic(p, TYPE_SMOOTHSHORT);  // smoothed by the kNN pass
	  Q.clear();
	  continue;
	  }
      if(params->bDeferSmooth()) {
	  nstate->iDeferred.push_back(i);  // list kept until the walk ends
	  continue;
	  }
      int nCnt = Q.size();
      pqSmoothNode *NN = (nCnt > 0) ? &Q[0] : NULL;
      if(nSmoothMax > 0)
	  p->fBall = sqrt(nstate->fBall2(i));
      if(params->iNbrs == 1)
	  tp->savedNbrs->save(i, p, NN, nCnt);
      params->fcnSmooth(p, nCnt, NN);
      Q.clear();
      if(nCnt > 0)
	  nstate->nReserve = (nSmoothMax > 0) ? nCnt : nCnt + nCnt/8;
      }
}

// called after constructor, so tp should be set
State *MarkSmoothCompute::getNewState(int nBucket){
  MarkNeighborState *state = new MarkNeighborState(tp->myNumParticles+2);
  state->counterArrays[0] = new int [nBucket];
  state->counterArrays[1] = 0;
  for (int j = 0; j < nBucket; ++j) {
    state->counterArrays[0][j] = 1;	// so we know that the local
					// walk is not finished.
    }
  state->started = true;
  CkAssert(tp->myTreeParticles >= 0);
  state->nParticlesPending = tp->myTreeParticles;
  state->currentBucket = 0;
  state->bWalkDonePending = 0;
  return state;
}

/*
 * Opening criterion for the MarkSmoothBucket walk.
 * Return true if we must open the node.
 */
int MarkSmoothCompute::openCriterion(TreePiece *ownerTP, 
				  GenericTreeNode *node, // Node to test
				  int reqID, State *state) {
    GenericTreeNode *myNode = (GenericTreeNode *) computeEntity; // my bucket
    GravityParticle *particles = ownerTP->getParticles();
    Vector3D<cosmoType> offset = ownerTP->decodeOffset(reqID);
    
    for(int j = myNode->firstParticle; j <= myNode->lastParticle; ++j) {
	if(!params->isSmoothActive(&particles[j]))
	    continue;
	Vector3D<double> p(particles[j].position - offset);
	if(Space::contains(node->bndBoxBall, p)) {
	   return 1;
	   }
	const double rg = params->markGatherBall(&particles[j]);
	if(rg > 0.0 && Space::intersect(node->boundingBox, p, rg*rg))
	    return 1;
	}
    return 0;
}

/**
 * Test a given particle against all the priority queues in the
 * bucket.  Note that this is where the work is actually done for a
 * MarkSmooth.
 */
void MarkSmoothCompute::bucketCompare(TreePiece *ownerTP,
				  GravityParticle *p,  // Particle to test
				  GenericTreeNode *node, ///< (local) bucket
				  GravityParticle *particles, ///< local
							      /// particle data
				  Vector3D<double> offset,
                                  State *state
				  ) 
{
    Vector3D<double> rp = offset + p->position;
    for(int j = node->firstParticle; j <= node->lastParticle; ++j) {
	if(!params->isSmoothActive(&particles[j]))
	    continue;
	double rOld = p->fBallMax(); // Ball radius
	Vector3D<double> dr = particles[j].position - rp;
	const double rg = params->markGatherBall(&particles[j]);
	
	if(rOld*rOld >= dr.lengthSquared()  // Mark as Neighbor
	   || dr.lengthSquared() < rg*rg) {  // or inside the active's ball
	    TYPESetAtomic(p, TYPE_NbrOfACTIVE);
	    }
	}
    }

/*
 * Process particles received from missed Cache request
 */
void MarkSmoothCompute::recvdParticlesFull(GravityParticle *part,
				   int num, int chunk,int reqID, State *state,
				   TreePiece *tp, Tree::NodeKey &remoteBucket){

  Vector3D<cosmoType> offset = tp->decodeOffset(reqID);
  int reqIDlist = decodeReqID(reqID);
  CkAssert(num > 0);
  state->counterArrays[0][reqIDlist] -= num;

  GenericTreeNode* reqnode = tp->bucketList[reqIDlist];

  for(int i=0;i<num;i++){
      if(!TYPETest(&part[i], params->iType))
	  continue;
      bucketCompare(tp, &part[i], reqnode, tp->myParticles, offset, state);
      }
  ((MarkNeighborState *)state)->finishBucketSmooth(reqIDlist, tp);
}

void MarkSmoothCompute::nodeRecvdEvent(TreePiece *owner, int chunk,
				      State *state, int reqIDlist){
  state->counterArrays[0][reqIDlist]--;
  ((MarkNeighborState *)state)->finishBucketSmooth(reqIDlist, owner);
}

// Start marksmooth walk

void TreePiece::startMarkSmooth(SmoothParams* params,
				       const CkCallback& cb) {

  smoothLocalBegin();
  cbSmooth = cb;
  activeRung = params->activeRung;
  if(params->bRaisesRungs()) clearRungBounds();
  iSmoothKind = SMOOTH_MARK;

  setupSmooth();
  if (myNumParticles == 0) {
      smoothLocalDone();
      markSmoothWalkDone();
      return;
      }

  //for (int i=0; i<numChunks; ++i) remaining Chunk[i] = myNumParticles;

  // Create objects that are reused by all buckets
  twSmooth = new TopDownTreeWalk;
  sSmooth = new MarkSmoothCompute(this, params);

  initBucketsSmooth(sSmooth);

  // creates and initializes nearneighborstate object
  sSmoothState = sSmooth->getNewState(numBuckets);
  optSmooth = new SmoothOpt;
  processReqSmoothParticles();

  addActiveWalk(smoothAwi, twSmooth,sSmooth,optSmooth,sSmoothState);
#ifdef CHECK_WALK_COMPLETIONS
  CkPrintf("[%d] addActiveWalk reSmooth (%d)\n", thisIndex, activeWalks.length());
#endif

  if(sSmooth->nActive == 0)
      smoothIdleDone();
  else
      thisProxy[thisIndex].calculateMarkSmoothLocal();
}

// Start the smoothing

void TreePiece::calculateMarkSmoothLocal() {
    dummyMsg *msg = new (8*sizeof(int)) dummyMsg;
    // Give smooths higher priority than gravity
    *((int *)CkPriorityPtr(msg)) = smoothWalkPriority(sSmooth->params);
    CkSetQueueing(msg,CK_QUEUEING_IFIFO);
    // msg->val=0;
    thisProxy[thisIndex].nextBucketMarkSmooth(msg);
    }

//
// Do the next set of buckets
//
void TreePiece::nextBucketMarkSmooth(dummyMsg *msg){
  if(smoothShareBatch(SMOOTH_MARK)) {
    if(sSmoothState->currentBucket < numBuckets)
      thisProxy[thisIndex].nextBucketMarkSmooth(msg);
    else {
      smoothLocalDone();
      delete msg;
      }
    return;
    }
  unsigned int i=0;
  int currentBucket = sSmoothState->currentBucket;
  
  while(i<_yieldPeriod && currentBucket<numBuckets){
    // A bucket with no active particle only does bookkeeping: do not yield
    // after it, so few-active passes do not cost a message per bucket.
    const bool bWork = bucketSmoothActive(currentBucket);
    markSmoothNextBucket();
    currentBucket++;
    sSmoothState->currentBucket++;
    if(bWork) i++;
  }

  if (currentBucket<numBuckets) {	// Queue up the next set
    thisProxy[thisIndex].nextBucketMarkSmooth(msg);
  } else {
    smoothLocalDone();  // its PE may now help other pieces' walks
    delete msg;
  }
}

void TreePiece::markSmoothNextBucket() {
  int currentBucket = sSmoothState->currentBucket;
  if(currentBucket >= numBuckets)
    return;
  smoothBucketComputation();
  ((MarkNeighborState *)sSmoothState)->finishBucketSmooth(currentBucket, this);
}

void MarkNeighborState::finishBucketSmooth(int iBucket, TreePiece *tp) {
  GenericTreeNode *node = tp->bucketList[iBucket];

  if(counterArrays[0][iBucket] == 0) {
      if(tp->bucketSmoothActive(iBucket))
	tp->sSmooth->walkDone(this);
  if(verbosity>4)
	CkPrintf("[%d] TreePiece %d finished smooth with bucket %d\n",CkMyPe(),
		 tp->thisIndex,iBucket);
    nParticlesPending -= node->particleCount;
    if(started && nParticlesPending == 0) {
      started = false;
#ifdef CACHE_MEM_STATS
      tp->memWithCache = CmiMemoryUsage()/(1024*1024);
#endif
      cacheSmoothPart[CkMyPe()].finishedChunk(0, 0);
#ifdef CHECK_WALK_COMPLETIONS
      CkPrintf("[%d] markWalkDone ReNearNeighborState\n", tp->getIndex());
#endif
      tp->markSmoothWalkDone();
      if(verbosity>1)
	CkPrintf("[%d] TreePiece %d finished smooth with bucket %d\n",CkMyPe(),
		 tp->thisIndex,iBucket);
      if(verbosity > 1)
	ckerr << "TreePiece " << tp->thisIndex << ": My particles are done"
	     << endl;
    }
  }
}

void MarkSmoothCompute::walkDone(State *state) {
    // Nothing to do
}

/// @brief Positions and balls of the active gas, per bucket with any: the
/// count, then x, y, z, fBall of each.  Concatenated over all pieces for
/// markActivesLocal().  With nSmoothGrown > 0 (CORR_NO_DENSITY_PASS), only
/// the actives whose ball is larger than the partition ball for that
/// nSmooth (corrStartSph()): the balls that a nSmoothMin fallback grew.
void TreePiece::gatherMarkActives(int activeRung, int nSmoothGrown,
                                  const CkCallback& cb)
{
    std::vector<double> buf;
    // A piece without particles has no valid buckets.
    for(int k = 0; myNumParticles > 0 && k < numBuckets; ++k) {
        GenericTreeNode *node = bucketList[k];
        if(!(node->iParticleTypes & TYPE_GAS))
            continue;
        if(bRungBounds && node->rungs < activeRung)
            continue;  // no particle on an active rung
        GravityParticle *part = node->particlePointer;
        const size_t iCount = buf.size();
        buf.push_back(0.0);
        int n = 0;
        for(int j = node->firstParticle; j <= node->lastParticle; ++j) {
            GravityParticle *p = &part[j - node->firstParticle];
            if(p->rung < activeRung || !TYPETest(p, TYPE_GAS))
                continue;
#ifdef CORR_NO_DENSITY_PASS
            // The margin ignores rounding differences in the recomputation
            if(nSmoothGrown > 0
               && !(p->fBall > (1.0 + 1e-12)*corrPartitionBall(p->mass,
                                         p->fDensity, nSmoothGrown)))
                continue;
#endif
            buf.push_back(p->position.x);
            buf.push_back(p->position.y);
            buf.push_back(p->position.z);
            buf.push_back(p->fBall);
            n++;
            }
        if(n == 0)
            buf.pop_back();
        else
            buf[iCount] = n;
        }
    smoothProxy[thisIndex].ckLocal()->contribute(buf.size()*sizeof(double),
                                                 buf.data(),
                                                 CkReduction::concat, cb);
}

/// Stride of an active in the gathered data: x, y, z, fBall
static const int MARK_STRIDE = 4;

/// Is any of the n positions x, shifted by -offset, inside box?
static bool anyActiveInBox(const OrientedBox<double> &box, const double *x,
                           int n, const Vector3D<cosmoType> &offset)
{
    for(int a = 0; a < n; ++a) {
        const double *xp = &x[MARK_STRIDE*a];
        Vector3D<cosmoType> xa(xp[0], xp[1], xp[2]);
        Vector3D<double> p(xa - offset);
        if(Space::contains(box, p))
            return true;
        }
    return false;
}

/// Does the ball of any of the n actives x, shifted by -offset, reach box?
/// Conservative in the rounding: the actives pass flags the neighbours
/// strictly inside the ball.
static bool anyBallMeetsBox(const OrientedBox<cosmoType> &box,
                            const double *x, int n,
                            const Vector3D<cosmoType> &offset)
{
    for(int a = 0; a < n; ++a) {
        const double *xp = &x[MARK_STRIDE*a];
        Vector3D<cosmoType> xa(xp[0], xp[1], xp[2]);
        Vector3D<double> c(xa - offset);
        const double lo[3] = {box.lesser_corner.x, box.lesser_corner.y,
                              box.lesser_corner.z};
        const double hi[3] = {box.greater_corner.x, box.greater_corner.y,
                              box.greater_corner.z};
        const double cc[3] = {c.x, c.y, c.z};
        double d2 = 0.0;
        for(int k = 0; k < 3; ++k) {
            const double d = cc[k] < lo[k] ? lo[k] - cc[k]
                : (cc[k] > hi[k] ? cc[k] - hi[k] : 0.0);
            d2 += d*d;
            }
        const double r = xp[3]*(1.0 + 1e-6);
        if(d2 <= r*r)
            return true;
        }
    return false;
}

/// The active buckets of one markActivesLocal() broadcast (generation
/// iGen), indexed once per PE: a uniform grid over their bounding boxes.
struct MarkGroupIndex {
    int iGen = -1;
    std::vector<int> first;                 ///< offset of each group in data
    std::vector<int> cellStart, cellGroup;  ///< groups of each cell
    /// Per group: the lesser and greater corner (x, y, z each) of its
    /// points grown by their balls
    std::vector<double> gbox;
    double lo[3], hi[3], dx[3];
    int nc = 0;
    std::vector<int> stamp;
    int iStamp = 0;

    int cell(double x, int k) const {
        int c = (int)floor((x - lo[k])/dx[k]);
        return c < 0 ? 0 : (c >= nc ? nc - 1 : c);
    }
    void build(int gen, const double *data, int n) {
        iGen = gen;
        first.clear();
        gbox.clear();
        for(int k = 0; k < 3; ++k) {
            lo[k] = HUGE_VAL;
            hi[k] = -HUGE_VAL;
            }
        for(int i = 0; i < n; ) {
            const int nb = (int)data[i];
            first.push_back(i);
            double b[6] = {HUGE_VAL, HUGE_VAL, HUGE_VAL,
                           -HUGE_VAL, -HUGE_VAL, -HUGE_VAL};
            // Points grown by their balls: the queries look for points
            // inside a box and for balls that reach one
            for(int a = 0; a < nb; ++a) {
                const double *xp = &data[i + 1 + MARK_STRIDE*a];
                const double r = xp[3]*(1.0 + 1e-6);
                for(int k = 0; k < 3; ++k) {
                    b[k] = std::min(b[k], xp[k] - r);
                    b[3 + k] = std::max(b[3 + k], xp[k] + r);
                    }
                }
            for(int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], b[k]);
                hi[k] = std::max(hi[k], b[3 + k]);
                }
            gbox.insert(gbox.end(), b, b + 6);
            i += 1 + MARK_STRIDE*nb;
            }
        const int ng = first.size();
        nc = std::max(1, std::min(64, (int)cbrt(ng/2.0)));
        for(int k = 0; k < 3; ++k) {
            dx[k] = (hi[k] - lo[k])/nc;
            if(!(dx[k] > 0.0)) dx[k] = 1.0;
            }
        cellStart.assign(nc*nc*nc + 1, 0);
        for(int pass = 0; pass < 2; ++pass) {
            std::vector<int> fill;
            if(pass == 1) {
                for(int c = 0; c < nc*nc*nc; ++c)
                    cellStart[c + 1] += cellStart[c];
                cellGroup.resize(cellStart[nc*nc*nc]);
                fill.assign(cellStart.begin(), cellStart.end() - 1);
                }
            for(int g = 0; g < ng; ++g) {
                const double *b = &gbox[6*g];
                for(int ix = cell(b[0], 0); ix <= cell(b[3], 0); ++ix)
                for(int iy = cell(b[1], 1); iy <= cell(b[4], 1); ++iy)
                for(int iz = cell(b[2], 2); iz <= cell(b[5], 2); ++iz) {
                    const int c = (ix*nc + iy)*nc + iz;
                    if(pass == 0) cellStart[c + 1]++;
                    else cellGroup[fill[c]++] = g;
                    }
                }
            }
        stamp.assign(ng, 0);
        iStamp = 0;
    }
    /// Calls f(g) once for every group that may have a point in box.
    template <class F> void query(const OrientedBox<double> &box, F f) {
        const double bl[3] = {box.lesser_corner.x, box.lesser_corner.y,
                              box.lesser_corner.z};
        const double bh[3] = {box.greater_corner.x, box.greater_corner.y,
                              box.greater_corner.z};
        for(int k = 0; k < 3; ++k)
            if(bh[k] < lo[k] || bl[k] > hi[k])
                return;
        ++iStamp;
        for(int ix = cell(bl[0], 0); ix <= cell(bh[0], 0); ++ix)
        for(int iy = cell(bl[1], 1); iy <= cell(bh[1], 1); ++iy)
        for(int iz = cell(bl[2], 2); iz <= cell(bh[2], 2); ++iz) {
            const int c = (ix*nc + iy)*nc + iz;
            for(int q = cellStart[c]; q < cellStart[c + 1]; ++q) {
                const int g = cellGroup[q];
                if(stamp[g] != iStamp) {
                    stamp[g] = iStamp;
                    f(g);
                    }
                }
            }
    }
};
static thread_local MarkGroupIndex markIndex;

/// @brief Mark the gas particles of this piece that have an active
/// particle inside their ball, from the active positions of every bucket
/// (gatherMarkActives()).  The same marks as the MarkSmooth walk: for an
/// active bucket and a periodic replica, that walk reaches a bucket when
/// the bucket's bndBoxBall (and so every ancestor's) contains one of its
/// actives, and then marks the particles whose fBallMax reaches any of
/// them.  With bGather, also the gas inside the ball of an active (the
/// marks of a density pass over the actives, which then is not needed).
/// bGather 2 marks only the gas inside the balls, which is not marked yet,
/// also as TYPE_NEWNBR, and sums the count of these.
void TreePiece::markActivesLocal(int iGen, int bGather, int n, double *data,
                                 const CkCallback& cb)
{
    if(markIndex.iGen != iGen)
        markIndex.build(iGen, data, n);
    const unsigned int iMark = bGather == 2
        ? TYPE_NbrOfACTIVE | TYPE_NEWNBR : TYPE_NbrOfACTIVE;
    int nNew = 0;
    if(bGather != 2)  // bGather 2 leaves the record alone
        bucketGeoFlagged.assign(numBuckets, 0);
    OrientedBox<double> boxPiece;   // bounds the balls of the piece's gas
    OrientedBox<double> boxGas;     // bounds the piece's gas buckets
    for(int k = 0; myNumParticles > 0 && k < numBuckets; ++k)
        if(bucketList[k]->iParticleTypes & TYPE_GAS) {
            boxPiece.grow(bucketList[k]->bndBoxBall);
            boxGas.grow(bucketList[k]->boundingBox);
            }
    for(int ix = -nReplicas; ix <= nReplicas && myNumParticles > 0; ix++)
    for(int iy = -nReplicas; iy <= nReplicas; iy++)
    for(int iz = -nReplicas; iz <= nReplicas; iz++) {
        Vector3D<cosmoType> offset(ix*fPeriod.x, iy*fPeriod.y, iz*fPeriod.z);
        // The groups with a point x where x - offset may be in boxPiece,
        // with a margin for the rounding of the shift.
        OrientedBox<double> boxQuery(boxPiece);
        if(ix || iy || iz) {
            const Vector3D<double> d(offset);
            const double m = 1e-9*(fabs(d.x) + fabs(d.y) + fabs(d.z));
            boxQuery.lesser_corner += d - Vector3D<double>(m, m, m);
            boxQuery.greater_corner += d + Vector3D<double>(m, m, m);
            }
        markIndex.query(boxQuery, [&](int g) {
            const int nb = (int)data[markIndex.first[g]];
            const double *x = &data[markIndex.first[g] + 1];
            // The buckets that the balls of the actives reach: the actives
            // pass flagged its neighbours there.  Only the buckets that
            // meet the group's box of balls (shifted by -offset; its 1e-6
            // growth of the balls covers the rounding of the shift) need
            // the test of each ball.
            const double *gb = &markIndex.gbox[6*g];
            const Vector3D<double> od(offset);
            const double glo[3] = {gb[0] - od.x, gb[1] - od.y, gb[2] - od.z};
            const double ghi[3] = {gb[3] - od.x, gb[4] - od.y, gb[5] - od.z};
            auto meets = [&](const auto &bx) {
                return !(bx.greater_corner.x < glo[0] || bx.lesser_corner.x > ghi[0]
                         || bx.greater_corner.y < glo[1] || bx.lesser_corner.y > ghi[1]
                         || bx.greater_corner.z < glo[2] || bx.lesser_corner.z > ghi[2]);
                };
            const Vector3D<double> offsetd(offset);
            if(meets(boxGas))
                for(int k = 0; k < numBuckets; ++k) {
                    GenericTreeNode *node = bucketList[k];
                    if(!(node->iParticleTypes & TYPE_GAS)
                       || (!bGather && bucketGeoFlagged[k])
                       || !meets(node->boundingBox)
                       || !anyBallMeetsBox(node->boundingBox, x, nb, offset))
                        continue;
                    if(bGather != 2)
                        bucketGeoFlagged[k] = 1;
                    if(!bGather)
                        continue;
                    // The gas strictly inside an active's ball, as the
                    // density pass's kernel range (r < 2h = fBall)
                    GravityParticle *part = node->particlePointer;
                    for(int j = node->firstParticle; j <= node->lastParticle;
                        ++j) {
                        GravityParticle *p = &part[j - node->firstParticle];
                        if(!TYPETest(p, TYPE_GAS)
                           || TYPETest(p, TYPE_NbrOfACTIVE))
                            continue;
                        Vector3D<double> rp = offsetd + p->position;
                        for(int a = 0; a < nb; ++a) {
                            const double *xp = &x[MARK_STRIDE*a];
                            Vector3D<cosmoType> xa(xp[0], xp[1], xp[2]);
                            Vector3D<double> dr = xa - rp;
                            if(dr.lengthSquared() < xp[3]*xp[3]) {
                                TYPESetAtomic(p, iMark);
                                nNew++;
                                break;
                                }
                            }
                        }
                    }
            if(bGather == 2 || !anyActiveInBox(boxPiece, x, nb, offset))
                return;
            for(int k = 0; k < numBuckets; ++k) {
                GenericTreeNode *node = bucketList[k];
                if(!(node->iParticleTypes & TYPE_GAS)
                   || !anyActiveInBox(node->bndBoxBall, x, nb, offset))
                    continue;
                GravityParticle *part = node->particlePointer;
                for(int j = node->firstParticle; j <= node->lastParticle;
                    ++j) {
                    GravityParticle *p = &part[j - node->firstParticle];
                    if(!TYPETest(p, TYPE_GAS))
                        continue;
                    Vector3D<double> rp = offsetd + p->position;
                    double rOld = p->fBallMax();
                    for(int a = 0; a < nb; ++a) {
                        const double *xp = &x[MARK_STRIDE*a];
                        Vector3D<cosmoType> xa(xp[0], xp[1], xp[2]);
                        Vector3D<double> dr = xa - rp;
                        if(rOld*rOld >= dr.lengthSquared()) {
                            TYPESetAtomic(p, TYPE_NbrOfACTIVE);
                            bucketGeoFlagged[k] = 1;
                            break;
                            }
                        }
                    }
                }
            });
        }
    if(bGather == 2) {
        // The flags changed after the recording set-up and the tree build
        bNbrFlagRecord = false;
        bBucketTypes = false;
        smoothProxy[thisIndex].ckLocal()->contribute(sizeof(int), &nNew,
                                                     CkReduction::sum_int, cb);
        return;
        }
    bGeoFlagRecord = true;
    smoothProxy[thisIndex].ckLocal()->contribute(cb);
}

/*
 * Bucket walks shared among the idle PEs of the process (bShareWalk).  A
 * batch of the piece's next active buckets is walked with CkLoop, each walk
 * with its own copy of the Compute.  The helpers use only what is in the
 * process: nodes that are not in the cache and buckets of other processes
 * go to the bucket's frontier, which this PE resumes through its caches
 * after the batch, together with the buckets' bookkeeping.
 */

struct SmoothShareData {
    TreePiece *tp;
    int iKind;
    const int *iBucket;
    std::vector<SmoothFrontierItem> *frontier;
    int n;                      ///< buckets in the batch
    int iOwnerRank;             ///< rank of the piece's PE
    std::atomic<int> next{0};   ///< next bucket of the batch to walk
};

/// A chunk walks buckets of the batch until none is left.  A PE that has
/// walks of its own does those first and takes no bucket; the owner walks
/// what the chunks leave.
static void smoothShareChunk(int start, int end, void *result, int pnum,
                             void *param)
{
    SmoothShareData *d = (SmoothShareData *)param;
    double tStart = CkWallTimer();
    if(CkMyRank() == d->iOwnerRank || IntraNodeLBManager::myPeIdle()) {
        int k;
        while((k = d->next.fetch_add(1)) < d->n)
            d->tp->smoothBucketShared(d->iKind, d->iBucket[k],
                                      &d->frontier[k]);
        }
    *(double *)result = CkWallTimer() - tStart;
}

/// @brief Walk of bucket iBucket on a helper PE, with a copy of sSmooth.
/// If bWalkDone and every neighbour was found in the process, also run
/// walkDone() and mark the bucket as done for its owner.
template <class TCompute, class TWalk>
void TreePiece::smoothBucketSharedT(int iBucket,
                                    std::vector<SmoothFrontierItem> *frontier,
                                    bool bWalkDone)
{
    TCompute c(*(TCompute *)sSmooth);
    c.bOwnsParams = false;
    c.frontier = frontier;
    TWalk tw;
    GenericTreeNode *myNode = bucketList[iBucket];
    c.init(myNode, activeRung, optSmooth);
    tw.init(&c, this);
    int bucketActive = 0;
    for(int j = myNode->firstParticle; j <= myNode->lastParticle; ++j)
        if(c.params->isSmoothActive(&myParticles[j]))
            bucketActive++;
    if(bucketActive == 0)
        return;
    smoothWalkBucket(&tw, sSmoothState, iBucket);
    if(bWalkDone && frontier->empty()) {
        c.walkDone(sSmoothState);
        bucketNSmoothActive[iBucket] = 0;  // the owner only counts it down
        }
}

void TreePiece::smoothBucketShared(int iKind, int iBucket,
                                   std::vector<SmoothFrontierItem> *frontier)
{
    switch(iKind) {
    case SMOOTH_KNN:
        ((KNearestSmoothCompute *)sSmooth)->initSmoothPrioQueue(iBucket,
                                                               sSmoothState);
        smoothBucketSharedT<KNearestSmoothCompute, BottomUpTreeWalk>(
            iBucket, frontier, sSmooth->params->bShareFcnSmooth());
        break;
    case SMOOTH_RE:
        // walkDone() writes state shared by the piece's buckets
        reSmoothBucketSetup(iBucket);
        smoothBucketSharedT<ReSmoothCompute, TopDownTreeWalk>(iBucket,
                                                              frontier, false);
        break;
    case SMOOTH_MARK:
        smoothBucketSharedT<MarkSmoothCompute, TopDownTreeWalk>(iBucket,
                                                                frontier, false);
        break;
    }
}

/// @brief Continue a shared walk where it needed this PE's caches.
void TreePiece::smoothFrontierResume(const SmoothFrontierItem &f)
{
    bool didcomp = false;
    // A bucket of another process, or the parent of a child not in the
    // cache: test it again, since a k-nearest search may have shrunk.
    int ret = sSmooth->doWork(f.node, twSmooth, sSmoothState, f.chunk,
                              f.reqID, false, didcomp, smoothAwi);
    if(f.iChild < 0 || ret != KEEP)
        return;
    GenericTreeNode *child = requestNode(f.node->remoteIndex,
                                         f.node->getChildKey(f.iChild),
                                         f.chunk, f.reqID, smoothAwi,
                                         sSmooth->getComputeEntity(),
                                         f.node, f.iChild);
    if(child == NULL) {
        sSmooth->nodeMissedEvent(f.reqID, f.chunk, sSmoothState, this);
        return;
        }
    twSmooth->walk(child, sSmoothState, f.chunk, f.reqID, smoothAwi);
}

void TreePiece::smoothFinishBucket(int iKind, int iBucket)
{
    switch(iKind) {
    case SMOOTH_KNN:
        ((NearNeighborState *)sSmoothState)->finishBucketSmooth(iBucket, this);
        break;
    case SMOOTH_RE:
        ((ReNearNeighborState *)sSmoothState)->finishBucketSmooth(iBucket, this);
        break;
    case SMOOTH_MARK:
        ((MarkNeighborState *)sSmoothState)->finishBucketSmooth(iBucket, this);
        break;
    }
}

/// @brief Walk the next active buckets of the piece with the idle PEs of
/// the process.  Returns false, having done nothing, if walks cannot be
/// shared or there is too little to share.
bool TreePiece::smoothShareBatch(int iKind)
{
    SmoothParams *params = sSmooth->params;
    if(!params->bShareWalk || !bUseCkLoopPar || !params->bLocalInPlace()
       || params->iNbrs != 0)
        return false;
    // Shared from the first idle PE on: busy PEs take no bucket, so the
    // chunks only cost them a short wake-up.
    const int nIdle = nodeLBMgrProxy.ckLocalBranch()->getOtherIdlePes().size();
    if(nIdle == 0)
        return false;
    const int iFirst = sSmoothState->currentBucket;
    const int nMax = 4*CkMyNodeSize();
    std::vector<int> iBucket;
    int iLast = iFirst;
    for(; iLast < numBuckets && (int)iBucket.size() < nMax; iLast++)
        if(bucketSmoothActive(iLast))
            iBucket.push_back(iLast);
    if(iBucket.size() < 2)
        return false;

    const int n = iBucket.size();
    std::vector<std::vector<SmoothFrontierItem> > frontier(n);
    SmoothShareData d;
    d.tp = this;
    d.iKind = iKind;
    d.iBucket = iBucket.data();
    d.frontier = frontier.data();
    d.n = n;
    d.iOwnerRank = CkMyRank();
    // The load balancer gets the CPU time of all chunks
    double timeBefore = getObjTime();
    double timeLoop;
    LBTurnInstrumentOff();
    // One chunk for each idle PE and the owner: the chunks of PEs that
    // are busy return at once and would use up the others'.
    CkLoop_Parallelize(smoothShareChunk, 1, &d, std::min(n, std::min(nIdle + 1, 64)),
                       0, n - 1, 1, &timeLoop, CKLOOP_DOUBLE_SUM);
    setObjTime(timeBefore + timeLoop);
    LBTurnInstrumentOn();
    // Buckets left when busy PEs took every chunk
    for(int k; (k = d.next.fetch_add(1)) < n; )
        smoothBucketShared(iKind, iBucket[k], &frontier[k]);

    int k = 0;
    for(int b = iFirst; b < iLast; b++) {
        sSmoothState->currentBucket = b;
        if(k < n && iBucket[k] == b) {
            twSmooth->init(sSmooth, this);
            sSmooth->init(bucketList[b], activeRung, optSmooth);
            for(const SmoothFrontierItem &f : frontier[k])
                smoothFrontierResume(f);
            sSmoothState->counterArrays[0][b]--;
            smoothFinishBucket(iKind, b);
            k++;
            }
        else if(iKind == SMOOTH_KNN)  // no active particle: bookkeeping
            smoothNextBucket();
        else if(iKind == SMOOTH_RE)
            reSmoothNextBucket();
        else
            markSmoothNextBucket();
        }
    sSmoothState->currentBucket = iLast;
    return true;
}

/// @brief The walk of a piece with no particle active in the smooth: at
/// once, what its bucket loop would do with only inactive buckets (no walk,
/// no cache request), without the loop and its messages.  The state stays
/// for the flushes of other pieces' cached copies of its particles.
void TreePiece::smoothIdleDone()
{
    smoothLocalDone();
    sSmoothState->currentBucket = numBuckets;
#ifdef CACHE_MEM_STATS
    memWithCache = CmiMemoryUsage()/(1024*1024);
#endif
    if(iSmoothKind == SMOOTH_KNN) {
        nNodeCacheEntries = cacheNode.ckLocalBranch()->getCache()->size();
        nPartCacheEntries = cacheSmoothPart.ckLocalBranch()->getCache()->size();
    }
    cacheSmoothPart[CkMyPe()].finishedChunk(0, 0);
    markSmoothWalkDone();
}

/// @brief Start the walks once every piece of this process has set up its
/// particles: the walks write the particles of the other pieces of the
/// process in place (bSetupBarrier()).  Other processes' particles come
/// through the cache, and fillRequestSmoothParticles() holds a request until
/// its owner has set up, so the pieces of other processes need not wait.
void TreePiece::smoothSetupBarrier()
{
    std::vector<int> ready;
    if(dm->smoothSetupArrive(thisIndex, ready))
        for(int iPiece : ready)
            thisProxy[iPiece].smoothSetupDone();
}

void TreePiece::smoothSetupDone()
{
    if(myNumParticles == 0)
        markSmoothWalkDone();
    else if(sSmooth->nActive == 0)
        smoothIdleDone();
    else if(iSmoothKind == SMOOTH_KNN)
        calculateSmoothLocal();
    else
        calculateReSmoothLocal();
}

/*
 * Ball query.  In a ReSmooth pass with few active particles
 * (SmoothParams::nBallQuery) a piece does not walk the nodes of other
 * processes, which would fetch them and then their buckets one message
 * each.  It sends the search data of its active buckets once to every
 * process that holds nodes their walks would open (ballQueryStart()).  A PE
 * of that process walks the process's merged tree with the walk's opening
 * test and returns, in one message, the particles that may be neighbours
 * from the buckets the walk would have fetched (DataManager::ballQuery()),
 * as records of the pass's fill, each particle once however many of the
 * query's buckets it may be a neighbour of, and for each bucket the indices
 * of its particles among them.  The piece runs bucketCompare() on them
 * (ballQueryReply()), as the walk does on a fetched bucket, so each list
 * gets the neighbours the walk would find.  A reply also names the
 * processes that hold the nodes its process found to belong elsewhere, and
 * the piece asks those it has not asked.  One count in counterArrays[0]
 * holds each bucket of the query open until every reply is in
 * (ballQueryDone()).  A process with more particles for a query than a
 * reply may hold (SmoothParams::nBallQueryReply) sends none, and the piece
 * then walks the buckets of the query as without it.
 *
 * A pass may lower dtNew of its neighbours (SmoothParams::bBallQueryDtNew()).
 * A reply then gives each particle's address in its process, which stays
 * the same during the pass, and when the piece has run fcnSmooth() on its
 * particles it sends each process the particles with a lower dtNew
 * (ballQueryWriteback()).  The piece's walk is done when these processes
 * have confirmed them (ballQueryAck()), so the pass does not end before.
 */

/// Header of a ball query.  nGroups BallQueryGroup follow, then x, y, z and
/// the squared search radius of each of the nTargets active particles.
struct BallQueryHeader {
    int iPiece;         ///< the asking piece
    int iNode;          ///< and its process
    int iSeq;           ///< BallQueryState::iSeq
    unsigned int iType; ///< type of the neighbours (SmoothParams::iType)
    int iRecord;        ///< SmoothRecord of the particles to send
    int bSymmetric;     ///< SmoothParams::bSymmetricWalk()
    int bDtNew;         ///< SmoothParams::bBallQueryDtNew()
    int nGroups;
    int nTargets;
    int nReply;         ///< SmoothParams::nBallQueryReply
};

/// One active bucket of a ball query at one periodic offset, with what the
/// walk's tests use of the bucket
struct BallQueryGroup {
    int reqID;          ///< bucket and offset, as the walk encodes them
    int iFirst;         ///< its first active particle among the query's
    int nTargets;       ///< and how many it has
    int pad;
    double centerSm[3];
    double sizeSm;
    double fKeyMax;
};

/// Header of the reply to a ball query.  The numbers of nRefer processes
/// follow (an even count of ints), then for each of nGroups groups with
/// particles its reqID and their number, then the particle records, group
/// by group, and with bDtNew the particles' addresses (uint64_t).
struct BallReplyHeader {
    int iSeq;
    int iRecord;
    int nRefer;         ///< processes with other nodes the walks open (-1: unknown)
    int nGroups;
    int nParticles;
    int iNode;          ///< the replying process
    int bDtNew;
    int bTooBig;        ///< more than nReply particles: none sent
    int nEntries;       ///< the groups' indices into the particles
    int bWide;          ///< indices of 4 bytes (more than 65536 particles), else 2
};

/// Header of the message that returns lower dtNew to a process; n
/// BallQueryDtNew follow.
struct BallDtNewHeader {
    int iPiece;         ///< the piece to confirm them to
    int iSeq;
    int n;
    int pad;
};

/// A particle's address in its process and its lower dtNew
struct BallQueryDtNew {
    uint64_t addr;
    double dtNew;
};

/// Counts of this process's ball queries since DataManager::ballQueryStats()
enum BallQueryStat { BQS_PIECES, BQS_QUERIES, BQS_PARTICLES, BQS_CHECKED,
                     BQS_MISMATCH, BQS_DTNEW, BQS_ALL, BQS_REFERRED,
                     BQS_NS_PIECE,   ///< ns from a piece's query to its last reply
                     BQS_NS_REPLY,   ///< ns of DataManager::ballQuery()
                     BQS_TOOBIG,     ///< pieces with a reply over the limit
                     BQS_ENTRIES,    ///< the replies' particles of the groups
                     BQS_BYTES,      ///< bytes of the replies
                     BQS_N };
static std::atomic<int64_t> bqStats[BQS_N];

/// @brief Whether the walk of the bucket sSmooth is set to, at the offset
/// of reqID, opens a node of another process beneath node.  The processes
/// of these nodes are added to nodes (-1: not known).
bool TreePiece::ballQueryRemote(GenericTreeNode *node, int reqID,
                                std::vector<int> &nodes)
{
    const NodeType type = node->getType();
    if(type == Empty || type == CachedEmpty || type == Internal
       || type == Bucket)
        return false;  // nothing, or in a piece of this process
    if(!(node->iParticleTypes & sSmooth->params->iType))
        return false;
    if(!sSmooth->openCriterion(this, node, reqID, sSmoothState))
        return false;
    if(type == Boundary) {
        bool bRemote = false;
        for(unsigned int i = 0; i < node->numChildren(); i++) {
            GenericTreeNode *child = node->getChildren(i);
            if(child != NULL && ballQueryRemote(child, reqID, nodes))
                bRemote = true;
            }
        return bRemote;
        }
    int iNode = dm->nodeOfOwner(node->remoteIndex);
    if(iNode == CkMyNode())
        iNode = -1;
    if(std::find(nodes.begin(), nodes.end(), iNode) == nodes.end())
        nodes.push_back(iNode);
    return true;
}

/// @brief Send the piece's ball query to those of the n processes nodes
/// that have not got it; -1 stands for every process.  iStat counts the
/// queries sent.
void TreePiece::ballQuerySend(const int *nodes, int n, int iStat)
{
    CkEntryOptions opts;
    opts.setPriority((unsigned int) -100000000);
    auto send = [&](int iNode) {
        if(bq->asked[iNode])
            return;
        bq->asked[iNode] = 1;
        bq->nPending++;
        bqStats[iStat]++;
        dMProxy[iNode].ballQuery(bq->msg.size(), bq->msg.data(), &opts);
        };
    for(int i = 0; i < n; i++) {
        if(nodes[i] >= 0)
            send(nodes[i]);
        else {
            bqStats[BQS_ALL]++;
            for(int j = 0; j < CkNumNodes(); j++)
                send(j);
            }
        }
}

/// @brief Start the ball query of this piece's ReSmooth pass, if the pass
/// and the piece qualify and a walk of an active bucket would open a node of
/// another process.  The buckets whose walks would are set up here, and
/// their walks then skip those nodes.
void TreePiece::ballQueryStart()
{
    SmoothParams *params = sSmooth->params;
    // The pass finds the neighbours by fixed balls, uses those in other
    // pieces of the process in place, and writes nothing to a neighbour
    // but, at most, a lower dtNew
    if(CkNumNodes() == 1 || sSmooth->nActive > params->nBallQuery
       || !params->bLocalInPlace()
       || (params->bScatter() && !params->bBallQueryDtNew())
       || params->nSmoothMax > 0 || params->iNbrs != 0)
        return;
    ReNearNeighborState *nstate = (ReNearNeighborState *)sSmoothState;
    const SmoothTargets &t = nstate->targets;
    std::vector<BallQueryGroup> groups;
    std::vector<double> targets;
    std::vector<int> nodes, buckets;
    for(unsigned int b = 0; b < numBuckets; b++) {
        if(!bucketSmoothActive(b))
            continue;
        reSmoothBucketSetup(b);
        GenericTreeNode *myNode = bucketList[b];
        sSmooth->init(myNode, activeRung, optSmooth);
        BallQueryGroup g;
        g.iFirst = targets.size()/4;
        g.nTargets = t.count[b];
        g.pad = 0;
        g.centerSm[0] = myNode->centerSm.x;
        g.centerSm[1] = myNode->centerSm.y;
        g.centerSm[2] = myNode->centerSm.z;
        g.sizeSm = myNode->sizeSm;
        g.fKeyMax = myNode->fKeyMax;
        const size_t nBefore = groups.size();
        for(int x = -nReplicas; x <= nReplicas; x++)
            for(int y = -nReplicas; y <= nReplicas; y++)
                for(int z = -nReplicas; z <= nReplicas; z++) {
                    g.reqID = encodeOffset(b, x, y, z);
                    bool bRemote = false;
                    for(int cr = 0; cr < numChunks; cr++) {
                        GenericTreeNode *chunkRoot
                            = dm->chunkRootToNode(prefetchRoots[cr]);
                        if(chunkRoot != NULL
                           && ballQueryRemote(chunkRoot, g.reqID, nodes))
                            bRemote = true;
                        }
                    if(bRemote)
                        groups.push_back(g);
                    }
        if(groups.size() == nBefore)
            continue;  // all its neighbours are in this process
        buckets.push_back(b);
        for(int k = t.base[b]; k < t.base[b] + t.count[b]; k++) {
            targets.push_back(t.x[k]);
            targets.push_back(t.y[k]);
            targets.push_back(t.z[k]);
            targets.push_back(t.r2[k]);
            }
        }
    if(groups.empty())
        return;

    bq = new BallQueryState;
    bq->iSeq = ++iBallQuerySeq;
    bq->nPending = 0;
    bq->bCheck = params->bBallQueryCheck;
    bq->bDtNew = params->bScatter();
    bq->bTooBig = 0;
    bq->asked.assign(CkNumNodes(), 0);
    bq->asked[CkMyNode()] = 1;
    bq->buckets = buckets;
    bq->bucket.assign(numBuckets, BQ_WALK);
    for(int b : buckets) {
        bq->bucket[b] = BQ_QUERY;
        sSmoothState->counterArrays[0][b]++;  // until every reply is in
        }
    sSmooth->bqBucket = bq->bucket.data();

    BallQueryHeader h;
    h.iPiece = thisIndex;
    h.iNode = CkMyNode();
    h.iSeq = bq->iSeq;
    h.iType = params->iType;
    h.iRecord = params->iFillRecord();
    h.bSymmetric = params->bSymmetricWalk();
    h.bDtNew = bq->bDtNew;
    h.nGroups = groups.size();
    h.nTargets = targets.size()/4;
    h.nReply = params->nBallQueryReply;
    bq->msg.resize(sizeof(h) + groups.size()*sizeof(BallQueryGroup)
                   + targets.size()*sizeof(double));
    char *pos = bq->msg.data();
    memcpy(pos, &h, sizeof(h));
    pos += sizeof(h);
    memcpy(pos, groups.data(), groups.size()*sizeof(BallQueryGroup));
    pos += groups.size()*sizeof(BallQueryGroup);
    memcpy(pos, targets.data(), targets.size()*sizeof(double));
    bqStats[BQS_PIECES]++;
    bq->tStart = CkWallTimer();
    ballQuerySend(nodes.data(), nodes.size(), BQS_QUERIES);
}

/// @brief The reply of one process to the piece's ball query: its
/// particles are tested against the buckets they were found for, as those
/// of a fetched bucket are, and stay until the pass ends.
void TreePiece::ballQueryReply(int n, const char *data)
{
    BallReplyHeader h;
    memcpy(&h, data, sizeof(h));
    CkMustAssert(bq != NULL && h.iSeq == bq->iSeq,
                 "ball query: reply to another pass");
    const char *pos = data + sizeof(h);
    if(h.bTooBig)
        bq->bTooBig = 1;
    if(h.nRefer > 0) {
        if(!bq->bTooBig) {
            std::vector<int> refer(h.nRefer);
            memcpy(refer.data(), pos, h.nRefer*sizeof(int));
            ballQuerySend(refer.data(), h.nRefer, BQS_REFERRED);
            }
        pos += (h.nRefer + (h.nRefer & 1))*sizeof(int);
        }
    if(h.nParticles > 0 && !bq->bTooBig) {
        std::vector<int> group(2*h.nGroups);
        memcpy(group.data(), pos, group.size()*sizeof(int));
        pos += group.size()*sizeof(int);
        // The records as the fill has them, on aligned storage
        const size_t nRec = h.nParticles*fillRecordSize(h.iRecord);
        std::vector<char> rec(pos, pos + nRec);
        pos += nRec;
        GravityParticle *parts = new GravityParticle[h.nParticles];
        extraSPHData *extra;
        if(h.iRecord == SR_FULL)
            extra = new extraSPHData[h.nParticles];
        else {
            // A record sets only some fields: the others are zero, as in
            // the copies of a fill.
            memset((void *)parts, 0, h.nParticles*sizeof(GravityParticle));
            extra = new extraSPHData[h.nParticles]();
            }
        bq->replies.push_back(BallQueryCopies());
        BallQueryCopies &copies = bq->replies.back();
        copies.iNode = h.iNode;
        copies.n = h.nParticles;
        copies.parts = parts;
        copies.extra = extra;
        if(h.bDtNew) {
            copies.addr.resize(h.nParticles);
            memcpy(copies.addr.data(), pos, h.nParticles*sizeof(uint64_t));
            pos += h.nParticles*sizeof(uint64_t);
            copies.dtNew.resize(h.nParticles);
            }
        SmoothParams *params = sSmooth->params;
        for(int j = 0; j < h.nParticles; j++) {
            GravityParticle *p = &parts[j];
            p->extraData = &extra[j];
            unpackFill(h.iRecord, rec.data(), j, p);
            params->initSmoothCache(p);
#ifdef DTADJUST
            if(h.bDtNew)
                copies.dtNew[j] = p->dtNew();
#endif
            }
        // Each group's particles, by their indices among the copies
        int e = 0;
        for(int g = 0; g < h.nGroups; g++) {
            const int reqID = group[2*g];
            GenericTreeNode *reqnode = bucketList[decodeReqID(reqID)];
            const Vector3D<cosmoType> offset = decodeOffset(reqID);
            for(int k = 0; k < group[2*g + 1]; k++, e++) {
                int j;
                if(h.bWide) {
                    uint32_t i;
                    memcpy(&i, pos + e*sizeof(i), sizeof(i));
                    j = i;
                    }
                else {
                    uint16_t i;
                    memcpy(&i, pos + e*sizeof(i), sizeof(i));
                    j = i;
                    }
                sSmooth->bucketCompare(this, &parts[j], reqnode, myParticles,
                                       offset, sSmoothState);
                }
            }
        bqStats[BQS_PARTICLES] += h.nParticles;
        bqStats[BQS_ENTRIES] += h.nEntries;
        }
    if(--bq->nPending == 0) {
        bqStats[BQS_NS_PIECE] += (int64_t)((CkWallTimer() - bq->tStart)*1e9);
        ballQueryDone();
        }
}

/// @brief Every reply to the piece's ball query is in: its buckets are no
/// longer held open for them.  If a process had too many particles for a
/// reply, the buckets first drop what the query gave them and are walked
/// with the nodes of other processes: again if their walk in this process
/// is done (only the query's count is left), else by that walk.
void TreePiece::ballQueryDone()
{
    const std::vector<int> buckets(bq->buckets);
    if(bq->bTooBig)
        bqStats[BQS_TOOBIG]++;
    for(int b : buckets) {
        GenericTreeNode *node = bucketList[b];
        const bool bWalked = sSmoothState->counterArrays[0][b] == 1;
        if(bq->bTooBig) {
            ReNearNeighborState *nstate = (ReNearNeighborState *)sSmoothState;
            for(int i = node->firstParticle; i <= node->lastParticle; i++)
                if(sSmooth->params->isSmoothActive(&myParticles[i]))
                    nstate->Q(i).clear();
            bq->bucket[b] = BQ_WALK;
            if(bWalked) {
                twSmooth->init(sSmooth, this);
                sSmooth->init(node, activeRung, optSmooth);
                smoothWalkBucket(twSmooth, sSmoothState, b);
                }
            }
        sSmoothState->counterArrays[0][b]--;
        // walkDone() is for the bucket the compute is set to
        sSmooth->init(node, activeRung, optSmooth);
        smoothFinishBucket(SMOOTH_RE, b);
        }
}

/// @brief At the end of the piece's walk: send each process of the ball
/// query its particles that the pass gave a lower dtNew.  Returns true if
/// any were sent: the walk is then done at the last ballQueryAck().
bool TreePiece::ballQueryWriteback()
{
    if(bq == NULL || !bq->bDtNew)
        return false;
#ifdef DTADJUST
    std::vector<std::vector<BallQueryDtNew> > lower(CkNumNodes());
    for(const BallQueryCopies &r : bq->replies)
        for(int j = 0; j < r.n; j++)
            if(r.parts[j].dtNew() < r.dtNew[j])
                lower[r.iNode].push_back({r.addr[j], r.parts[j].dtNew()});
    CkEntryOptions opts;
    opts.setPriority((unsigned int) -100000000);
    for(int iNode = 0; iNode < CkNumNodes(); iNode++) {
        const std::vector<BallQueryDtNew> &l = lower[iNode];
        if(l.empty())
            continue;
        BallDtNewHeader h;
        h.iPiece = thisIndex;
        h.iSeq = bq->iSeq;
        h.n = l.size();
        h.pad = 0;
        std::vector<char> msg(sizeof(h) + l.size()*sizeof(BallQueryDtNew));
        memcpy(msg.data(), &h, sizeof(h));
        memcpy(msg.data() + sizeof(h), l.data(),
               l.size()*sizeof(BallQueryDtNew));
        bq->nPending++;
        bqStats[BQS_DTNEW] += l.size();
        dMProxy[iNode].ballQueryDtNew(msg.size(), msg.data(), &opts);
        }
#endif
    return bq->nPending > 0;
}

/// @brief A process has the lower dtNew this piece sent it
/// (ballQueryWriteback()).
void TreePiece::ballQueryAck(int iSeq)
{
    CkMustAssert(bq != NULL && iSeq == bq->iSeq,
                 "ball query: confirmation for another pass");
    if(--bq->nPending == 0)
        markSmoothWalkDone();
}

/// @brief Check of a ball query (SmoothParams::bBallQueryCheck), called
/// when the lists of bucket iBucket are complete.  After the query: the
/// lists are set aside and the bucket is walked again, now with the nodes
/// of other processes; returns true, as the bucket is not finished.  After
/// that walk: its lists, which the pass goes on with, are compared with
/// those of the query.
bool TreePiece::ballQueryCheck(int iBucket)
{
    if(bq == NULL || !bq->bCheck || bq->bucket[iBucket] == BQ_WALK)
        return false;
    GenericTreeNode *node = bucketList[iBucket];
    ReNearNeighborState *nstate = (ReNearNeighborState *)sSmoothState;
    SmoothParams *params = sSmooth->params;
    auto listOf = [&](int i) {
        CkVec<pqSmoothNode> &Q = nstate->Q(i);
        std::vector<BallQueryNbr> list(Q.size());
        for(size_t k = 0; k < Q.size(); k++) {
            list[k].iOrder = Q[k].p->iOrder;
            list[k].fKey = Q[k].fKey;
            list[k].dx = Q[k].dx;
            }
        std::sort(list.begin(), list.end());
        return list;
        };
    if(bq->bucket[iBucket] == BQ_QUERY) {
        for(int i = node->firstParticle; i <= node->lastParticle; i++)
            if(params->isSmoothActive(&myParticles[i])) {
                bq->lists[i] = listOf(i);
                nstate->Q(i).clear();
                }
        bq->bucket[iBucket] = BQ_REWALK;
        sSmoothState->counterArrays[0][iBucket] = 1;
        twSmooth->init(sSmooth, this);
        sSmooth->init(node, activeRung, optSmooth);
        smoothWalkBucket(twSmooth, sSmoothState, iBucket);
        sSmoothState->counterArrays[0][iBucket]--;
        smoothFinishBucket(SMOOTH_RE, iBucket);
        return true;
        }
    bq->bucket[iBucket] = BQ_WALK;  // checked
    static std::atomic<int> nPrinted(0);
    for(int i = node->firstParticle; i <= node->lastParticle; i++) {
        if(!params->isSmoothActive(&myParticles[i]))
            continue;
        const std::vector<BallQueryNbr> walk = listOf(i);
        const std::vector<BallQueryNbr> &query = bq->lists[i];
        bqStats[BQS_CHECKED]++;
        if(walk == query)
            continue;
        bqStats[BQS_MISMATCH]++;
        if(nPrinted++ < 20) {
            size_t k = 0;
            while(k < walk.size() && k < query.size() && walk[k] == query[k])
                k++;
            const BallQueryNbr *w = k < walk.size() ? &walk[k] : NULL;
            const BallQueryNbr *q = k < query.size() ? &query[k] : NULL;
            CkPrintf("[%d] ball query check: piece %d particle %ld fBall %g:"
                     " %zu neighbours from the walk, %zu from the query;"
                     " first difference at %zu: walk %ld r2 %.17g,"
                     " query %ld r2 %.17g\n", CkMyPe(), thisIndex,
                     (long)myParticles[i].iOrder, myParticles[i].fBall,
                     walk.size(), query.size(), k,
                     w ? (long)w->iOrder : -1L, w ? w->fKey : 0.0,
                     q ? (long)q->iOrder : -1L, q ? q->fKey : 0.0);
            }
        }
    return false;
}

/// One group of a ball query (a bucket at a periodic offset) on the
/// process that answers it, and what the answer collects
struct BallQueryWalk {
    DataManager *dm;
    unsigned int iType;
    int iRecord;
    bool bSymmetric;
    Vector3D<double> centerSm;
    double sizeSm, fKeyMax;
    SmoothTargets targets;        ///< the group's active particles, as bucket 0
    Vector3D<cosmoType> offset;
    std::vector<int> refer;       ///< processes that hold other nodes
    std::vector<char> rec;        ///< the particle records
    bool bDtNew;
    std::vector<uint64_t> addr;   ///< with bDtNew, the particles' addresses
    /// The record of each particle in the reply
    std::unordered_map<const GravityParticle *, int> index;
    std::vector<int> entries;     ///< the groups' particles, group by group
    int nParticles;
    int nReply;                   ///< the most particles to send
    bool bTooBig;                 ///< there are more
};

/// The part of the bucket walk of w's group beneath node that stays in this
/// process: a node is opened by the walk's test, a node of another process
/// that the walk would open is noted, and of a bucket the particles go to
/// the reply that pass the first test of ReSmoothCompute::bucketCompare()
/// for a particle of the group, with twice its slack.
static void ballQueryWalkNode(BallQueryWalk &w, GenericTreeNode *node)
{
    if(w.bTooBig)
        return;
    const NodeType type = node->getType();
    switch(type) {
    case Internal: case Boundary: case Bucket: case NonLocal:
    case NonLocalBucket:
        break;
    default:
        return;  // empty, or fetched for a node of another process
    }
    if(!(node->iParticleTypes & w.iType))
        return;
    if(!reSmoothOpen(node, w.centerSm, w.sizeSm, w.fKeyMax, w.targets, 0,
                     w.offset, w.bSymmetric))
        return;
    if(type == NonLocal || type == NonLocalBucket) {
        int iNode = w.dm->nodeOfOwner(node->remoteIndex);
        if(iNode == CkMyNode())
            iNode = -1;
        if(std::find(w.refer.begin(), w.refer.end(), iNode) == w.refer.end())
            w.refer.push_back(iNode);
        return;
        }
    if(type != Bucket) {
        for(unsigned int i = 0; i < node->numChildren(); i++) {
            GenericTreeNode *child = node->getChildren(i);
            if(child != NULL)
                ballQueryWalkNode(w, child);
            }
        return;
        }
    const SmoothTargets &t = w.targets;
    const double dSlack = (1. + RESMOOTH_SEARCH_EPS)*(1.0 + 2.0*dTargetSlack);
    const size_t nRecord = fillRecordSize(w.iRecord);
    GravityParticle *part = node->particlePointer;
    for(int i = node->firstParticle; i <= node->lastParticle; i++) {
        GravityParticle *p = &part[i - node->firstParticle];
        if(!TYPETest(p, w.iType))
            continue;
        const Vector3D<double> rp = Vector3D<double>(w.offset) + p->position;
        const double rP2 = w.bSymmetric ? p->fBall*p->fBall : 0.0;
        for(int k = 0; k < t.count[0]; k++) {
            const double dx = t.x[k] - rp.x;
            const double dy = t.y[k] - rp.y;
            const double dz = t.z[k] - rp.z;
            if(dx*dx + dy*dy + dz*dz <= std::max(t.r2[k], rP2)*dSlack) {
                const auto in = w.index.emplace(p, w.nParticles);
                if(in.second) {
                    if(w.nParticles >= w.nReply) {
                        w.bTooBig = true;
                        return;
                        }
                    w.rec.resize((w.nParticles + 1)*nRecord);
                    packFill(w.iRecord, w.rec.data(), w.nParticles, *p,
                             i - node->firstParticle);
                    if(w.bDtNew)
                        w.addr.push_back((uint64_t)(uintptr_t)p);
                    w.nParticles++;
                    }
                w.entries.push_back(in.first->second);
                break;
                }
            }
        }
}

/// @brief Answer the ball query of a piece of another process: for each of
/// its groups, the particles of this process's pieces that may be
/// neighbours, and the other processes that hold nodes its walk would open
/// here.  Any PE of the process runs this: it reads the merged tree and the
/// pieces' particles, which a pass that qualifies for the query changes
/// only in what its neighbour sums do not read.
void DataManager::ballQuery(int n, const char *data)
{
    const double tStart = CkWallTimer();
    BallQueryHeader h;
    memcpy(&h, data, sizeof(h));
    std::vector<BallQueryGroup> groups(h.nGroups);
    memcpy((void *)groups.data(), data + sizeof(h),
           h.nGroups*sizeof(BallQueryGroup));
    std::vector<double> targets(4*h.nTargets);
    memcpy(targets.data(),
           data + sizeof(h) + h.nGroups*sizeof(BallQueryGroup),
           targets.size()*sizeof(double));

    BallQueryWalk w;
    w.dm = this;
    w.iType = h.iType;
    w.iRecord = h.iRecord;
    w.bSymmetric = h.bSymmetric;
    w.bDtNew = h.bDtNew;
    w.nParticles = 0;
    w.nReply = h.nReply;
    w.bTooBig = false;
    std::vector<int> group;  // reqID and particles of the groups with any
    if(root != NULL && registeredTreePieces.length() > 0) {
        // Any piece of the process gives the periodic offsets
        TreePiece *tp = registeredTreePieces[0].treePiece;
        for(const BallQueryGroup &g : groups) {
            w.centerSm = Vector3D<double>(g.centerSm[0], g.centerSm[1],
                                          g.centerSm[2]);
            w.sizeSm = g.sizeSm;
            w.fKeyMax = g.fKeyMax;
            w.targets.layout(std::vector<int>(1, g.nTargets));
            for(int k = 0; k < g.nTargets; k++) {
                const double *x = &targets[4*(g.iFirst + k)];
                w.targets.add(0, k, Vector3D<double>(x[0], x[1], x[2]), x[3]);
                }
            w.offset = tp->decodeOffset(g.reqID);
            const int nBefore = w.entries.size();
            ballQueryWalkNode(w, root);
            if((int)w.entries.size() > nBefore) {
                group.push_back(g.reqID);
                group.push_back(w.entries.size() - nBefore);
                }
            }
        }
    // The asking piece's own process needs no query
    w.refer.erase(std::remove(w.refer.begin(), w.refer.end(), h.iNode),
                  w.refer.end());
    if(w.bTooBig) {
        w.refer.clear();
        group.clear();
        w.rec.clear();
        w.addr.clear();
        w.entries.clear();
        w.nParticles = 0;
        }

    BallReplyHeader r;
    r.iSeq = h.iSeq;
    r.iRecord = h.iRecord;
    r.nRefer = w.refer.size();
    r.nGroups = group.size()/2;
    r.nParticles = w.nParticles;
    r.iNode = CkMyNode();
    r.bDtNew = h.bDtNew;
    r.bTooBig = w.bTooBig;
    r.nEntries = w.entries.size();
    r.bWide = w.nParticles > 65536;
    if(w.refer.size() & 1)
        w.refer.push_back(0);
    const size_t nIndex = r.bWide ? sizeof(uint32_t) : sizeof(uint16_t);
    std::vector<char> reply(sizeof(r) + w.refer.size()*sizeof(int)
                            + group.size()*sizeof(int) + w.rec.size()
                            + w.addr.size()*sizeof(uint64_t)
                            + w.entries.size()*nIndex);
    char *pos = reply.data();
    memcpy(pos, &r, sizeof(r));
    pos += sizeof(r);
    memcpy(pos, w.refer.data(), w.refer.size()*sizeof(int));
    pos += w.refer.size()*sizeof(int);
    memcpy(pos, group.data(), group.size()*sizeof(int));
    pos += group.size()*sizeof(int);
    memcpy(pos, w.rec.data(), w.rec.size());
    pos += w.rec.size();
    memcpy(pos, w.addr.data(), w.addr.size()*sizeof(uint64_t));
    pos += w.addr.size()*sizeof(uint64_t);
    for(int e : w.entries) {
        if(r.bWide) {
            const uint32_t i = e;
            memcpy(pos, &i, sizeof(i));
            }
        else {
            const uint16_t i = e;
            memcpy(pos, &i, sizeof(i));
            }
        pos += nIndex;
        }
    bqStats[BQS_BYTES] += reply.size();
    CkEntryOptions opts;
    opts.setPriority((unsigned int) -10000000);
    treeProxy[h.iPiece].ballQueryReply(reply.size(), reply.data(), &opts);
    bqStats[BQS_NS_REPLY] += (int64_t)((CkWallTimer() - tStart)*1e9);
}

/// @brief Lower dtNew of this process's particles, as the pass of a piece
/// of another process found them (TreePiece::ballQueryWriteback()), and
/// confirm it to the piece.  Other PEs may lower the same dtNew.
void DataManager::ballQueryDtNew(int n, const char *data)
{
    BallDtNewHeader h;
    memcpy(&h, data, sizeof(h));
#ifdef DTADJUST
    for(int i = 0; i < h.n; i++) {
        BallQueryDtNew l;
        memcpy(&l, data + sizeof(h) + i*sizeof(l), sizeof(l));
        atomicMin(((GravityParticle *)(uintptr_t)l.addr)->dtNew(), l.dtNew);
        }
#endif
    CkEntryOptions opts;
    opts.setPriority((unsigned int) -10000000);
    treeProxy[h.iPiece].ballQueryAck(h.iSeq, &opts);
}

/// @brief Contribute this process's ball query counts (BallQueryStat) to a
/// summing reduction, and reset them.
void DataManager::ballQueryStats(const CkCallback &cb)
{
    int64_t n[BQS_N];
    for(int i = 0; i < BQS_N; i++)
        n[i] = bqStats[i].exchange(0);
    contribute(sizeof(n), n, CkReduction::sum_long, cb);
}

/*
 * Functions from PKDGRAV
 */
void Density(GravityParticle *p, int nSmooth, pqSmoothNode *nnList,
             const SmoothKernel &kernel)
{
	double ih2,r2,rs,fDensity;
	int i;

	ih2 = invH2(p);
	fDensity = 0.0;
	for (i=0;i<nSmooth;++i) {
		double fDist2 = nnList[i].fKey;
		r2 = fDist2*ih2;
		rs = KERNEL(r2, kernel);
		fDensity += rs*nnList[i].p->mass;
		}
	p->fDensity = M_1_PI*sqrt(ih2)*ih2*fDensity; 
	}

int DensitySmoothParams::isSmoothActive(GravityParticle *p) 
{
    return (p->rung >= activeRung && TYPETest(p, iType));
    }
 

void DensitySmoothParams::initSmoothParticle(GravityParticle *p) 
{
    p->fDensity = 0.0;
    }

void DensitySmoothParams::initSmoothCache(GravityParticle *p) 
{
    p->fDensity = 0.0;
    }

void DensitySmoothParams::combSmoothCache(GravityParticle *p1,
					  ExternalSmoothParticle *p2) {
    p1->fDensity += p2->fDensity;
}

/// One-sided kernel sum over p's own neighbours, the SPH density estimate.
void DensitySmoothParams::fcnSmooth(GravityParticle *p,int nSmooth,
				    pqSmoothNode *nnList)
{
	Density(p, nSmooth, nnList, kernel);
	}
