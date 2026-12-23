#ifndef __SMOOTH_H
#define __SMOOTH_H
/*
 * structure for the priority queue.  Also contains information for
 * smooth calculation.
 */
#include <queue>
#include <vector>
#include <map>
#include <chrono>
#include "Compute.h"
#include "State.h"
#include "SimdUtils.h"

/// Relative slop on ball radii squared in the ReSmooth neighbour test, so
/// that the farthest neighbour is found.
const double dSearchEps = 1e-7;

/// Object for priority queue entry.
class pqSmoothNode
{
 public:
    double fKey;	// distance^2 -> place in priority queue
    Vector3D<double> dx; // displacement of this particle
    GravityParticle *p; // pointer to rest of particle data
    
    inline bool operator<(const pqSmoothNode& n) const {
	return fKey < n.fKey;
	}
    };

	
/// Positions and squared search radii of the smooth-active particles of
/// the buckets being walked, for the candidate tests on SIMD lanes.  Bucket
/// b (its index in bucketList, node->startBucket) has the slots base[b] to
/// base[b+1] - 1, one per particle initBucketsSmooth() counted as smooth
/// active; its k-th active particle is in slot base[b] + k, idx[] holds the
/// particle index and count[b] the number added.  Padded so that the last
/// bucket loads whole SIMD blocks.
struct SmoothTargets {
    std::vector<double> x, y, z, r2;
    std::vector<int> idx, base, count;
    /// Slots for nActive[b] particles in each bucket b.
    void layout(const std::vector<int> &nActive) {
        const int nb = nActive.size();
        base.resize(nb + 1);
        count.assign(nb, 0);
        int n = 0;
        for (int b = 0; b < nb; ++b) { base[b] = n; n += nActive[b]; }
        base[nb] = n;
        n += simdDoubleWidth;
        x.assign(n, 0.0); y.assign(n, 0.0); z.assign(n, 0.0); r2.assign(n, -1.0);
        idx.assign(n, 0);
        }
    /// Start bucket b with no active particle.
    void clear(int b) { count[b] = 0; }
    /// Append particle j of bucket b.
    void add(int b, int j, const Vector3D<double> &r, double rr2) {
        const int k = base[b] + count[b]++;
        CkMustAssert(k < base[b + 1], "SmoothTargets: more active particles than counted");
        x[k] = r.x; y[k] = r.y; z[k] = r.z; r2[k] = rr2; idx[k] = j;
        }
};

/// A candidate passes the test on SIMD lanes if its distance squared is
/// within this relative slack of the search radius squared; it is then
/// tested exactly, so the slack only keeps candidates whose distance is
/// rounded differently.
const double dTargetSlack = 1e-8;

/// Object to bookkeep a Bucket Smooth Walk.

class NearNeighborState: public State {
public:
    /// Neighbour lists of the particles iQsFirst on, up to the last in a
    /// bucket with active particles
    CkVec<pqSmoothNode> *Qs; 
    int iQsFirst;
    SmoothTargets targets;
    int nParticlesPending;
    bool started;
    
    /// @param iFirst, iLast range of the particles that may be active
    NearNeighborState(int iFirst, int iLast) {
        iQsFirst = iFirst;
        Qs = new CkVec<pqSmoothNode>[iLast >= iFirst ? iLast - iFirst + 1 : 0];
        }
    /// Neighbour list of particle i
    CkVec<pqSmoothNode> &Q(int i) { return Qs[i - iQsFirst]; }

    void finishBucketSmooth(int iBucket, TreePiece *tp);
    ~NearNeighborState() {
	delete [] Qs; 
        }
};

#include "smoothparams.h"

// XXX so we can access the init function with the Cache unpack
// method.

extern SmoothParams *globalSmoothParams;

/// Per-particle neighbour lists kept by a TreePiece between ReSmooths of
/// unmoved particles (SmoothParams::iNbrs), indexed like myParticles.  A
/// pair takes 2 bytes, or 4 in a piece with more than 65536 distinct
/// neighbours: the index of the neighbour in the piece's table of distinct
/// neighbours (particle and periodic offset).  get() forms dx and
/// fKey again as ReSmoothCompute::bucketCompare() did, so fcnSmooth() gets
/// the list the walk gave it, bit for bit (CHANGA_NBRCHECK in the
/// environment: save() checks this for every list).
class SavedNbrLists
{
 public:
    /// nList particles, nActive of them active in the recording pass
    SavedNbrLists(int nList, int nActive, int bSymmetric, int bPeriodic,
                  Vector3D<cosmoType> fPeriod);
    /// Saves the list of particle i (target) as the walk gave it
    void save(int i, const GravityParticle *target, const pqSmoothNode *nList,
              int n);
    /// The list of particle i, as save() was given it
    void get(int i, const GravityParticle *target,
             std::vector<pqSmoothNode> &out) const;
    int count(int i) const { return nCount[i]; }
    int64_t pairs() const { return bWide ? nbr32.size() : nbr16.size(); }
    int64_t bytes() const;
    /// The indices are 4 bytes: more than 65536 distinct neighbours
    bool wide() const { return bWide; }
    /// The recording pass is over: frees the lookup table and the slack
    void doneSaving();
    /// The first pair of particle i's list
    int64_t first(int i) const { return iFirst[i]; }
    /// The piece's distinct neighbours (particle and periodic offset): how
    /// many, the particle of entry k, and its position with the offset
    int distinct() const { return part.size(); }
    GravityParticle *entry(int k) const { return part[k]; }
    Vector3D<double> entryPosition(int k) const {
        return Vector3D<double>(decode(offset[k]) + part[k]->position);
        }
    /// The entries of the pairs from j on: these, or with wide() wideIndex()
    const uint16_t *index(int64_t j) const { return nbr16.data() + j; }
    const uint32_t *wideIndex(int64_t j) const { return nbr32.data() + j; }
 private:
    int bSymmetric;
    int bPeriodic;
    Vector3D<cosmoType> fPeriod;
    int nActive;
    /// Indices into part, list after list: 2 bytes while part holds at most
    /// 65536 neighbours, then 4 (bWide)
    std::vector<uint16_t> nbr16;
    std::vector<uint32_t> nbr32;
    bool bWide = false;
    std::vector<int64_t> iFirst;  ///< first entry of each particle's list
    std::vector<int> nCount;      ///< length of each particle's list
    std::vector<GravityParticle *> part;  ///< the distinct neighbours,
    std::vector<uint16_t> offset; ///< and their offsets (decodeOffset() code)
    std::vector<uint32_t> slot;   ///< save(): index + 1 into part, 0 = empty
    Vector3D<cosmoType> decode(int iCode) const;
    uint32_t find(GravityParticle *p, int iCode);
    void widen();
};

/// Per-PE wall time in the smooth handlers, reported by Main::divBClean to
/// profile the static cleaning.  Main reads the slots of its own node's PEs
/// directly.  SP_FCN and SP_WRITEBACK run inside SP_WALK or SP_RECV.
enum SmoothProfSlot { SP_WALK, SP_RECV, SP_FCN, SP_FILL, SP_UNPACK,
                      SP_WRITEBACK, SP_FLUSH, SP_START, SP_NSLOT };
const int SMOOTHPROF_MAXPE = 1024;
struct alignas(64) SmoothProfPe { double t[SP_NSLOT]; };
extern SmoothProfPe smoothProf[SMOOTHPROF_MAXPE];

/// Adds its own lifetime to this PE's slot iSlot (none if iSlot < 0).
class SmoothProfTimer {
    int iSlot;
    std::chrono::steady_clock::time_point t0;
 public:
    SmoothProfTimer(int _iSlot) : iSlot(_iSlot),
        t0(std::chrono::steady_clock::now()) {}
    ~SmoothProfTimer() {
        if (iSlot >= 0 && CkMyPe() < SMOOTHPROF_MAXPE)
            smoothProf[CkMyPe()].t[iSlot] += std::chrono::duration<double>(
                std::chrono::steady_clock::now() - t0).count();
        }
};

/// Class to specify density smooth
class DensitySmoothParams : public SmoothParams
{
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
			   pqSmoothNode *nList);
    virtual int isSmoothActive(GravityParticle *p);
    virtual void initSmoothParticle(GravityParticle *p);
    virtual void initTreeParticle(GravityParticle *p) {}
    virtual void postTreeParticle(GravityParticle *p) {}
    virtual void initSmoothCache(GravityParticle *p);
    virtual void combSmoothCache(GravityParticle *p1,
				 ExternalSmoothParticle *p2);
    /// Gather: fcnSmooth() writes only p, so the walks can be shared.
    virtual int bScatter() { return 0; }
    virtual int bShareFcnSmooth() { return bShareWalk; }
 public:
    DensitySmoothParams() {}
    DensitySmoothParams(int _iType, int am) {
	iType = _iType;
	activeRung = am;
	}
    PUPable_decl(DensitySmoothParams);
    DensitySmoothParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);//Call base class
	}
    };

/// @brief The kNN pass of Main::ballSmoothMin(): smooths the particles that
/// a ball gather with params s flagged TYPE_SMOOTHSHORT over their nearest
/// neighbours, with the functions of s.  The rest of the gather's work
/// stands: there is no set-up, and only the flagged particles finish here.
class ShortNbrSmoothParams : public SmoothParams
{
    SmoothParams *s;
    bool bOwns;		///< unpacked here, so s is ours to delete
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
			   pqSmoothNode *nList) {
        s->fcnSmooth(p, nSmooth, nList);
        }
    virtual int isSmoothActive(GravityParticle *p) {
        return TYPETest(p, TYPE_SMOOTHSHORT);
        }
    /// Nothing to set up.  These run on the owner before the walk (fcnSmooth()
    /// may run on any PE of the process), so they point s at this piece.
    virtual void initSmoothParticle(GravityParticle *p) { s->setPiece(tp); }
    virtual void initTreeParticle(GravityParticle *p) { s->setPiece(tp); }
    virtual void postTreeParticle(GravityParticle *p) {
        if(!TYPETest(p, TYPE_SMOOTHSHORT))
            return;
        if(!s->bPostTreeNoop())
            s->postTreeParticle(p);
        TYPEReset(p, TYPE_SMOOTHSHORT);
        }
    /// The flag of a cached copy must not come back with its writeback.
    virtual void initSmoothCache(GravityParticle *p) {
        TYPEReset(p, TYPE_SMOOTHSHORT);
        s->initSmoothCache(p);
        }
    virtual void combSmoothCache(GravityParticle *p1,
				 ExternalSmoothParticle *p2) {
        s->combSmoothCache(p1, p2);
        }
    virtual int bScatter() { return s->bScatter(); }
    virtual int iWritebackRecord() { return s->iWritebackRecord(); }
    virtual int iFillRecord() { return s->iFillRecord(); }
    virtual int bLocalInPlace() { return s->bLocalInPlace(); }
    virtual int bShareFcnSmooth() { return s->bShareFcnSmooth(); }
    virtual int bActiveGasOnly() { return s->bActiveGasOnly(); }
    /// The short particles are centres of the gather: flagged if its
    /// centres are, and this pass changes no TYPE_NbrOfACTIVE flag.
    virtual int bNbrFlagActive() { return s->bNbrFlagActive(); }
    virtual int bPostTreeFlagged() { return s->bNbrFlagActive(); }
 public:
    ShortNbrSmoothParams() : s(NULL), bOwns(false) {}
    ShortNbrSmoothParams(SmoothParams *_s) : s(_s), bOwns(false) {
        iType = s->iType;
        activeRung = s->activeRung;
        bUseBallMax = 0;  // the minimum count wins over the fast-gas limit
        }
    ~ShortNbrSmoothParams() { if(bOwns) delete s; }
    PUPable_decl(ShortNbrSmoothParams);
    ShortNbrSmoothParams(CkMigrateMessage *m) : SmoothParams(m), s(NULL),
                                                bOwns(false) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);//Call base class
        p|s;
        if(p.isUnpacking())
            bOwns = true;
        }
    };

/// @brief A ball gather of only the particles flagged iFlag, with the
/// functions of the gather-only s: the particles that an earlier smooth with
/// s finished stay as they are (no set-up, no post-processing).  Each
/// particle's flag is cleared when it finishes.
class FlagSmoothParams : public SmoothParams
{
    SmoothParams *s;
    bool bOwns;		///< unpacked here, so s is ours to delete
    unsigned int iFlag;
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
			   pqSmoothNode *nList) {
        s->fcnSmooth(p, nSmooth, nList);
        }
    virtual int isSmoothActive(GravityParticle *p) {
        return TYPETest(p, iFlag);
        }
    /// These run on the owner before the walk (fcnSmooth() may run on any
    /// PE of the process), so they point s at this piece.
    virtual void initSmoothParticle(GravityParticle *p) {
        s->setPiece(tp);
        s->initSmoothParticle(p);
        }
    virtual void initTreeParticle(GravityParticle *p) { s->setPiece(tp); }
    virtual void setPiece(TreePiece *t) { tp = t; s->setPiece(t); }
    virtual void postTreeParticle(GravityParticle *p) {
        if(!TYPETest(p, iFlag))
            return;
        if(!s->bPostTreeNoop())
            s->postTreeParticle(p);
        TYPEReset(p, iFlag);
        }
    virtual void initSmoothCache(GravityParticle *p) {
        TYPEReset(p, iFlag);
        s->initSmoothCache(p);
        }
    virtual void combSmoothCache(GravityParticle *p1,
				 ExternalSmoothParticle *p2) {
        s->combSmoothCache(p1, p2);
        }
    virtual int bScatter() { return 0; }
    virtual int iFillRecord() { return s->iFillRecord(); }
    virtual int bShareFcnSmooth() { return s->bShareFcnSmooth(); }
    virtual int bSymmetricWalk() { return s->bSymmetricWalk(); }
    virtual int bDeferSmooth() { return s->bDeferSmooth(); }
    virtual int bActiveGasOnly() { return s->bActiveGasOnly(); }
 public:
    FlagSmoothParams() : s(NULL), bOwns(false), iFlag(0) {}
    FlagSmoothParams(SmoothParams *_s, unsigned int _iFlag)
        : s(_s), bOwns(false), iFlag(_iFlag) {
        CkAssert(!s->bScatter());
        iType = s->iType;
        activeRung = s->activeRung;
        bUseBallMax = s->bUseBallMax;
        nSmoothMax = s->nSmoothMax;
        }
    ~FlagSmoothParams() { if(bOwns) delete s; }
    PUPable_decl(FlagSmoothParams);
    FlagSmoothParams(CkMigrateMessage *m) : SmoothParams(m), s(NULL),
                                            bOwns(false), iFlag(0) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);//Call base class
        p|s;
        p|iFlag;
        if(p.isUnpacking())
            bOwns = true;
        }
    };

/// @brief Part of a walk shared with another PE that needs the caches: the
/// owner of the bucket does it after the shared part.
struct SmoothFrontierItem {
    GenericTreeNode *node;  ///< remote bucket, or parent of a missing child
    int iChild;             ///< -1: the remote bucket node; else the child
    int chunk;
    int reqID;
};

/// One neighbour of a list, as the check of a ball query compares them
struct BallQueryNbr {
    int64_t iOrder;
    double fKey;
    Vector3D<double> dx;
    bool operator==(const BallQueryNbr &o) const {
        return iOrder == o.iOrder && fKey == o.fKey && dx.x == o.dx.x
            && dx.y == o.dx.y && dx.z == o.dx.z;
        }
    bool operator<(const BallQueryNbr &o) const {
        if(iOrder != o.iOrder) return iOrder < o.iOrder;
        if(fKey != o.fKey) return fKey < o.fKey;
        if(dx.x != o.dx.x) return dx.x < o.dx.x;
        if(dx.y != o.dx.y) return dx.y < o.dx.y;
        return dx.z < o.dx.z;
        }
};

/// State of a bucket in a pass with a ball query (BallQueryState::bucket)
enum BallQueryBucket {
    BQ_WALK = 0,   ///< not in the query: the walk fetches from other processes
    BQ_QUERY,      ///< in the query: the walk skips other processes' nodes
    BQ_REWALK      ///< check: walked again with those nodes after the query
};

/// The particles of one reply to a ball query
struct BallQueryCopies {
    int iNode;      ///< the process they are from
    int n;
    GravityParticle *parts;
    extraSPHData *extra;
    /// A pass that lowers dtNew of its neighbours: each particle's address
    /// in its process and the dtNew it came with
    std::vector<uint64_t> addr;
    std::vector<double> dtNew;
};

/// @brief What a piece keeps of its ball query (TreePiece::ballQueryStart())
/// until the pass ends.
struct BallQueryState {
    int iSeq;       ///< echoed by the replies
    /// Replies not yet in; at the end of the walk, the processes that have
    /// not confirmed their particles' new dtNew
    int nPending;
    int bCheck;     ///< compare the lists with the walk's
    int bDtNew;     ///< SmoothParams::bBallQueryDtNew()
    int bTooBig;    ///< a process had more particles than a reply may hold
    double tStart;  ///< wall time when the query was sent
    std::vector<char> msg;      ///< the query, for processes that replies name
    std::vector<char> asked;    ///< per process: the query has gone to it
    std::vector<int> buckets;   ///< the buckets of the query
    std::vector<char> bucket;   ///< per bucket, a BallQueryBucket
    std::vector<BallQueryCopies> replies;
    /// Check: the lists the query gave, by particle index
    std::map<int, std::vector<BallQueryNbr> > lists;
    ~BallQueryState() {
        for(BallQueryCopies &r : replies) {
            delete[] r.parts;
            delete[] r.extra;
            }
        }
};

/// Super class for Smooth and Resmooth computation.
class SmoothCompute : public Compute
{
 protected:
    TreePiece *tp;

 public:
    SmoothParams *params;
    /// Per bucket of the piece, a BallQueryBucket; NULL without a ball query
    const char *bqBucket;
    /// rank of the PE that owns the walk (a shared walk runs on other ranks)
    int ownerRank;
    /// set in a copy that walks for the owner on another PE: what needs
    /// the caches goes here instead of being requested
    std::vector<SmoothFrontierItem> *frontier;
    /// false in such a copy: the owner's Compute deletes params
    bool bOwnsParams;

    SmoothCompute(TreePiece *_tp, SmoothParams *_params) : Compute(Smooth){
	params = _params;
	// XXX Assign to global pointer: not thread safe
	globalSmoothParams = params;
        tp = _tp;       // needed in getNewState()
	params->tp = tp;
	ownerRank = CkMyRank();
	frontier = NULL;
	bOwnsParams = true;
	bqBucket = NULL;
	}
    bool deferMissingChild(GenericTreeNode *parent, int which, int chunk,
                           int reqID) {
	if(frontier == NULL)
	    return false;
	frontier->push_back({parent, which, chunk, reqID});
	return true;
	}
    ~SmoothCompute() { //delete state;
      // delete params;
    }

    virtual 
      void bucketCompare(TreePiece *tp,
			 GravityParticle *p,  // Particle to test
			 GenericTreeNode *node, // bucket
			 GravityParticle *particles, // local particle data
			 Vector3D<double> offset,
			 State *state
			 ) = 0;

    int doWork(GenericTreeNode *node,
	       TreeWalk *tw,
	       State *state,
	       int chunk,
	       int reqID,
	       bool isRoot, 
	       bool &didcomp, int awi);
    void reassoc(void *ce, int ar, Opt *o);    
    void nodeMissedEvent(int reqID, int chunk, State *state, TreePiece *tp);
    


};

/// Class for computation over k nearest neighbors.
class KNearestSmoothCompute : public SmoothCompute 
{
    int nSmooth;
    // limit small smoothing lengths
    int iLowhFix;
    // smoothing to gravitational softening ratio limit
    double dfBall2OverSoft2;
    
public:
    
    KNearestSmoothCompute(TreePiece *_tp, SmoothParams *_params, int nSm,
			  int iLhF, double dfB2OS2)
       : SmoothCompute(_tp, _params){
         nSmooth = nSm;
	 iLowhFix = iLhF;
	 dfBall2OverSoft2 = dfB2OS2;
         }
    ~KNearestSmoothCompute() { //delete state;
	if(bOwnsParams) delete params;
    }

    void bucketCompare(TreePiece *tp,
		       GravityParticle *p,  // Particle to test
		       GenericTreeNode *node, // bucket
		       GravityParticle *particles, // local particle data
		       Vector3D<double> offset,
                       State *state
		       ) ;
	    
    void initSmoothPrioQueue(int iBucket, State *state) ;
    int openCriterion(TreePiece *ownerTP, GenericTreeNode *node, int reqID, State *state);
    void startNodeProcessEvent(State *state){ }
    void finishNodeProcessEvent(TreePiece *owner, State *state){ }
    void nodeRecvdEvent(TreePiece *owner, int chunk, State *state, int bucket);
    void recvdParticlesFull(GravityParticle *egp,int num,int chunk,
			int reqID,State *state, TreePiece *tp,
			Tree::NodeKey &remoteBucket);
    void walkDone(State *state) ;

    // this function is used to allocate and initialize a new state object
    // these operations were earlier carried out in the constructor of the
    // class.
    State *getNewState(int d1);
    // Unused.
    State *getNewState(int d1, int d2) {return 0;}
    State *getNewState() {return 0;}
    };

/// Object to bookkeep a Bucket ReSmooth Walk.  This could be merged
/// with the standard smooth if we changed that to using push_heap()
/// and pop_heap()

class ReNearNeighborState: public State {
public:
    /// Neighbour lists of the particles iQsFirst on, up to the last in a
    /// bucket with active particles
    CkVec<pqSmoothNode> *Qs;
    int iQsFirst;
    std::vector<double> currentFBall2; ///< per-particle shrinking search radius^2 for nSmoothMax cap
    SmoothTargets targets;
    /// capacity reserved for a neighbour list at its first entry: the last
    /// finished list + 1/8, so lists rarely regrow by doubling
    size_t nReserve;
    int nParticlesPending;
    bool started;
    /// particles whose fcnSmooth() runs after the walk (bDeferSmooth())
    std::vector<int> iDeferred;
    /// @param iFirst, iLast range of the particles that may be active
    ReNearNeighborState(int iFirst, int iLast) {
	const int n = iLast >= iFirst ? iLast - iFirst + 1 : 0;
	iQsFirst = iFirst;
	Qs = new CkVec<pqSmoothNode>[n];
	currentFBall2.resize(n, 0.0);
	nReserve = 0;
	}
    /// Neighbour list of particle i
    CkVec<pqSmoothNode> &Q(int i) { return Qs[i - iQsFirst]; }
    /// Search radius squared of particle i
    double &fBall2(int i) { return currentFBall2[i - iQsFirst]; }
    void finishBucketSmooth(int iBucket, TreePiece *tp);
    void smoothDeferred(TreePiece *tp);
    ~ReNearNeighborState() { delete [] Qs; }
};

/// @brief Class for computation over a set smoothing length
class ReSmoothCompute : public SmoothCompute 
{
    
public:
    ReSmoothCompute(TreePiece *_tp, SmoothParams *_params) : SmoothCompute(_tp, _params){}

    ~ReSmoothCompute() { //delete state;
	if(bOwnsParams) delete params;
    }

    void bucketCompare(TreePiece *tp,
		       GravityParticle *p,  // Particle to test
		       GenericTreeNode *node, // bucket
		       GravityParticle *particles, // local particle data
		       Vector3D<double> offset,
                       State *state
		       ) ;
	    
    int openCriterion(TreePiece *ownerTP, GenericTreeNode *node, int reqID, State *state);
    void startNodeProcessEvent(State *state){ }
    void finishNodeProcessEvent(TreePiece *owner, State *state){ }
    void nodeRecvdEvent(TreePiece *owner, int chunk, State *state, int bucket);
    void recvdParticlesFull(GravityParticle *egp,int num,int chunk,
			int reqID,State *state, TreePiece *tp,
			Tree::NodeKey &remoteBucket);
    void walkDone(State *state) ;

    // this function is used to allocate and initialize a new state object
    // these operations were earlier carried out in the constructor of the
    // class.
    State *getNewState(int d1);
    /// @brief default implementation
    State *getNewState(int d1, int d2) {return 0;}
    /// @brief default implementation
    State *getNewState() {return 0;}
    };

/// Computation over "inverse" nearest neighbors.
class MarkSmoothCompute : public SmoothCompute 
{
    
public:
    MarkSmoothCompute(TreePiece *_tp, SmoothParams *_params) : SmoothCompute(_tp, _params){}

    ~MarkSmoothCompute() { //delete state;
	if(bOwnsParams) delete params;
    }

    void bucketCompare(TreePiece *tp,
		       GravityParticle *p,  // Particle to test
		       GenericTreeNode *node, // bucket
		       GravityParticle *particles, // local particle data
		       Vector3D<double> offset,
                       State *state
		       ) ;
	    
    int openCriterion(TreePiece *ownerTP, GenericTreeNode *node, int reqID, State *state);
    void startNodeProcessEvent(State *state){ }
    void finishNodeProcessEvent(TreePiece *owner, State *state){ }
    void nodeRecvdEvent(TreePiece *owner, int chunk, State *state, int bucket);
    void recvdParticlesFull(GravityParticle *egp,int num,int chunk,
			int reqID,State *state, TreePiece *tp,
			Tree::NodeKey &remoteBucket);
    void walkDone(State *state) ;

    // this function is used to allocate and initialize a new state object
    // these operations were earlier carried out in the constructor of the
    // class.
    State *getNewState(int d1, int d2) {return 0;}
    State *getNewState(int d1);
    State *getNewState() {return 0;}
    };

/// Object to bookkeep a Bucket MarkSmooth Walk.

class MarkNeighborState: public State {
public:
    int nParticlesPending;
    bool started;
    MarkNeighborState(int nParts) {}
    void finishBucketSmooth(int iBucket, TreePiece *tp);
    ~MarkNeighborState() {}
};

#include "Opt.h"

/// @brief action optimization for the smooth walk.
class SmoothOpt : public Opt{
  public:
  SmoothOpt() : Opt(Local){
    // don't need to open
    // these nodes are your concern
    action_array[0][Internal] = DUMP;
    action_array[0][Bucket] = DUMP;

    action_array[0][Boundary] = DUMP; 
    action_array[0][NonLocal] = DUMP; 
    action_array[0][NonLocalBucket] = DUMP;	
    action_array[0][Cached] = DUMP;	
    action_array[0][CachedBucket] = DUMP;

    action_array[0][Empty] = DUMP;
    action_array[0][CachedEmpty] = DUMP;
    action_array[0][Top] = ERROR;
    action_array[0][Invalid] = ERROR;
    //--------------
    // need to open node
    // local data
    action_array[1][Internal] = KEEP;
    action_array[1][Bucket] = KEEP_LOCAL_BUCKET;
    action_array[1][Boundary] = KEEP;

    // remote data
    action_array[1][NonLocal] = KEEP;
    action_array[1][NonLocalBucket] = KEEP_REMOTE_BUCKET;
    action_array[1][CachedBucket] = KEEP_REMOTE_BUCKET;
    action_array[1][Cached] = KEEP;

    // discard
    action_array[1][Empty] = DUMP;
    action_array[1][CachedEmpty] = DUMP;
    action_array[1][Top] = ERROR;
    action_array[1][Invalid] = ERROR;
  }

};

/* return 1/(h_smooth)^2 for a particle */
inline
double invH2(GravityParticle *p) 
{
    return 4.0/(p->fBall*p->fBall);
    }

/**
 * @brief kernelOptimized is an optimized kernel for SPH, with different form for different nsmooth
 *
 * This kernel is explained and defined in Wissing et al. (2025).  The kernel
 * is a linear combination of several positive definite kernels, 
 * which coeffecients have been optimized to give the best result for the gresho chan vortex
 * r = |dx|/H
 * And for us, H = 2*h_smooth
 *
 * Includes a correction for self-interactions.
 * Which give density of 1 for a glass relaxed with the kernel. 
 *
 * NOTE: this kernel should not be called for r > 1
 * @param ar2 = (|dx|/h)^2 = (2r)^2
 * @return (pi h^3) W
 */
#if OPTIMIZEDKERNEL == 1
template <class T>
inline T kernelOptimized(T ar2, const SmoothKernel &kernel)
{
    const double norm = kernel.norm;
    const double c0 = kernel.c0, c1 = kernel.c1, c2 = kernel.c2;
    const double c3 = kernel.c3, c4 = kernel.c4, c5 = kernel.c5;
    const double c6 = kernel.c6, c7 = kernel.c7, c8 = kernel.c8;
    T au = sqrt(ar2*0.25);
    T w = norm*(1+au*(au*(c0+au*(c1+au*(c2+au*(c3+au*(c4+au*(c5+au*(c6+au*(c7+c8*au))))))))));
    // Self term with the glass correction; zero outside the support.
    w = select(ar2 <= 0.0, T(kernel.norm*kernel.Wzero), w);
    return select(ar2 >= 4.0, T(0.0), w);
}

/// Scaled gradient of the selected optimized SPH polynomial.
template <class T>
inline T dkernelOptimized(T ar2, const SmoothKernel &kernel)
{
    const double norm = kernel.norm;
    const double *dc = kernel.dc;
    T au = sqrt(ar2*0.25);
    return (norm/4.)*(dc[0]+au*(dc[1]+au*(dc[2]+au*(dc[3]+au*(dc[4]+au*(dc[5]+au*(dc[6]+au*(dc[7]+dc[8]*au))))))));
}

/// 2 d(DKERNEL)/d(ar2), the radial part of the kernel Hessian.
template <class T>
inline T ddkernelOptimized(T ar2, const SmoothKernel &kernel)
{
    const double norm = kernel.norm;
    const double *ddc = kernel.ddc;
    const auto atZero = ar2 <= 0.0;
    T au = sqrt(select(atZero, T(4.0), ar2)*0.25);
    /* DKERNEL = (norm/4) P(u), so 2 dDKERNEL/dar2 = (norm/16) P'(u)/u. */
    return select(atZero, T(0.0),
                  T((norm/16.)*(ddc[0]/au+ddc[1]+au*(ddc[2]+au*(ddc[3]+au*(ddc[4]+au*(ddc[5]+au*(ddc[6]+ddc[7]*au))))))));
}

#endif

/**
 * @brief kernelWendland is a scaled version of the C4 Wendland SPH kernel
 *
 * This kernel is explained and defined in Dehnen & Aly (2012).  The kernel
 * is defined as:
 *  W(r) = (495/(32 pi H^3)) (1-r)^6 (1 + 6r + (35/3)r^2 )    for r < 1
 * for r = |dx|/H
 * And for us, H = 2*h_smooth
 *
 * Also includes a correction for self-interactions. N.B. For small
 * configured neighbor counts this correction does not work well; therefore,
 * the value uses M4 smoothing when param.nSmooth < 32.
 *
 * NOTE: this kernel should not be called for r > 1
 * @param ar2 = (|dx|/h)^2 = (2r)^2
 * @return (pi h^3) W
 */
#if OPTIMIZEDKERNEL != 1 && WENDLAND == 1
template <class T>
inline T kernelWendland(T ar2, const SmoothKernel &kernel)
{    
    if (kernel.useM4)
    {
        T ak = 2.0 - sqrt(ar2);
        return select(ar2 < 1.0, T(1.0 - 0.75*ak*ar2), T(0.25*ak*ak*ak));
    }
    T au = sqrt(ar2*0.25);
    T ak = 1-au;
    ak = ak*ak*ak;
    ak = ak*ak;
    ak = (495/32./8.)*ak*(1+6*au+(35/3.)*au*au);
    /* Dehnen & Aly 2012 correction */
    return select(ar2 <= 0, T((495/32./8.)*kernel.Wzero), ak);
	}
#endif

/**
 * @brief dkernelWendland returns a scaled gradient of Wendland SPH kernel
 * 
 * This returns the gradient of the Wendland C4 Kernel (see Dehnen & Aly 2012),
 * scaled by a factor.  The gradient is defined by:
 *  gradW(r) = -(7*495/(3*32*2*pi*h^4)) r (1-r)^5 (1+5r) dxHat
 * where dxHat is the unit vector pointing between 2 particles
 * r = |dx|/2h
 * dx is the particle separation (vector)
 * 
 * @param ar2
 * @return (pi h^5/|dx|^2) (dx.dot.gradW)
 */
template <class T>
inline T dkernelWendland(T ar2)
{
    T adk;
    T _a2,au = sqrt(ar2*0.25);                     
    adk = 1-au;                                         
    _a2 = adk*adk;                                      
    adk = (-495/32.*7./3./4.)*_a2*_a2*adk*(1+5*au);        
    return adk;
	}
/**
 * @brief ddkernelWendland: 2 d(DKERNEL)/d(ar2) of the Wendland C4 kernel.
 * DKERNEL = K (1-u)^5 (1+5u) with u = sqrt(ar2)/2, and d/du of it is
 * -30 K u (1-u)^4, so 2 dDKERNEL/dar2 = -7.5 K (1-u)^4.
 */
template <class T>
inline T ddkernelWendland(T ar2)
{
    T au = sqrt(ar2*0.25);
    T a1 = 1-au;
    return (495/32.*7./3./4.)*7.5*(a1*a1)*(a1*a1);
	}

/// x^n for the M6 pieces: pow for scalars (unchanged results), products for
/// SIMD lanes, where pow would be evaluated lane by lane.
template <int n, class T>
inline T powM6(T x) {
    if constexpr (std::is_same<T, double>::value) return pow(x, n);
    else {
        T y = x;
        for (int i = 1; i < n; ++i) y *= x;
        return y;
    }
}

/**
 * @brief kernelWendlandC2 is a scaled version of the C2 Wendland SPH kernel
 *
 * See Dehnen & Aly (2012):
 *  W(r) = (21/(2 pi H^3)) (1-r)^4 (1 + 4r)    for r < 1
 * for r = |dx|/H, H = 2*h_smooth, with their self-contribution correction.
 *
 * @param ar2 = (|dx|/h)^2 = (2r)^2
 * @return (pi h^3) W
 */
#if WENDLANDC2 == 1
inline double kernelWendlandC2(double ar2, const SmoothKernel &kernel)
{
    if (ar2 <= 0) return (21/16.)*kernel.Wzero; /* Dehnen & Aly 2012 correction */
    if (ar2 >= 4.0) return 0.0;
    double au = sqrt(ar2*0.25);
    double a1 = 1-au;
    return (21/16.)*(a1*a1)*(a1*a1)*(1+4*au);
}
#endif

/**
 * @brief dkernelWendlandC2 returns a scaled gradient of the Wendland C2 kernel
 *
 *  gradW(r) = -(21*20/(2 pi H^5)) (1-r)^3 dx
 *
 * @param ar2 = (|dx|/h)^2
 * @return (pi h^5/|dx|^2) (dx.dot.gradW)
 */
inline double dkernelWendlandC2(double ar2)
{
    double au = sqrt(ar2*0.25);
    double a1 = 1-au;
    return (-105/16.)*a1*a1*a1;
}

/**
 * @brief ddkernelWendlandC2: 2 d(DKERNEL)/d(ar2) of the Wendland C2 kernel.
 * DKERNEL = -(105/16) (1-u)^3 with u = sqrt(ar2)/2, so
 * 2 dDKERNEL/dar2 = (315/64) (1-u)^2/u.
 */
template <class T>
inline T ddkernelWendlandC2(T ar2)
{
    const auto atZero = ar2 <= 0;
    T au = sqrt(select(atZero, T(4.0), ar2)*0.25);
    T a1 = 1-au;
    return select(atZero, T(0.0), T((315/64.)*a1*a1/au));
}

/**
 * @brief kernelM6 returns a scaled version of the M6 quintic spline kernel.
 * 
 * This kernel is outlined in e.g. Dehnen & Aly 2012.  The kernel is defined as:
 *      W(r) = A (1-r)^5   (for r < 2/3)
 *      W(r) = A [(1-r)^5 - 6(2/3-r)^5]   (for r < 2/3)
 *      W(r) = A [(1-r)^5 - 6(2/3-r)^5 + 15(1/3-r)^5]   (for r < 1/3)
 *      W(r) = 0 (for r > 1)
 * Where:
 *      r = |dx|/H
 *      A = 3^7/(40 pi H^3))
 * And for us, H = 2*h_smooth
 * 
 * @param ar2 = (|dx|/h)^2 = (2r)^2
 * @return (pi h^3) W
 */
template <class T>
inline T kernelM6(T ar2) {
    T r = 0.5 * sqrt(ar2);
    if constexpr (std::is_same<T, double>::value) {
        // Sanity checks
        CkAssert(r >= 0.0);
        CkAssert(r <= 1.0000001);
    }
    T w = powM6<5>(1. - r);
    T w2 = w + -6. * powM6<5>(2./3. - r);
    T w3 = w2 + 15. * powM6<5>(1./3. - r);
    w = select(r < 1./3., w3, select(r < 2./3., w2, w));
    return 6.834375 * w;
}

/**
 * @brief dkernelM6 returns a scaled gradient of the M6 quintic spline kernel.
 * 
 * This kernel is outlined in e.g. Dehnen & Aly 2012.
 * Using the definitions:
 *      r = |dx|/H
 *      H = 2 * h
 * dkernelM6 returns a scalar equal to (pi h^5/|dx|^2) * (dx.dot.gradW), where
 * gradW is the gradient of the kernel W.
 * @param ar2 = (|dx|/h)^2 = (2r)^2
 * @return (pi h^5/|dx|^2) * (dx.dot.gradW)
 */
template <class T>
inline T dkernelM6(T ar2) {
    T r = 0.5 * sqrt(ar2);
    if constexpr (std::is_same<T, double>::value) {
        // Sanity checks
        CkAssert(r >= 0.0);
        CkAssert(r <= 1.0000001);
    }
    T dw = -5. *  powM6<4>(1. - r);
    T dw2 = dw + 30. * powM6<4>(2./3. - r);
    T dw3 = dw2 + -75. * powM6<4>(1./3. - r);
    dw = select(r < 1./3., dw3, select(r < 2./3., dw2, dw));
    // At r = 0 the scaled gradient vanishes; avoid 0/0.
    const auto atZero = (r == 0.);
    dw = select(atZero, T(0.0), dw);
    r = select(atZero, T(1.0), r);
    dw /= r;
    // Normalize by 3^7/(32*40)
    dw *= 1.70859375;
    return dw;
}

/**
 * @brief ddkernelM6: 2 d(DKERNEL)/d(ar2) of the M6 quintic spline.
 * DKERNEL = A g(r)/r with r = sqrt(ar2)/2, so 2 dDKERNEL/dar2 = A (g' r - g)/(4 r^3).
 */
template <class T>
inline T ddkernelM6(T ar2) {
    const auto atZero = ar2 <= 0.0;
    T r = 0.5 * sqrt(select(atZero, T(1.0), ar2));
    T g = -5. * powM6<4>(1. - r);
    T dg = 20. * powM6<3>(1. - r);
    T g2 = g + 30. * powM6<4>(2./3. - r);
    T dg2 = dg + -120. * powM6<3>(2./3. - r);
    T g3 = g2 + -75. * powM6<4>(1./3. - r);
    T dg3 = dg2 + 300. * powM6<3>(1./3. - r);
    g = select(r < 1./3., g3, select(r < 2./3., g2, g));
    dg = select(r < 1./3., dg3, select(r < 2./3., dg2, dg));
    return select(atZero, T(0.0), T(1.70859375 * (dg * r - g) / (4. * r * r * r)));
}

/* Standard M_4 Kernel */
/**
 * @brief kernelM4 is a scaled version of the standard M4 cubic SPH kernel
 * 
 * This returns a scaled version of the standard SPH kernel (W) of Monaghan 1992
 * The kernel W(q) is defined as:
 *  W(q) = (1/(pi h^3)) (1 - 1.5q^2 + 0.75q^3)       for 0 < q < 1
 *  W(q) = (1/(4 pi h^3)) (2 - q)^3                  for 1 < q < 2
 * for q = |dx|/h
 * 
 * NOTE: This function returns a scaled version of W(q)
 * @param ar2 = q^2 = (|dx|/h)^2
 * @return (pi h^3) W
 */
template <class T>
inline T kernelM4(T ar2)
{
    T ak = 2.0 - sqrt(ar2);
    return select(ar2 < 1.0, T(1.0 - 0.75*ak*ar2), T(0.25*ak*ak*ak));
    }
/**
 * @brief dkernelM4 returns a scaled gradient of the M4 SPH kernel.
 * 
 * This returns a scaled version of the gradient of the Monaghan 1992 kernel
 * The kernel gradient gradW is defined as:
 *  gradW(q) = (1/(pi h^5)) (-3 + 9q/4) dx            for 0 < q < 1
 *  gradW(q) = -(1/(pi h^5)) (3/4) [(2-q)^2 /q] dx    for 1 < q < 2
 * For q = |dx|/h and dx is the particle separation (a vector)
 * NOTE: This function returns a scaled (and scalar) version of gradW
 * 
 * @param ar2 = q^2 = (|dx|/h)^2
 * @return (pi h^5/|dx|^2) (dx.dot.gradW)
 */
template <class T>
inline T dkernelM4(T ar2)
{
    T adk = sqrt(ar2);
    // The outer piece divides by q; keep it finite in the inner lanes.
    T adkOuter = select(ar2 < 1.0, T(1.0), adk);
    return select(ar2 < 1.0, T(-3 + 2.25*adk),
                  T(-0.75*(2.0-adkOuter)*(2.0-adkOuter)/adkOuter));
    }
/**
 * @brief ddkernelM4: 2 d(DKERNEL)/d(ar2) of the M4 kernel: 2.25/q inside,
 * 0.75 (4 - q^2)/q^3 outside (both 2.25 at q = 1).
 */
template <class T>
inline T ddkernelM4(T ar2)
{
    const auto atZero = ar2 <= 0.0;
    T q = sqrt(select(atZero, T(1.0), ar2));
    return select(atZero, T(0.0),
                  select(ar2 < 1.0, T(2.25/q), T(0.75*(4.0 - ar2)/(q*ar2))));
    }

/**
 * @brief KERNEL returns a scaled version of the standard SPH kernel
 * 
 * This function is a wrapper around the various implemented SPH kernels.  
 * Kernels are chosen at compile time.
 * @param ar2 = q^2 = (|dx|/h)^2 for q = |dx|/h and dx is the particle 
 *  separation (a vector)
 * @param kernel data and self correction prepared from param.nSmooth
 * @return KERNEL = (pi h^3) W
 * T is double or SimdDouble (several neighbours at once).
 */
template <class T>
inline enableIfReal<T> KERNEL(T ar2, const SmoothKernel &kernel) {
#if OPTIMIZEDKERNEL == 1
  return kernelOptimized(ar2, kernel);
#elif WENDLAND == 1
  return kernelWendland(ar2, kernel);
#elif WENDLANDC2 == 1
  return kernelWendlandC2(ar2, kernel);
#elif M6KERNEL == 1
    return kernelM6(ar2);
#elif M4KERNEL == 1
    return kernelM4(ar2);
#else
    #error No available kernel selected.
#endif //KERNEL
}

/**
 * @brief DKERNEL returns a scaled gradient of the SPH kernel.
 * 
 * This function is a wrapper around the various implemented SPH kernels.  
 * Kernels are chosen at compile time.
 * @param ar2 = q^2 = (|dx|/h)^2 for q = |dx|/h and dx is the particle 
 *  separation (a vector)
 * @return DKERNEL = (pi h^5/|dx|^2) (dx.dot.gradW)  which is another way of
 * saying:  gradW = (1/(pi h^5)) DKERNEL * dx
 */
template <class T>
inline enableIfReal<T> DKERNEL(T ar2, const SmoothKernel &kernel) {
#if OPTIMIZEDKERNEL == 1
  return dkernelOptimized(ar2, kernel);
#elif WENDLAND == 1
  return dkernelWendland(ar2);
#elif WENDLANDC2 == 1
  return dkernelWendlandC2(ar2);
#elif M6KERNEL == 1
    return dkernelM6(ar2);
#elif M4KERNEL == 1
    return dkernelM4(ar2);
#else
    #error No available kernel selected.
#endif //KERNEL
}

/**
 * @brief DDKERNEL returns 2 d(DKERNEL)/d(ar2), the radial part of the kernel
 * Hessian (ISPH stiffness time step):
 *  grad grad W = (1/(pi h^5)) (DKERNEL I + DDKERNEL dx dx / h^2)
 * @param ar2 = q^2 = (|dx|/h)^2
 * T is double or SimdDouble.
 */
template <class T>
inline enableIfReal<T> DDKERNEL(T ar2, const SmoothKernel &kernel) {
#if OPTIMIZEDKERNEL == 1
  return ddkernelOptimized(ar2, kernel);
#elif WENDLAND == 1
  return ddkernelWendland(ar2);
#elif WENDLANDC2 == 1
  return ddkernelWendlandC2(ar2);
#elif M6KERNEL == 1
    return ddkernelM6(ar2);
#elif M4KERNEL == 1
    return ddkernelM4(ar2);
#else
    #error No available kernel selected.
#endif //KERNEL
}
#endif
