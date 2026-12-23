#ifndef __SMOOTHPARAMS_H
#define __SMOOTHPARAMS_H

#include "SmoothKernel.h"
class pqSmoothNode;
class TreePiece;
class SavedNbrLists;

/// The record each particle of a smooth fill or writeback is sent as
/// (CacheInterface.h): the whole particle, or only the fields one pass
/// reads (fill) or its combine reads (writeback).
enum SmoothRecord {
    SR_FULL = 0,      ///< ExternalSmoothParticle
    SR_CLEAN = 1,     ///< CompactSmoothFill / CompactSmoothWriteback
    SR_PREFORCE = 2,  ///< PreForceFill
    SR_PRESSURE = 3,  ///< PressureFill / PressureWriteback
    SR_DTNEW = 4      ///< DtNewWriteback
};

/// The pre-force and pressure passes send their own records unless a build
/// option makes them read fields those records do not carry.
#if !defined(SPIN) && !defined(CORRPARTITION_ENTROPY_CLEANING) \
    && !defined(CHECKQUALITY) && !defined(PHYSVISC) \
    && !defined(DIFFUSIONPRICE) && !defined(FEEDBACKDIFFLIMIT) \
    && !defined(CORR_MARK_CHECK)
#define SPH_PASS_RECORDS
#endif

/// @brief A base class from which parameters for all smooth
/// operations can be derived.
class SmoothParams : public PUP::able
{
 public:
    int iType;          ///< Particle type to smooth over;  "TreeActive"
    int activeRung;     ///< Currently active rung
    TreePiece *tp;
    int bUseBallMax;    ///< limit fBall growth for bFastGas
    int nSmoothMax;     ///< max neighbor cap in ReSmooth heap; 0 = uncapped
    /// ReSmooth only: a particle whose ball holds fewer neighbours is not
    /// smoothed; it is flagged TYPE_SMOOTHSHORT, counted, and smoothed by a
    /// kNN pass over this many nearest (Main::ballSmoothMin()); 0 = off
    int nSmoothMinBall;
    /// ReSmooth only: 1 = save each particle's neighbour list during the
    /// walk and keep the cached copies of other processes' buckets as
    /// ghosts, 2 = use the saved lists instead of a walk (particles unmoved,
    /// neighbours read in place or from the ghosts)
    int iNbrs;
    SmoothKernel kernel; ///< Prepared from configured param.nSmooth
    /// Bucket walks may be shared among idle PEs of the process (CkLoop)
    int bShareWalk;
    /// Passes that have their own fill and writeback records send them
    /// (iFillRecord(), iWritebackRecord()) instead of whole particles
    int bPassRecords;
    /// ReSmooth only, > 0: a piece with at most this many active particles
    /// asks each other process once for the neighbours inside their balls
    /// (TreePiece::ballQueryStart()) instead of fetching nodes and buckets
    int nBallQuery;
    /// A pass with bScatter() that writes nothing to a neighbour but a
    /// lower dtNew: a ball query returns these to the neighbour's process
    virtual int bBallQueryDtNew() { return 0; }
    /// Each ball query is checked against the walk's neighbour lists
    int bBallQueryCheck;
    /// Most particles in one reply to a ball query: a piece that would get
    /// more walks its buckets as without the query
    int nBallQueryReply;
    /// Function to apply to smooth particle and neighbors
    virtual void fcnSmooth(GravityParticle *p, int nSmooth, pqSmoothNode *nList) = 0;
    /// initSmoothParticle() may wait until just before the particle's own
    /// fcnSmooth() (nothing adds to what it sets), and there is no
    /// initTreeParticle(): the replays need no sweep before the lists
    virtual int bInitInPlace() { return 0; }
    /// fcnSmooth() of the particles iFirst to iLast of piece tp over their
    /// saved lists s in one call, with initSmoothParticle() if
    /// bInitInPlace(); false if the pass has no such form
    virtual bool fcnSmoothSavedRange(TreePiece *tp, const SavedNbrLists &s,
                                     int iFirst, int iLast) { return false; }
    /// Particle is doing a neighbor search
    virtual int isSmoothActive(GravityParticle *p) = 0;
    /// initialize particles to be smoothed
    virtual void initSmoothParticle(GravityParticle *p) = 0;
    /// initialize particles in tree but not smoothed
    virtual void initTreeParticle(GravityParticle *p) = 0;
    /// calculation on all tree particles after all walks are done
    virtual void postTreeParticle(GravityParticle *p) = 0;
    /// @brief initialize particles as they come into the cache
    /// @param p pointer to incoming particle data from remote processor
    virtual void initSmoothCache(GravityParticle *p) = 0;
    /// @brief combine cache copy with home particle
    /// @param p1 pointer to "home" particle data
    /// @param p2 pointer to particle data being flushed back from a
    /// remote treepiece.
    ///
    /// This method enables commutative/associative operations to be
    /// performed on remote data by combining data accumulated by a
    /// remote processor in p2 with the data on the home particle, p1.
    /// Any accumulators used in this function should be initialized
    /// in initSmoothCache() to avoid double counting.
    virtual void combSmoothCache(GravityParticle *p1,
				 ExternalSmoothParticle *p2) = 0;
    /// @brief Does fcnSmooth() write to the neighbours as well as to p?
    ///
    /// If not, cached copies are not written back.
    virtual int bScatter() { return 1; }
    /// The record (SmoothRecord) the cached copies are written back as;
    /// combSmoothCache must read nothing else than it carries.
    virtual int iWritebackRecord() { return SR_FULL; }
    /// The record (SmoothRecord) a fill sends of each particle; the walk,
    /// fcnSmooth and initSmoothCache must read nothing else from cached
    /// copies.
    virtual int iFillRecord() { return SR_FULL; }
    /// @brief Can buckets of other ranks on this node be used in place
    /// instead of through the cache?  Only if fcnSmooth() does not write to
    /// the neighbours, or only adds to them atomically.
    virtual int bLocalInPlace() { return !bScatter(); }
    /// @brief The set-up of the particles (initSmoothParticle(),
    /// initTreeParticle()) writes what other ranks' walks write in place:
    /// the walks start after every piece has set up.
    virtual int bSetupBarrier() { return 0; }
    /// @brief Shared walks (bShareWalk) may also run walkDone(), and so
    /// fcnSmooth(), on the helper PE.  fcnSmooth() must write only p and
    /// its members must not change.
    virtual int bShareFcnSmooth() { return 0; }
    /// @brief ReSmooth only: also find the neighbours whose own ball
    /// reaches the particle (r <= fBall of either), for gather-only passes.
    /// Needs nSmoothMax = 0.
    virtual int bSymmetricWalk() { return 0; }
    /// @brief ReSmooth only: run fcnSmooth() for all the piece's particles
    /// after its walk, shared among the PEs of the process (CkLoop).
    /// fcnSmooth() must write only p, and the neighbours only atomically.
    virtual int bDeferSmooth() { return 0; }
    /// @brief isSmoothActive() accepts only gas, so buckets without gas
    /// (nSPH) are skipped when the smooth starts.
    virtual int bActiveGasOnly() { return 0; }
    /// @brief Can the set-up skip a bucket whose particles are on rungs up
    /// to iMaxRung and have no type bits outside iTypes: none of them is
    /// active, and initTreeParticle() changes none of them?
    virtual int bBucketIdle(int iMaxRung, unsigned int iTypes) { return 0; }
    /// @brief Does the pass raise rungs of particles (outside adjust())?
    virtual int bRaisesRungs() { return 0; }
    /// @brief Does postTreeParticle() do nothing (in this build)?
    virtual int bPostTreeNoop() { return 0; }
    /// @brief Does postTreeParticle() change only particles flagged
    /// TYPE_NbrOfACTIVE?  Then the buckets without one need no call.
    virtual int bPostTreeFlagged() { return 0; }
    /// @brief Type flag counted over all particles when the pass ends: the
    /// completion reduction then sums this count (0 = no count).
    virtual int iCountTypeAfter() {
        return nSmoothMinBall > 0 ? TYPE_SMOOTHSHORT : 0;
        }
    /// @brief Are only particles flagged TYPE_NbrOfACTIVE active, does
    /// initTreeParticle() do nothing, and does the smooth change no flag?
    /// Then buckets without a flagged particle need no set-up, and the
    /// set-up records which buckets have one for the next such smooth.
    virtual int bNbrFlagActive() { return 0; }
    /// @brief For the mark walk (MarkSmoothCompute): the ball of the active
    /// p whose gas it marks too, besides the gas whose ball holds p (0: none).
    virtual double markGatherBall(GravityParticle *p) { return 0.0; }
    /// Point these params, and the params they wrap, at the piece they run
    /// for.
    virtual void setPiece(TreePiece *t) { tp = t; }
    // limit ball growth by default
    SmoothParams() { bUseBallMax = 1; tp = NULL; nSmoothMax = 0; iNbrs = 0;
                     bShareWalk = 0; bPassRecords = 0; nSmoothMinBall = 0;
                     nBallQuery = 0; bBallQueryCheck = 0; nBallQueryReply = 0; }
    PUPable_abstract(SmoothParams);
    SmoothParams(CkMigrateMessage *m) : PUP::able(m) { tp = NULL; }
    /// required method for remote entry call.
    virtual void pup(PUP::er &p) {
        PUP::able::pup(p);//Call base class
        p|iType;
        p|activeRung;
	p|bUseBallMax;
	p|nSmoothMax;
	p|nSmoothMinBall;
	p|iNbrs;
	p|bShareWalk;
	p|bPassRecords;
	p|nBallQuery;
	p|bBallQueryCheck;
	p|nBallQueryReply;
        kernel.pup(p);
	}
    };

/// x = min(x, v), with other threads possibly doing the same (fcnSmooth()
/// shared among the PEs of the process, bDeferSmooth()).
inline void atomicMin(double &x, double v)
{
    double old;
    __atomic_load(&x, &old, __ATOMIC_RELAXED);
    while (v < old && !__atomic_compare_exchange(&x, &old, &v, true,
                                                 __ATOMIC_RELAXED,
                                                 __ATOMIC_RELAXED)) {}
}

/// A ReSmooth walk puts q in p's list when r^2 <= fBall_p^2 (1 + this slop).
const double RESMOOTH_SEARCH_EPS = 1e-7;

/// x += v, with other threads possibly adding to x at the same time (smooths
/// that use other ranks' particles in place, bLocalInPlace()).
inline void atomicAdd(double &x, double v)
{
    double old, sum;
    __atomic_load(&x, &old, __ATOMIC_RELAXED);
    do { sum = old + v; }
    while (!__atomic_compare_exchange(&x, &old, &sum, true,
                                      __ATOMIC_RELAXED, __ATOMIC_RELAXED));
}
#endif
