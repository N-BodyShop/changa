#ifndef _MULTISTEPLB_SFC_DIST_H_
#define _MULTISTEPLB_SFC_DIST_H_

#include "BaseLB.h"
#include "MultistepLB_SFC_Dist.decl.h"
#include <vector>

extern CProxy_SFCDistHelper sfcDistHelperProxy;

/// @brief MultistepLB_SFC without the gather on PE 0.
///
/// The placement is the one of MultistepLB_SFC (MultistepLB_SFC_place.h),
/// with the pieces in the order of their domains instead of the keys of
/// their centroids.  Each PE keeps its own statistics.  Two reductions
/// replace the gather of all statistics on PE 0: the piece counts and the
/// background load (sum), then one header per PE and one short record per
/// piece that may move (set), delivered to process 0.  Process 0
/// (SFCDistHelper) places the pieces and sends each process only the moves
/// of its PEs and the number of pieces each PE receives.  Each PE then
/// migrates its own pieces and waits for the ones placed on it.  The first
/// reduction is also the barrier before any piece moves.
class MultistepLB_SFC_Dist : public CBase_MultistepLB_SFC_Dist {
private:
    void init();
    void migrationDone();
    /// this PE's LB objects, taken when the LB starts
    std::vector<LDObjData> objData;
    /// LB object index of each record this PE sent
    std::vector<int> objOfRec;
    /// pieces that arrive here, known once applyMoves() has run
    int nExpected;
    int nArrived;
    bool bMovesKnown;
    /// phases (rungs) balanced before: their loads are measured
    std::vector<bool> phaseSeen;
public:
    MultistepLB_SFC_Dist(const CkLBOptions &);
    MultistepLB_SFC_Dist(CkMigrateMessage *m) : CBase_MultistepLB_SFC_Dist(m) {
        init();
    }
    void InvokeLB() override;
    void Migrated(int waitBarrier) override;
    void countsDone(CkReductionMsg *m);
    void applyMoves();
    void resumeClients();
};

/// @brief Places the pieces on process 0 for MultistepLB_SFC_Dist, and
/// hands each process's PEs their moves.
class SFCDistHelper : public CBase_SFCDistHelper {
public:
    SFCDistHelper() {}
    SFCDistHelper(CkMigrateMessage *m) : CBase_SFCDistHelper(m) {}
    void recordsDone(CkReductionMsg *m);
    void applyPlan(const int nLocal, const int *nArrive, const int nMv,
                   const int *mv, const double tPlace);
};

#endif
