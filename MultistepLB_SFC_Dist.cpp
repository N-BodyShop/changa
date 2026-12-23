#include <charm++.h>
#include <climits>
#include <cstring>
#include <algorithm>
#include "ParallelGravity.h"
#include "DataManager.h"
#include "MultistepLB_SFC_Dist.h"
#include "MultistepLB_SFC_place.h"
#include "CkLoopAPI.h"

CkpvExtern(int, _lb_obj_index);

CProxy_SFCDistHelper sfcDistHelperProxy;

#if CHARM_VERSION > 61002
static void lbinit()
{
    LBRegisterBalancer<MultistepLB_SFC_Dist>("MultistepLB_SFC_Dist",
      "MultistepLB_SFC placement from one record per piece, on process 0");
}
#else
CreateLBFunc_Def(MultistepLB_SFC_Dist,
                 "MultistepLB_SFC placement from one record per piece, on process 0");
#endif

namespace {
/// Placement for the PEs of this process, written by
/// SFCDistHelper::applyPlan() before it calls applyMoves() on them.
struct Move {
    int rec;   ///< index of the record the PE sent
    int to;    ///< new PE
    int tp;    ///< TreePiece index, to check the record against the object
};
struct ProcPlan {
    /// per rank: the moves of that PE's pieces
    std::vector<std::vector<Move> > moves;
    /// per rank: number of pieces that arrive
    std::vector<int> nArrive;
    /// time of the placement on this process (s)
    double tPlace;
};
ProcPlan procPlan;
/// Storage of the placement on process 0, kept between LB calls.
SFCPlace::GrowBuf<SFCPlace::PieceRec> rootRecs;
SFCPlace::GrowBuf<SFCPlace::Piece> rootPieces;
SFCPlace::GrowBuf<int> rootSlots;
std::vector<std::vector<int> > rootMoves;
/// The balancer group, for the messages of SFCDistHelper.  Set when the
/// LB starts: during a restart thisgroup is not valid in the constructor.
CkGroupID lbGroup;
/// Set on PE 0, read by process 0 for the printed statistics.
double tStart, tCounts, dBgLoadPE0;
int nObjsPE0;

/// Runs body(c) for the chunks c = 0..nChunk-1, shared among the PEs of
/// this process with CkLoop when +useckloop is on.
struct CkLoopFor {
    template<class Body> void operator()(int nChunk, const Body &body) const {
        if(nChunk <= 1 || !bUseCkLoopPar) {
            for(int c = 0; c < nChunk; c++) body(c);
            return;
        }
        auto chunk = [](int first, int last, void *result, int nParam,
                        void *param) {
            const Body &b = *(const Body *)param;
            for(int c = first; c <= last; c++) b(c);
        };
        CkLoop_Parallelize(chunk, 1, (void *)&body, nChunk, 0, nChunk - 1);
    }
};

SFCPlace::LocalObj localObj(const LDObjData &od, const DataManager *dm)
{
    TaggedVector3D *u = (TaggedVector3D *)
        const_cast<LDObjData &>(od).getUserData(CkpvAccess(_lb_obj_index));
    SFCPlace::LocalObj o;
    o.migratable = od.migratable;
    o.wallTime = od.wallTime;
    o.place = dm->placeOf(u->tp);
    o.numActive = u->numActiveParticles;
    o.numParticles = u->myNumParticles;
    o.tp = u->tp;
    return o;
}

/// The lines of Orb_PrintLBStats() that the run analysis reads.
void printStats(const SFCPlace::PieceSpan &tp, const SFCPlace::PieceRec *recs,
                const std::vector<SFCPlace::PEHeader> &hdr, int nMigr)
{
    const int nPE = hdr.size();
    std::vector<double> pred(nPE), count(nPE);
    double maxObj = 0.0, total = 0.0;
    int minActPE = INT_MAX, maxActPE = 0;
    for(int p = 0; p < nPE; p++) {
        pred[p] = hdr[p].stayWall;
        count[p] = hdr[p].nStay;
        maxObj = std::max(maxObj, hdr[p].maxStayWall);
    }
    for(const SFCPlace::Piece &o : tp) {
        const SFCPlace::PieceRec &r = recs[o.id];
        pred[o.to] += r.wall;
        count[o.to] += 1.0;
        maxObj = std::max(maxObj, (double)r.wall);
        total += o.load;
        if(r.active) {
            minActPE = std::min(minActPE, r.from);
            maxActPE = std::max(maxActPE, r.from);
        }
    }
    double minPred = pred[0], maxPred = pred[0], avgPred = 0.0;
    double minPiece = count[0], maxPiece = count[0], avgPiece = 0.0;
    for(int p = 0; p < nPE; p++) {
        minPred = std::min(minPred, pred[p]);
        maxPred = std::max(maxPred, pred[p]);
        avgPred += pred[p];
        minPiece = std::min(minPiece, count[p]);
        maxPiece = std::max(maxPiece, count[p]);
        avgPiece += count[p];
    }
    avgPred /= nPE;
    avgPiece /= nPE;
    CkPrintf("active PROC range: %d to %d\n", minActPE, maxActPE);
    if(verbosity > 0)
        CkPrintf("Avg active load %g; Avg bg load %g\n", total/nObjsPE0,
                 dBgLoadPE0);
    CkPrintf("LB stats: maxObjLoad %f\n", maxObj);
    CkPrintf("LB stats: minPred %f maxPred %f avgPred %f maxPred/avgPred %f\n",
             minPred, maxPred, avgPred, maxPred/avgPred);
    CkPrintf("LB stats: minPiece %f maxPiece %f avgPiece %f maxPiece/avgPiece %f\n",
             minPiece, maxPiece, avgPiece, maxPiece/avgPiece);
    CkPrintf("LB stats: orb migrated %d objects\n", nMigr);
}
}

/// State between LB calls: only the phases balanced before, so a restored
/// balancer starts from here (and caps its first balancing of each rung).
void MultistepLB_SFC_Dist::init() {
    lbname = (char *)"MultistepLB_SFC_Dist";
    if (CkpvAccess(_lb_obj_index) == -1)
        CkpvAccess(_lb_obj_index) = LBRegisterObjUserData(sizeof(TaggedVector3D));
    nExpected = 0;
    nArrived = 0;
    bMovesKnown = false;
    phaseSeen.assign(PHASE_FEEDBACK + 1, false);
}

MultistepLB_SFC_Dist::MultistepLB_SFC_Dist(const CkLBOptions &opt)
    : CBase_MultistepLB_SFC_Dist(opt)
{
    init();
#if CMK_LBDB_ON
    if (opt.getSeqNo() > 0)
        turnOff();
    if (_lb_args.statsOn())
        lbmgr->CollectStatsOn();
#endif
    if (CkMyPe() == 0)
        CkPrintf("[%d] MultistepLB_SFC_Dist created\n", CkMyPe());
}

/// @brief Called by the LB manager once this PE's objects are at the
/// barrier.  First reduction: counts of pieces with and without active
/// particles, number of objects and background load.  No piece moves
/// before it completes, so it is also the barrier of the LB step.
void MultistepLB_SFC_Dist::InvokeLB()
{
#if CMK_LBDB_ON
    if(CkMyPe() == 0) {
        tStart = CkWallTimer();
        CkPrintf("LB_SFC_Dist: Step %d\n", step());
    }
    if(CkMyRank() == 0)
        lbGroup = thisgroup;
    objData.resize(lbmgr->GetObjDataSz());
    lbmgr->GetObjData(objData.data());
    LBRealType bgWall = 0.0, bgCpu = 0.0;
    lbmgr->BackgroundLoad(&bgWall, &bgCpu);
    nArrived = 0;
    bMovesKnown = false;
    const DataManager *dm = (DataManager *)CkLocalNodeBranch(dataManagerID);
    int nAct, nInact;
    SFCPlace::countPieces(objData.size(),
                          [&](int i) { return localObj(objData[i], dm); },
                          nAct, nInact);
    double phaseSum = 0.0;   // the phase (rung) of every object is the same
    for(LDObjData &od : objData)
        phaseSum += ((TaggedVector3D *)od.getUserData(
            CkpvAccess(_lb_obj_index)))->activeRung;
    double v[5] = {(double)bgWall, (double)objData.size(),
                   (double)nAct, (double)nInact, phaseSum};
    contribute(sizeof(v), v, CkReduction::sum_double,
               CkCallback(CkIndex_MultistepLB_SFC_Dist::countsDone(NULL),
                          CProxy_MultistepLB_SFC_Dist(thisgroup)));
#endif
}

/// @brief Second reduction: this PE's header and the records of its pieces
/// that may move, to process 0.
void MultistepLB_SFC_Dist::countsDone(CkReductionMsg *m)
{
    const double *v = (const double *)m->getData();
    const double dBgLoad = v[0]/v[1];
    const int nObjs = (int)v[1];
    const int nAct = (int)v[2];
    const int nInact = (int)v[3];
    const int phase = nObjs > 0 ? lround(v[4]/nObjs) : 0;
    delete m;
    // only a small number of active objects: only migrate them
    const bool bActiveOnly = nAct < 0.1*nInact;
    const bool bMeasured = phase < PHASE_FEEDBACK && phaseSeen[phase];
    phaseSeen[phase] = true;
    const long nCap = SFCPlace::capPieces(dLBActiveCap, nAct, nInact, bMeasured)
        ? SFCPlace::capCount(dLBActiveCap, nAct + nInact, CkNumPes()) : 0;
    if(CkMyPe() == 0) {
        tCounts = CkWallTimer();
        dBgLoadPE0 = dBgLoad;
        nObjsPE0 = nObjs;
        CkPrintf("numActiveObjects: %d, numInactiveObjects: %d\n", nAct, nInact);
        if(!bActiveOnly)
            CkPrintf("Migrating all: numActiveObjects: %d, numInactiveObjects: %d\n",
                     nAct, nInact);
    }
    SFCPlace::PEHeader h;
    std::vector<SFCPlace::PieceRec> recs;
    const DataManager *dm = (DataManager *)CkLocalNodeBranch(dataManagerID);
    SFCPlace::buildRecords(objData.size(),
                           [&](int i) { return localObj(objData[i], dm); },
                           CkMyPe(), dBgLoad, bActiveOnly, nCap, step() == 0,
                           h, recs, objOfRec);
    const size_t nRecBytes = recs.size()*sizeof(SFCPlace::PieceRec);
    std::vector<char> buf(sizeof(h) + nRecBytes);
    memcpy(buf.data(), &h, sizeof(h));
    if(nRecBytes > 0)
        memcpy(buf.data() + sizeof(h), recs.data(), nRecBytes);
    contribute(buf.size(), buf.data(), CkReduction::set,
               CkCallback(CkIndex_SFCDistHelper::recordsDone(NULL),
                          sfcDistHelperProxy[0]));
}

/// @brief On process 0: place all records and send each process the moves
/// of its PEs.  The passes over the records are shared among the PEs of
/// process 0 (CkLoop), which wait for their own moves meanwhile; the
/// partition along the curve runs on this PE.
void SFCDistHelper::recordsDone(CkReductionMsg *m)
{
    const double t0 = CkWallTimer();
    const int nPE = CkNumPes();
    const int nChunk = std::min(2*CkMyNodeSize(), 64);
    const CkLoopFor parFor;
    std::vector<double> peLoad(nPE, 0.0);
    std::vector<SFCPlace::PEHeader> hdr(nPE);
    // Records of PE p: [firstRec[p], firstRec[p + 1]) in PE order; the set
    // elements are not aligned, so the data are copied out.
    std::vector<const char *> src(nPE, NULL);
    std::vector<long> firstRec(nPE + 1, 0);
    bool bActiveOnly = false, bCap = false;
    for(CkReduction::setElement *e = (CkReduction::setElement *)m->getData();
        e != NULL; e = e->next()) {
        SFCPlace::PEHeader h;
        memcpy(&h, e->data, sizeof(h));
        hdr[h.pe] = h;
        peLoad[h.pe] = h.peLoad;
        bActiveOnly = h.bActiveOnly;
        bCap = h.bCap;
        src[h.pe] = e->data + sizeof(h);
    }
    for(int p = 0; p < nPE; p++)
        firstRec[p + 1] = firstRec[p] + hdr[p].nRec;
    const long nRec = firstRec[nPE];
    SFCPlace::PieceRec *recs = rootRecs.get(nRec);
    parFor(nChunk, [&](int c) {
        long b, e;
        SFCPlace::chunkRange(nPE, nChunk, c, b, e);
        for(long p = b; p < e; p++)
            if(hdr[p].nRec > 0)
                memcpy(&recs[firstRec[p]], src[p],
                       hdr[p].nRec*sizeof(SFCPlace::PieceRec));
    });
    delete m;
    const double t1 = CkWallTimer();

    SFCPlace::PELayout layout;
    layout.nPE = nPE;
    layout.nNodes = CkNumNodes();
    layout.nodeOf.resize(nPE);
    layout.rankOf.resize(nPE);
    layout.physOf.resize(nPE);
    layout.avail.assign(nPE, 1);
    for(int p = 0; p < nPE; p++) {
        layout.nodeOf[p] = CkNodeOf(p);
        layout.rankOf[p] = CkRankOf(p);
        layout.physOf[p] = CmiPhysicalNodeID(p);
    }
    SFCPlace::PieceSpan tp{rootPieces.get(nRec), (size_t)nRec};
    SFCPlace::orderRecords(recs, nRec, tp, rootSlots, nChunk, parFor);
    const double t2 = CkWallTimer();
    if(bActiveOnly)
        SFCPlace::activePlace(tp, peLoad, layout);
    else
        SFCPlace::twoClassPartition(tp, layout, nChunk, parFor,
                                    bCap ? dLBActiveCap : 0.0);
    const SFCPlace::MoveStats mst
        = SFCPlace::keepUnlessWorthMoving(tp, peLoad, dLBMoveCost);
    SFCPlace::ReleaseStats rst;
    if(bCap) {
        std::vector<int> nStay(nPE);
        for(int p = 0; p < nPE; p++) nStay[p] = hdr[p].nStay;
        rst = SFCPlace::releasePiles(tp, nStay, layout, dLBActiveCap);
    }
    const double t3 = CkWallTimer();

    // per process: (rank, record, new PE, TreePiece) of each move, in curve
    // order; counted per chunk, then written at the chunk's offsets
    const int nNodes = CkNumNodes();
    const long nTp = nRec;
    std::vector<int> nMv((long)nChunk*nNodes, 0);   // moves per chunk and process
    std::vector<int> nArr((long)nChunk*nPE, 0);     // arrivals per chunk and PE
    parFor(nChunk, [&](int c) {
        long b, e;
        SFCPlace::chunkRange(nTp, nChunk, c, b, e);
        int *mvc = &nMv[(long)c*nNodes];
        int *arc = &nArr[(long)c*nPE];
        for(long j = b; j < e; j++) {
            const SFCPlace::Piece &o = tp[j];
            if(o.to == o.from) continue;
            mvc[layout.nodeOf[o.from]]++;
            arc[o.to]++;
        }
    });
    std::vector<std::vector<int> > &mv = rootMoves;
    mv.resize(nNodes);
    int nMigr = 0;
    for(int n = 0; n < nNodes; n++) {
        int off = 0;
        for(int c = 0; c < nChunk; c++) {
            const int k = nMv[(long)c*nNodes + n];
            nMv[(long)c*nNodes + n] = off;
            off += k;
        }
        mv[n].resize(4*off);
        nMigr += off;
    }
    std::vector<int> nArrive(nPE, 0);
    parFor(nChunk, [&](int c) {
        long b, e;
        SFCPlace::chunkRange(nPE, nChunk, c, b, e);
        for(long p = b; p < e; p++)
            for(int k = 0; k < nChunk; k++)
                nArrive[p] += nArr[(long)k*nPE + p];
    });
    parFor(nChunk, [&](int c) {
        long b, e;
        SFCPlace::chunkRange(nTp, nChunk, c, b, e);
        int *off = &nMv[(long)c*nNodes];
        for(long j = b; j < e; j++) {
            const SFCPlace::Piece &o = tp[j];
            if(o.to == o.from) continue;
            const int n = layout.nodeOf[o.from];
            int *v = &mv[n][4*(off[n]++)];
            v[0] = layout.rankOf[o.from];
            v[1] = o.id - firstRec[o.from];
            v[2] = o.to;
            v[3] = o.tp;
        }
    });
    const double tPlace = CkWallTimer() - t0;
    for(int n = 0; n < nNodes; n++)
        thisProxy[n].applyPlan(CkNodeSize(n), &nArrive[CkNodeFirst(n)],
                               mv[n].size()/4, mv[n].data(), tPlace);
    const double t4 = CkWallTimer();
    printStats(tp, recs, hdr, nMigr);
    CkPrintf("LB stats: moves per PE max out %d in %d; maxLoad now %f new %f%s\n",
             mst.maxOut, mst.maxIn, mst.maxNow, mst.maxNew,
             mst.bKept ? " (gain below the cost of the moves: kept)" : "");
    if(rst.nReleased > 0)
        CkPrintf("LB stats: released %ld pieces from PEs above the cap, %ld to another process, %ld to another physical node\n",
                 rst.nReleased, rst.nOffProc, rst.nOffHost);
    CkPrintf("LB_SFC_Dist root: %ld records, unpack %.2f ms, order %.2f ms, partition %.2f ms, moves %.2f ms, stats %.2f ms (%d chunks)\n",
             nRec, 1e3*(t1 - t0), 1e3*(t2 - t1), 1e3*(t3 - t2),
             1e3*(t0 + tPlace - t3), 1e3*(CkWallTimer() - t4),
             bUseCkLoopPar ? nChunk : 1);
}

/// @brief The moves of this process's PEs: hand them to the PEs.
void SFCDistHelper::applyPlan(const int nLocal, const int *nArrive,
                              const int nMv, const int *mv,
                              const double tPlace)
{
    procPlan.moves.assign(nLocal, std::vector<Move>());
    procPlan.nArrive.assign(nArrive, nArrive + nLocal);
    for(int k = 0; k < nMv; k++) {
        const int *v = mv + 4*k;
        procPlan.moves[v[0]].push_back(Move{v[1], v[2], v[3]});
    }
    procPlan.tPlace = tPlace;
    const int first = CkNodeFirst(CkMyNode());
    CProxy_MultistepLB_SFC_Dist lb(lbGroup);
    for(int r = 0; r < nLocal; r++)
        lb[first + r].applyMoves();
}

/// @brief Migrate this PE's pieces and wait for the ones placed here.
/// Pieces from other PEs may arrive before this runs; they are counted.
void MultistepLB_SFC_Dist::applyMoves()
{
#if CMK_LBDB_ON
    const int r = CkMyRank();
    const std::vector<Move> &mv = procPlan.moves[r];
    nExpected = procPlan.nArrive[r];
    bMovesKnown = true;
    if(CkMyPe() == 0)
        CkPrintf("LB_SFC_Dist: counts %.2f ms, records + placement %.2f ms (placement %.2f ms)\n",
                 1e3*(tCounts - tStart), 1e3*(CkWallTimer() - tCounts),
                 1e3*procPlan.tPlace);
    const DataManager *dm = (DataManager *)CkLocalNodeBranch(dataManagerID);
    for(size_t k = 0; k < mv.size(); k++) {
        const int i = objOfRec[mv[k].rec];
        CkMustAssert(localObj(objData[i], dm).tp == mv[k].tp,
                     "MultistepLB_SFC_Dist: record does not match the local object");
        lbmgr->Migrate(objData[i].handle, mv[k].to);
    }
    if(nArrived == nExpected)
        migrationDone();
#endif
}

/// @brief A piece has arrived on this PE.
void MultistepLB_SFC_Dist::Migrated(int waitBarrier)
{
    nArrived++;
    if(bMovesKnown && nArrived == nExpected)
        migrationDone();
}

/// @brief All pieces of this PE are placed: next LB step, resume the
/// pieces (from a message: Migrated() runs while a piece is unpacked).
void MultistepLB_SFC_Dist::migrationDone()
{
#if CMK_LBDB_ON
    bMovesKnown = false;
    lbmgr->incStep();
    lbmgr->ClearLoads();
    CProxy_MultistepLB_SFC_Dist lb(thisgroup);
    if(_lb_args.syncResume())
        contribute(CkCallback(CkReductionTarget(MultistepLB_SFC_Dist, resumeClients), lb));
    else
        lb[CkMyPe()].resumeClients();
#endif
}

void MultistepLB_SFC_Dist::resumeClients()
{
#if CMK_LBDB_ON
    lbmgr->ResumeClients();
#endif
}

#include "MultistepLB_SFC_Dist.def.h"
