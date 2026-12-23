#ifndef _MULTISTEPLB_SFC_PLACE_H_
#define _MULTISTEPLB_SFC_PLACE_H_

/// @file MultistepLB_SFC_place.h
/// Placement of TreePieces along the space-filling curve, used by
/// MultistepLB_SFC (computed on PE 0 from the gathered statistics) and by
/// MultistepLB_SFC_Dist (computed on process 0 from one record per piece).
/// The functions only see plain arrays.  MultistepLB_SFC orders the pieces
/// by the keys of their centroids, MultistepLB_SFC_Dist by the places of
/// their domains (the curve order of the domain decomposition).

#include <algorithm>
#include <cassert>
#include <climits>
#include <memory>
#include <cmath>
#include <queue>
#include <utility>
#include <vector>
#include "cosmoType.h"
#include "SFC.h"

namespace SFCPlace {

/// @brief One piece that the balancer may move.
struct Piece {
    int id;            ///< caller's index (LB statistics index or record index)
    int tp;            ///< TreePiece index; orders pieces with equal keys
    int from;          ///< PE the piece is on now
    bool active;       ///< the piece has active particles
    Vector3D<cosmoType> centroid;
    double load;       ///< predicted load including its share of background
    SFC::Key key;      ///< curve key of the centroid, or place of the domain
    int to;            ///< PE chosen by the placement
};

/// @brief The processors: process ("node") and rank of each PE.
struct PELayout {
    int nPE;
    int nNodes;
    std::vector<int> nodeOf;
    std::vector<int> rankOf;
    std::vector<int> physOf;   ///< physical node (host) of each PE
    std::vector<char> avail;
};

/// @brief Compute curve keys from the centroids, inside the cube around
/// the pieces' bounding box, and sort the pieces along the curve.
inline void sortAlongCurve(std::vector<Piece> &tp)
{
    OrientedBox<float> boundingBox;
    for(const Piece &o : tp)
        boundingBox.grow(o.centroid);

    // N.B. code below from TreePiece::assignKeys().
    Vector3D<float> bsize = boundingBox.size();
    float max = (bsize.x > bsize.y) ? bsize.x : bsize.y;
    max = (max > bsize.z) ? max : bsize.z;
    // Make the bounding box cubical.
    Vector3D<float> bcenter = boundingBox.center();
    const float fEps = 1.0 + 1.91e-2;  // slop to ensure keys fall
                                       // between 0 and 1.
    bsize = Vector3D<float>(fEps*0.5*max);
    boundingBox = OrientedBox<float>(bcenter-bsize, bcenter+bsize);

    for(Piece &o : tp)
        o.key = SFC::generateKey(o.centroid, boundingBox);
    std::sort(tp.begin(), tp.end(), [](const Piece &a, const Piece &b) {
        return a.key < b.key || (a.key == b.key && a.tp < b.tp); });
}

/// @brief Sort the pieces by the place of their domain (in Piece::key):
/// the order of the domain decomposition's curve, without keys.  Places
/// are distinct.  With many pieces they are put straight into their place.
inline void sortByPlace(std::vector<Piece> &tp)
{
    if(tp.empty()) return;
    SFC::Key nPlaces = 0;
    for(const Piece &o : tp)
        nPlaces = std::max(nPlaces, o.key + 1);
    if(nPlaces > 8*(SFC::Key)tp.size()) {
        std::sort(tp.begin(), tp.end(), [](const Piece &a, const Piece &b) {
            return a.key < b.key; });
        return;
    }
    std::vector<int> at(nPlaces, -1);
    for(int j = 0; j < (int)tp.size(); j++) {
        assert(at[tp[j].key] < 0);
        at[tp[j].key] = j;
    }
    std::vector<Piece> sorted;
    sorted.reserve(tp.size());
    for(int j : at)
        if(j >= 0) sorted.push_back(tp[j]);
    tp.swap(sorted);
}

/// @brief Place the pieces when only the active ones move.
/// The other pieces stay where they are; their load is in peLoad.  The
/// active pieces are cut, in curve order, into one contiguous stretch per
/// process (keeping neighbours together); within a process they go,
/// largest first, to the PE with the least load.
/// @param tp The pieces, sorted along the curve, with their PE in
/// Piece::to on return.  Pieces without active particles among them stay.
/// @param peLoad Load of the pieces that stay and are not in tp, per PE.
template<class Pieces>
void activePlace(Pieces &tp, std::vector<double> peLoad, const PELayout &L)
{
    std::vector<int> act;   // the active pieces in curve order
    for(int j = 0; j < (int)tp.size(); j++) {
        tp[j].to = tp[j].from;
        if(tp[j].active) act.push_back(j);
        else peLoad[tp[j].from] += tp[j].load;
    }
    // equal loads: go round the processes rather than along one process's PEs
    auto tie = [&](int pe) { return L.rankOf[pe] * L.nNodes + L.nodeOf[pe]; };
    typedef std::pair<double, std::pair<int, int> > Slot;   // load, (tie, PE)
    auto lpt = [&](const std::vector<int> &pieces, const std::vector<int> &pes) {
        if(pieces.empty()) return;
        std::priority_queue<Slot, std::vector<Slot>, std::greater<Slot> > heap;
        for(int p : pes) heap.push(Slot(peLoad[p], std::make_pair(tie(p), p)));
        std::vector<int> order(pieces);
        std::stable_sort(order.begin(), order.end(),
                         [&](int a, int b) { return tp[a].load > tp[b].load; });
        for(int k : order) {
            Slot s = heap.top(); heap.pop();
            int p = s.second.second;
            tp[k].to = p;
            peLoad[p] += tp[k].load;
            heap.push(Slot(peLoad[p], s.second));
        }
    };
    std::vector<int> avail;
    for(int p = 0; p < L.nPE; p++)
        if(L.avail[p]) avail.push_back(p);
    const int nN = L.nNodes;
    std::vector<double> nodeLoad(nN, 0.0);
    std::vector<std::vector<int> > nodePEs(nN);
    double total = 0.0;
    for(int p : avail) {
        nodeLoad[L.nodeOf[p]] += peLoad[p];
        nodePEs[L.nodeOf[p]].push_back(p);
        total += peLoad[p];
    }
    for(int j : act) total += tp[j].load;
    int k = 0, nPEsDone = 0, lastNode = -1;
    double prev = 0.0;
    for(int n = 0; n < nN; n++) if(!nodePEs[n].empty()) lastNode = n;
    for(int n = 0; n < nN && k < (int)act.size(); n++) {
        if(nodePEs[n].empty()) continue;
        nPEsDone += nodePEs[n].size();
        const double target = total * nPEsDone / avail.size();
        double cur = prev + nodeLoad[n];
        std::vector<int> mine;
        while(k < (int)act.size()
              && (n == lastNode
                  || fabs(cur + tp[act[k]].load - target) < fabs(cur - target))) {
            cur += tp[act[k]].load;
            mine.push_back(act[k++]);
        }
        lpt(mine, nodePEs[n]);
        prev = cur;
    }
}

/// @brief Runs body(c) for the chunks c = 0..nChunk-1 one after the other.
struct SerialFor {
    template<class Body> void operator()(int nChunk, const Body &body) const {
        for(int c = 0; c < nChunk; c++) body(c);
    }
};

/// @brief Range [b, e) of chunk c when n items are cut into nChunk chunks.
inline void chunkRange(long n, int nChunk, int c, long &b, long &e)
{
    b = n*c/nChunk;
    e = n*(c + 1)/nChunk;
}

/// @brief n pieces stored elsewhere, used like a std::vector<Piece>.
struct PieceSpan {
    Piece *p;
    size_t n;
    size_t size() const { return n; }
    bool empty() const { return n == 0; }
    Piece &operator[](size_t i) const { return p[i]; }
    Piece *begin() const { return p; }
    Piece *end() const { return p + n; }
};

/// @brief Storage that keeps its memory between calls: it only grows, so
/// its pages are not faulted in and cleared again on every call.
template<class T> struct GrowBuf {
    std::vector<T> v;
    T *get(size_t n) {
        if(v.size() < n) v.resize(n);
        return v.data();
    }
};

/// @brief Whether a placement caps the number of pieces per processor.
/// The cap keeps light pieces from piling up on one processor, where the
/// per-piece passes of the substeps that follow (drift, tree build) and
/// their migrations run one after the other, while their measured loads
/// do not show it.  It is lifted in a force substep where most pieces are
/// active and their loads were measured on that rung: the loads then hold
/// their work, and the cap would leave the load unbalanced; the next
/// capped placement releases the pile (releasePiles).  Star formation and
/// feedback keep it (their work sits in a few pieces and the loads of the
/// others are near zero), and so does the first balancing of a rung,
/// whose loads are estimated from those of rung 0.
/// @param bMeasured Force substep on a rung balanced before.
inline bool capPieces(double dActiveCap, long nAct, long nInact, bool bMeasured)
{
    return dActiveCap > 0.0 && (!bMeasured || 2*nAct < nAct + nInact);
}

/// @brief The cap: dActiveCap times the mean number of pieces per processor.
inline long capCount(double dActiveCap, long n, int nAvail)
{
    return std::max(1L, (long)ceil(dActiveCap*n/(double)nAvail));
}

/// @brief Number of pieces each processor takes when nFill pieces fill up
/// processors that hold nOn[k] pieces: up to a common level W, the smallest
/// whose free slots hold them all.  Every processor below level W - 1 is
/// filled to W - 1; the rest go one each to processors below W, spread
/// evenly over them.
inline std::vector<int> fillQuota(const std::vector<int> &nOn, long nFill)
{
    const int nAvail = nOn.size();
    std::vector<int> nQuota(nAvail, 0);
    if (nFill <= 0 || nAvail == 0) return nQuota;
    int lo = 0, hi = *std::max_element(nOn.begin(), nOn.end()) + nFill;
    while (lo < hi) {
        const int W = (lo + hi)/2;
        long nSlots = 0;
        for (int m : nOn) nSlots += std::max(0, W - m);
        if (nSlots >= nFill) hi = W;
        else lo = W + 1;
    }
    const int W = lo;
    long nBase = 0, nCand = 0;
    for (int k = 0; k < nAvail; k++) {
        nQuota[k] = std::max(0, W - 1 - nOn[k]);
        nBase += nQuota[k];
        if (nOn[k] < W) nCand++;
    }
    const long nExtra = nFill - nBase;
    long iCand = 0;
    for (int k = 0; k < nAvail; k++) {
        if (nOn[k] >= W) continue;
        if ((iCand + 1)*nExtra/nCand > iCand*nExtra/nCand) nQuota[k]++;
        iCand++;
    }
    return nQuota;
}

/// @brief Place all pieces (active and inactive).
/// Pieces with active particles carry the work of this phase; pieces
/// without them only cost the per-particle work of every step (drift, tree
/// build, domain decomposition).  Give every processor one stretch of the
/// curve of active pieces, balanced by load, and one stretch of inactive
/// pieces that evens out the number of pieces per processor.
/// The passes over the pieces run in nChunk chunks through parFor (see
/// orderRecords); the placement does not depend on the number of chunks.
/// @param tp All pieces, sorted along the curve, with their PE in
/// Piece::to on return.
template<class Pieces, class ParFor = SerialFor>
void twoClassPartition(Pieces &tp, const PELayout &L, int nChunk = 1,
                       const ParFor &parFor = ParFor(), double dActiveCap = 0.0)
{
    const long n = tp.size();
    std::vector<int> procs;  // available processors
    for (int iProc = 0; iProc < L.nPE; iProc++)
        if (L.avail[iProc])
            procs.push_back(iProc);
    const int nAvail = procs.size();
    std::vector<int> procIndex(L.nPE, -1);
    for (int k = 0; k < nAvail; k++) procIndex[procs[k]] = k;

    // Every piece stays for now; active pieces before each chunk.
    std::vector<long> nActBefore(nChunk + 1, 0);
    parFor(nChunk, [&](int c) {
        long b, e, k = 0;
        chunkRange(n, nChunk, c, b, e);
        for (long j = b; j < e; j++) {
            tp[j].to = tp[j].from;
            k += tp[j].active;
        }
        nActBefore[c + 1] = k;
    });
    for (int c = 0; c < nChunk; c++) nActBefore[c + 1] += nActBefore[c];
    const long nAct = nActBefore[nChunk];
    const long nInact = n - nAct;
    // Loads of the active pieces in curve order, and the inactive pieces
    // of each chunk per processor they are on.
    std::unique_ptr<double[]> actLoad(new double[nAct]);
    std::vector<int> nInactOn((long)nChunk*nAvail, 0);
    parFor(nChunk, [&](int c) {
        long b, e, a = nActBefore[c];
        chunkRange(n, nChunk, c, b, e);
        int *cnt = &nInactOn[(long)c*nAvail];
        for (long j = b; j < e; j++) {
            if (tp[j].active) actLoad[a++] = tp[j].load;
            else if (procIndex[tp[j].from] >= 0) cnt[procIndex[tp[j].from]]++;
        }
    });

    // Active pieces: contiguous stretches closest to an even share of the
    // load not yet placed; the last processor takes what is left.  With
    // dActiveCap > 0 a stretch holds at most nCap pieces (dActiveCap times
    // the mean number of pieces per processor), and at least as many as
    // leave the rest within the cap of the processors that follow: light
    // pieces do not pile up on one processor, where every per-piece pass
    // and every migration of them would run one after the other.
    std::vector<int> nOnProc(nAvail, 0);
    double loadAct = 0.0;
    for (long a = 0; a < nAct; a++) loadAct += actLoad[a];
    const long nCap = dActiveCap > 0.0 ? capCount(dActiveCap, n, nAvail) : n;
    double loadPrev = 0.0;
    long i = 0;
    for (int k = 0; k < nAvail && i < nAct; k++) {
        const int nLeft = nAvail - k;
        const double loadTarget = loadPrev + (loadAct - loadPrev)/nLeft;
        const long nMin = std::max(1L, (nAct - i) - nCap*(nLeft - 1));
        double loadCurr = actLoad[i];     // always one piece
        i++;
        nOnProc[k] = 1;
        double dLoadError = fabs(loadPrev + loadCurr - loadTarget);
        while (i < nAct
               && (nLeft == 1 || nOnProc[k] < nMin
                   || (nOnProc[k] < nCap
                       && fabs(actLoad[i] + loadPrev + loadCurr - loadTarget)
                          < dLoadError))) {
            loadCurr += actLoad[i];
            dLoadError = fabs(loadPrev + loadCurr - loadTarget);
            i++;
            nOnProc[k]++;
        }
        loadPrev += loadCurr;
    }
    std::vector<long> actStart(nAvail + 1, 0);   // first active piece of each processor
    for (int k = 0; k < nAvail; k++) actStart[k + 1] = actStart[k] + nOnProc[k];

    // Inactive pieces: fill every processor up to a common number of pieces.
    const std::vector<int> nQuota = fillQuota(nOnProc, nInact);
    // An inactive piece stays on its processor while that processor has
    // room (moving it costs more than its work): the first nQuota of its
    // inactive pieces in curve order stay.  nInactOn becomes the number of
    // the processor's inactive pieces in earlier chunks, and the free slots
    // after the stays are counted per processor.
    std::vector<long> freeBefore(nAvail + 1, 0);
    parFor(nChunk, [&](int c) {
        long b, e;
        chunkRange(nAvail, nChunk, c, b, e);
        for (long k = b; k < e; k++) {
            int nOn = 0;
            for (int cc = 0; cc < nChunk; cc++) {
                const int m = nInactOn[(long)cc*nAvail + k];
                nInactOn[(long)cc*nAvail + k] = nOn;
                nOn += m;
            }
            freeBefore[k + 1] = nQuota[k] - std::min(nOn, nQuota[k]);
        }
    });
    for (int k = 0; k < nAvail; k++) freeBefore[k + 1] += freeBefore[k];
    // Active pieces go to their stretch; the inactive pieces that cannot
    // stay are marked (to = -1) and counted per chunk.
    std::vector<long> nOutBefore(nChunk + 1, 0);
    parFor(nChunk, [&](int c) {
        long b, e, a = nActBefore[c], nOut = 0;
        chunkRange(n, nChunk, c, b, e);
        int *rank = &nInactOn[(long)c*nAvail];
        int k = -1;
        for (long j = b; j < e; j++) {
            Piece &o = tp[j];
            if (o.active) {
                if (k < 0)
                    k = std::upper_bound(actStart.begin(), actStart.end(), a)
                        - actStart.begin() - 1;
                while (a >= actStart[k + 1]) k++;
                o.to = procs[k];
                a++;
            } else {
                const int kp = procIndex[o.from];
                if (kp < 0 || rank[kp]++ >= nQuota[kp]) {
                    o.to = -1;
                    nOut++;
                }
            }
        }
        nOutBefore[c + 1] = nOut;
    });
    for (int c = 0; c < nChunk; c++) nOutBefore[c + 1] += nOutBefore[c];
    assert(nOutBefore[nChunk] == freeBefore[nAvail]);
    // The others fill the remaining slots in curve order.
    parFor(nChunk, [&](int c) {
        long b, e, u = nOutBefore[c];
        if (nOutBefore[c + 1] == u) return;
        chunkRange(n, nChunk, c, b, e);
        int k = std::upper_bound(freeBefore.begin(), freeBefore.end(), u)
                - freeBefore.begin() - 1;
        for (long j = b; j < e; j++) {
            if (tp[j].to >= 0) continue;
            while (u >= freeBefore[k + 1]) k++;
            tp[j].to = procs[k];
            u++;
        }
    });
}

/// @brief Predicted effect of a placement: the largest PE load before and
/// after, and the most pieces one PE sends plus receives.
struct MoveStats {
    double maxNow = 0.0;   ///< largest predicted PE load, pieces where they are
    double maxNew = 0.0;   ///< the same with the new placement
    int maxOut = 0, maxIn = 0, maxMoves = 0;
    bool bKept = false;    ///< the placement was not worth its moves
};

/// @brief Keep every piece where it is when the new placement does not pay
/// for its migrations.  The saving is the drop of the largest predicted PE
/// load (the critical path of the phase); the price is dMoveCost seconds
/// per piece that the busiest PE sends or receives, as a PE packs and
/// unpacks its migrating pieces one after the other.  dMoveCost <= 0
/// always takes the new placement.
/// @param peLoad Load of the pieces that are not in tp, per PE.
template<class Pieces>
MoveStats keepUnlessWorthMoving(Pieces &tp, const std::vector<double> &peLoad,
                                double dMoveCost)
{
    const int nPE = peLoad.size();
    std::vector<double> lNow(peLoad), lNew(peLoad);
    std::vector<int> nOut(nPE, 0), nIn(nPE, 0);
    for (const Piece &o : tp) {
        lNow[o.from] += o.load;
        lNew[o.to] += o.load;
        if (o.to != o.from) { nOut[o.from]++; nIn[o.to]++; }
    }
    MoveStats st;
    for (int p = 0; p < nPE; p++) {
        st.maxNow = std::max(st.maxNow, lNow[p]);
        st.maxNew = std::max(st.maxNew, lNew[p]);
        st.maxOut = std::max(st.maxOut, nOut[p]);
        st.maxIn = std::max(st.maxIn, nIn[p]);
        st.maxMoves = std::max(st.maxMoves, nOut[p] + nIn[p]);
    }
    st.bKept = dMoveCost > 0.0
        && st.maxNow - st.maxNew < dMoveCost*st.maxMoves;
    if (st.bKept)
        for (Piece &o : tp) o.to = o.from;
    return st;
}

/// @brief What releasePiles() moved.
struct ReleaseStats {
    long nReleased = 0;   ///< pieces moved off processors above the cap
    long nOffProc = 0;    ///< of them, to a PE of another process
    long nOffHost = 0;    ///< of them, to a PE of another physical node
};

/// @brief Move pieces without active particles off the processors that hold
/// more than the cap (capCount) of pieces, down to the mean number per
/// processor.  A pile left by a placement without the cap, by one that kept
/// the old placement (keepUnlessWorthMoving) or by one that moves only the
/// active pieces would otherwise last through the substeps that follow.  A
/// processor keeps the first of its pieces in curve order.
/// The released pieces go as near as there is room: first to the
/// processors of their own process, then to those of their own physical
/// node, then to any processor; at each level to those with the fewest
/// pieces (fillQuota), and none above the mean.  The walks of the substeps
/// that follow reach a piece kept in its process inside the process, and
/// one kept on its node through shared memory instead of the network; its
/// migration goes the same way.  Every processor that takes pieces ends at
/// or below the mean, where the donors end, so the largest number of pieces
/// per processor is the same as with a fill over all processors.
/// @param tp Pieces sorted along the curve, with their placement in
/// Piece::to; the released ones get a new PE.
/// @param nStay Pieces per PE that are not in tp (they stay).
template<class Pieces>
ReleaseStats releasePiles(Pieces &tp, const std::vector<int> &nStay,
                          const PELayout &L, double dActiveCap)
{
    ReleaseStats st;
    std::vector<int> procs;  // available processors
    for (int p = 0; p < L.nPE; p++)
        if (L.avail[p]) procs.push_back(p);
    const int nAvail = procs.size();
    if (dActiveCap <= 0.0 || nAvail == 0) return st;
    std::vector<int> nOn(nStay);
    long n = 0;
    for (int m : nStay) n += m;
    for (const Piece &o : tp) nOn[o.to]++;
    n += tp.size();
    const long nCap = capCount(dActiveCap, n, nAvail);
    const long nMean = (n + nAvail - 1)/nAvail;
    std::vector<long> nGive(L.nPE, 0);
    bool bPile = false;
    for (int p = 0; p < L.nPE; p++)
        if (nOn[p] > nCap) {
            nGive[p] = nOn[p] - nMean;
            bPile = true;
        }
    if (!bPile) return st;
    std::vector<long> rel;   // released pieces
    for (long j = (long)tp.size() - 1; j >= 0; j--) {
        const Piece &o = tp[j];
        if (!o.active && nGive[o.to] > 0) {
            nGive[o.to]--;
            nOn[o.to]--;
            rel.push_back(j);
        }
    }
    std::reverse(rel.begin(), rel.end());   // in curve order
    std::vector<int> donor(rel.size());
    for (size_t r = 0; r < rel.size(); r++) donor[r] = tp[rel[r]].to;
    std::vector<char> bPlaced(rel.size(), 0);
    // The processors of each group take the unplaced pieces released in
    // the group, up to the mean; the rest go on to the next level.
    auto fillGroups = [&](const std::vector<int> &groupOf) {
        int nGroups = 0;
        for (int p = 0; p < L.nPE; p++)
            nGroups = std::max(nGroups, groupOf[p] + 1);
        std::vector<std::vector<int> > pes(nGroups);
        std::vector<std::vector<long> > mine(nGroups);   // indices into rel
        for (int p : procs) pes[groupOf[p]].push_back(p);
        for (size_t r = 0; r < rel.size(); r++)
            if (!bPlaced[r]) mine[groupOf[donor[r]]].push_back(r);
        for (int g = 0; g < nGroups; g++) {
            if (mine[g].empty() || pes[g].empty()) continue;
            std::vector<int> on(pes[g].size());
            long nRoom = 0;
            for (size_t k = 0; k < on.size(); k++) {
                on[k] = nOn[pes[g][k]];
                nRoom += std::max(0L, nMean - on[k]);
            }
            const long nFill = std::min((long)mine[g].size(), nRoom);
            const std::vector<int> nQuota = fillQuota(on, nFill);
            int k = 0, nTaken = 0;
            for (long i = 0; i < nFill; i++) {
                while (nTaken == nQuota[k]) {
                    k++;
                    nTaken = 0;
                }
                const long r = mine[g][i];
                tp[rel[r]].to = pes[g][k];
                nOn[pes[g][k]]++;
                bPlaced[r] = 1;
                nTaken++;
            }
        }
    };
    fillGroups(L.nodeOf);
    fillGroups(L.physOf);
    fillGroups(std::vector<int>(L.nPE, 0));   // room for all: n <= nAvail*nMean
    for (size_t r = 0; r < rel.size(); r++) {
        const int to = tp[rel[r]].to;
        st.nOffProc += L.nodeOf[to] != L.nodeOf[donor[r]];
        st.nOffHost += L.physOf[to] != L.physOf[donor[r]];
    }
    st.nReleased = rel.size();
    return st;
}

/// @brief What a PE knows about one of its load balancer objects.
struct LocalObj {
    bool migratable;
    double wallTime;          ///< predicted load set by the TreePiece
    int place;                ///< place of the piece's domain
    unsigned int numActive;
    unsigned int numParticles;
    int tp;
};

/// @brief Per-PE part of the record exchange of MultistepLB_SFC_Dist.
struct PEHeader {
    int pe;
    int nRec;            ///< records that follow
    int nStay;           ///< pieces with particles that do not move
    int bActiveOnly;
    int bCap;            ///< the pieces per PE are capped (capPieces)
    double peLoad;       ///< load of the staying pieces incl. background
    double stayWall;     ///< their measured load (statistics only)
    double maxStayWall;
};

/// @brief One piece that may move, as sent to process 0.
struct PieceRec {
    int tp;
    int from;
    int place;           ///< place of the domain: orders the pieces
    float load;          ///< as MultistepLB_SFC computes it (a float)
    float wall;          ///< measured load (statistics only)
    int active;
};

/// @brief Count the pieces with and without active particles.
template<class Get>
void countPieces(int nObj, Get get, int &nAct, int &nInact)
{
    nAct = nInact = 0;
    for(int i = 0; i < nObj; i++) {
        const LocalObj o = get(i);
        if(!o.migratable || o.numParticles == 0) continue;
        if(o.numActive == 0) nInact++;
        else nAct++;
    }
}

/// @brief Header and records of one PE.
/// The pieces that may move become records; the others (pieces without
/// active particles when only active ones move, and non-migratable ones)
/// stay and add their load to the PE, in the PE's object order as
/// MultistepLB_SFC sums it.  A PE with more than nCap pieces (nCap > 0)
/// sends its pieces without active particles too, for releasePiles().
/// @param objOfRec Object index of each record.
template<class Get>
void buildRecords(int nObj, Get get, int pe, double dBgLoad, bool bActiveOnly,
                  long nCap, bool bStep0, PEHeader &h,
                  std::vector<PieceRec> &recs, std::vector<int> &objOfRec)
{
    h = PEHeader();
    h.pe = pe;
    h.bActiveOnly = bActiveOnly;
    h.bCap = nCap > 0;
    recs.clear();
    objOfRec.clear();
    long nHere = 0;
    for(int i = 0; i < nObj; i++)
        nHere += get(i).numParticles > 0;
    const bool bPile = nCap > 0 && nHere > nCap;
    for(int i = 0; i < nObj; i++) {
        const LocalObj o = get(i);
        if(o.numParticles == 0) continue;
        if(!o.migratable || (bActiveOnly && o.numActive == 0 && !bPile)) {
            h.peLoad += o.wallTime + dBgLoad;
            h.stayWall += o.wallTime;
            h.maxStayWall = std::max(h.maxStayWall, o.wallTime);
            h.nStay++;
            continue;
        }
        PieceRec r;
        r.tp = o.tp;
        r.from = pe;
        r.place = o.place;
        float load;
        if(bStep0)   // no load information, balance by particle numbers
            load = o.numParticles;
        else         // give each piece a portion of the background load
            load = o.wallTime + dBgLoad;
        r.load = load;
        r.wall = o.wallTime;
        r.active = o.numActive > 0;
        recs.push_back(r);
        objOfRec.push_back(i);
    }
    h.nRec = recs.size();
}

/// @brief The pieces of all records, in the order of their places.
/// Each record is written to the slot of its place and the slots are read
/// in order, in nChunk chunks per pass; parFor(nChunk, body) runs body(c)
/// for every chunk c and may run them in parallel.  Same order as
/// sortByPlace, for any number of chunks.
/// @param tp n pieces on return; Piece::id is the record index.
/// @param at Scratch storage for one int per place.
template<class ParFor>
void orderRecords(const PieceRec *recs, long n, PieceSpan tp, GrowBuf<int> &at,
                  int nChunk, const ParFor &parFor)
{
    auto fill = [&](Piece &o, long j) {
        const PieceRec &r = recs[j];
        o.id = j;
        o.tp = r.tp;
        o.from = r.from;
        o.active = r.active;
        o.key = r.place;
        o.load = r.load;
    };
    std::vector<int> cMin(nChunk, INT_MAX), cMax(nChunk, -1);
    parFor(nChunk, [&](int c) {
        long b, e;
        chunkRange(n, nChunk, c, b, e);
        int lo = INT_MAX, hi = -1;
        for(long j = b; j < e; j++) {
            lo = std::min(lo, recs[j].place);
            hi = std::max(hi, recs[j].place);
        }
        cMin[c] = lo;
        cMax[c] = hi;
    });
    const int minPlace = *std::min_element(cMin.begin(), cMin.end());
    const long nPlaces = (long)*std::max_element(cMax.begin(), cMax.end()) + 1;
    if(n == 0 || minPlace < 0 || nPlaces > 8*n) {
        for(long j = 0; j < n; j++) fill(tp[j], j);
        std::sort(tp.begin(), tp.end(), [](const Piece &a, const Piece &b) {
            return a.key < b.key; });
        return;
    }
    int *slot = at.get(nPlaces);    // record of each place, -1 for none
    parFor(nChunk, [&](int c) {
        long b, e;
        chunkRange(nPlaces, nChunk, c, b, e);
        std::fill(slot + b, slot + e, -1);
    });
    parFor(nChunk, [&](int c) {
        long b, e;
        chunkRange(n, nChunk, c, b, e);
        for(long j = b; j < e; j++) slot[recs[j].place] = j;
    });
    std::vector<long> nBefore(nChunk + 1, 0);   // records in earlier chunks of places
    parFor(nChunk, [&](int c) {
        long b, e, k = 0;
        chunkRange(nPlaces, nChunk, c, b, e);
        for(long i = b; i < e; i++) k += slot[i] >= 0;
        nBefore[c + 1] = k;
    });
    for(int c = 0; c < nChunk; c++) nBefore[c + 1] += nBefore[c];
    assert(nBefore[nChunk] == n);   // places are distinct
    parFor(nChunk, [&](int c) {
        long b, e, k = nBefore[c];
        chunkRange(nPlaces, nChunk, c, b, e);
        for(long i = b; i < e; i++)
            if(slot[i] >= 0) fill(tp[k++], slot[i]);
    });
}

}  // namespace SFCPlace

#endif
