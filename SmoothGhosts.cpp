/** @file SmoothGhosts.cpp
 *
 *  The ghost tables of SmoothGhosts.h, and the exchanges of the static divB
 *  cleaning over them (DataManager::divBGhost*).
 */

#include <algorithm>
#include <string.h>
#include "ParallelGravity.h"
#include "DataManager.h"
#include "CacheInterface.h"
#include "smoothparams.h"
#include "SmoothGhosts.h"

void SmoothGhosts::init(int nRank)
{
    subsPe.assign(nRank, std::vector<Sub>());
    copiesPe.assign(nRank, std::vector<Copy>());
    nArrived = 0;
}

uint64_t SmoothGhosts::hashKeys(const std::vector<KeyType> &keys)
{
    uint64_t h = 0xcbf29ce484222325ULL;
    for (const KeyType &k : keys)
        for (unsigned int w = 0; w < sizeof(KeyType)/sizeof(uint64_t); w++) {
            uint64_t v;
            memcpy(&v, (const char *)&k + w*sizeof(uint64_t), sizeof(v));
            h = (h ^ v)*0x100000001b3ULL;
            h ^= h >> 29;
            }
    return h;
}

void SmoothGhosts::build(double *stats)
{
    const int nNodes = CkNumNodes();
    owners.clear();
    holders.clear();
    iOwnerOf.assign(nNodes, -1);
    iHolderOf.assign(nNodes, -1);

    // Holders: one entry per process and bucket, however many of its PEs
    // asked for the bucket
    std::vector<Sub> subs;
    for (const std::vector<Sub> &v : subsPe)
        subs.insert(subs.end(), v.begin(), v.end());
    std::sort(subs.begin(), subs.end(), [](const Sub &a, const Sub &b) {
        return a.iNode != b.iNode ? a.iNode < b.iNode : a.key < b.key; });
    for (size_t i = 0; i < subs.size(); i++) {
        const Sub &s = subs[i];
        if (i > 0 && s.iNode == subs[i-1].iNode && s.key == subs[i-1].key) {
            CkAssert(s.part == subs[i-1].part);
            continue;
            }
        if (iHolderOf[s.iNode] < 0) {
            iHolderOf[s.iNode] = holders.size();
            holders.emplace_back();
            holders.back().iNode = s.iNode;
            holders.back().nSent = 0;
            }
        ToHolder &h = holders.back();
        h.keys.push_back(s.key);
        h.part.push_back(s.part);
        h.nPart.push_back(s.nPart);
        h.iType.push_back(s.iType);
        for (int j = 0; j < s.nPart; j++)
            if (TYPETest(&s.part[j], s.iType))
                h.nSent++;
        }
    for (ToHolder &h : holders)
        h.hash = hashKeys(h.keys);

    // Owners: the copies of each bucket, in PE order
    struct RankCopy { Copy c; int iRank; };
    std::vector<RankCopy> copies;
    for (int r = 0; r < (int)copiesPe.size(); r++)
        for (const Copy &c : copiesPe[r])
            copies.push_back({c, r});
    std::sort(copies.begin(), copies.end(),
              [](const RankCopy &a, const RankCopy &b) {
        if (a.c.iNode != b.c.iNode) return a.c.iNode < b.c.iNode;
        if (a.c.key != b.c.key) return a.c.key < b.c.key;
        return a.iRank < b.iRank; });
    double nCopyParts = 0.0, nBytes = 0.0;
    for (const RankCopy &rc : copies) {
        const Copy &c = rc.c;
        if (iOwnerOf[c.iNode] < 0) {
            iOwnerOf[c.iNode] = owners.size();
            owners.emplace_back();
            owners.back().iNode = c.iNode;
            owners.back().nPart = 0;
            }
        FromOwner &o = owners.back();
        if (o.keys.empty() || o.keys.back() != c.key) {
            o.keys.push_back(c.key);
            o.iCopy.push_back(o.copies.size());
            o.nPart += c.data->nActual;
            }
        else {
            const CacheSmoothParticle *c0 = o.copies[o.iCopy.back()];
            CkAssert(c.data->begin == c0->begin && c.data->end == c0->end
                     && c.data->nActual == c0->nActual);
            }
        o.copies.push_back(c.data);
        nCopyParts += c.data->nActual;
        nBytes += sizeof(CacheSmoothParticle)
            + (1 + c.data->end - c.data->begin)*sizeof(GravityParticle)
            + c.data->nActual*sizeof(extraSPHData);
        }
    for (FromOwner &o : owners) {
        o.iCopy.push_back(o.copies.size());
        o.hash = hashKeys(o.keys);
        }

    for (int i = 0; i < ST_N; i++)
        stats[i] = 0.0;
    stats[ST_NODE] = CkMyNode();
    for (const FromOwner &o : owners) {
        stats[ST_BUCKETS] += o.keys.size();
        stats[ST_PARTS] += o.nPart;
        stats[ST_COPIES] += o.copies.size();
        nBytes += o.keys.size()*(sizeof(KeyType) + sizeof(int))
            + o.copies.size()*sizeof(CacheSmoothParticle *);
        }
    for (const ToHolder &h : holders) {
        stats[ST_SENTBUCKETS] += h.keys.size();
        stats[ST_SENTPARTS] += h.nSent;
        nBytes += h.keys.size()*(sizeof(KeyType) + sizeof(GravityParticle *)
                                 + sizeof(int) + sizeof(unsigned int));
        }
    stats[ST_COPYPARTS] = nCopyParts;
    stats[ST_OWNERS] = owners.size();
    stats[ST_HOLDERS] = holders.size();
    stats[ST_MB] = nBytes/1048576.0;
}

void SmoothGhosts::clear()
{
    for (std::vector<Copy> &v : copiesPe) {
        for (const Copy &c : v)
            deleteSmoothCopy(c.data);
        std::vector<Copy>().swap(v);
        }
    for (std::vector<Sub> &v : subsPe)
        std::vector<Sub>().swap(v);
    std::vector<FromOwner>().swap(owners);
    std::vector<ToHolder>().swap(holders);
    iOwnerOf.clear();
    iHolderOf.clear();
    nArrived = 0;
}

bool SmoothGhosts::arrived(int nExpected)
{
    if (nArrived.fetch_add(1, std::memory_order_acq_rel) < nExpected)
        return false;
    nArrived.store(0, std::memory_order_relaxed);
    return true;
}

#ifdef MHD
/*
 * Static divB cleaning with saved neighbour lists (Main::divBClean): within a
 * call only B of a neighbour changes, and pass B adds only to BDot of a
 * neighbour.  So each iteration the owners send BPred to the ghosts before
 * pass A, and the ghosts' BDot goes back to the owners after pass B.  The
 * messages carry values only, in the key order of the tables.
 */

/// Priority of the ghost messages: that of the smooth cache fills
static const int GHOST_MSG_PRIORITY = -10000000;

/// @brief After the recording pass of a cleaning call: build this process's
/// ghost tables and contribute their sizes (CkReduction::concat of
/// SmoothGhosts::ST_N doubles per process).
void DataManager::divBGhostSetup(const CkCallback& cb)
{
    double stats[SmoothGhosts::ST_N];
    ghosts.build(stats);
    contribute(sizeof(stats), stats, CkReduction::concat, cb);
}

/// @brief End of a cleaning call, or the start of one: delete the kept
/// copies and the tables, and the chunks of the shared list replays.
void DataManager::divBGhostFree(const CkCallback& cb)
{
    ghosts.clear();
    std::vector<SavedReplayChunk>().swap(savedReplayChunks);
    savedReplayPieces.clear();
    contribute(cb);
}

/// @brief Send BPred of the gas in the buckets each other process holds,
/// one message per process; complete when this process has also received
/// the messages of all the processes it holds buckets of.
void DataManager::divBGhostRefresh(const CkCallback& cb)
{
    cbGhost = cb;
    CkEntryOptions opts;
    opts.setPriority(GHOST_MSG_PRIORITY);
    std::vector<double> v;
    for (const SmoothGhosts::ToHolder &h : ghosts.holders) {
        v.resize(3*h.nSent);
        double *x = v.data();
        for (size_t k = 0; k < h.keys.size(); k++)
            for (int i = 0; i < h.nPart[k]; i++) {
                GravityParticle *p = &h.part[k][i];
                if (!TYPETest(p, h.iType[k]))
                    continue;
                x[0] = p->BPred().x;
                x[1] = p->BPred().y;
                x[2] = p->BPred().z;
                x += 3;
                }
        CkAssert(x == v.data() + v.size());
        thisProxy[h.iNode].divBGhostRecvRefresh(CkMyNode(), h.keys.size(),
            h.nSent, h.hash, v.size(), v.data(), &opts);
        }
    if (ghosts.arrived(ghosts.owners.size()))
        contribute(cbGhost);
}

/// @brief The buckets held from process iSrcNode; aborts if a message from
/// it does not match them.
static const SmoothGhosts::FromOwner &ghostsFrom(const SmoothGhosts &g,
    int iSrcNode, int nKeys, int64_t nPart, uint64_t hash)
{
    if (iSrcNode < 0 || iSrcNode >= (int)g.iOwnerOf.size()
        || g.iOwnerOf[iSrcNode] < 0)
        CkAbort("divB ghosts: process %d got a refresh from process %d, "
                "which it holds no bucket of\n", CkMyNode(), iSrcNode);
    const SmoothGhosts::FromOwner &o = g.owners[g.iOwnerOf[iSrcNode]];
    if (nKeys != (int)o.keys.size() || nPart != o.nPart || hash != o.hash)
        CkAbort("divB ghosts: refresh from process %d to %d has %d buckets, "
                "%lld particles, key hash %llx; expected %d, %lld, %llx\n",
                iSrcNode, CkMyNode(), nKeys, (long long)nPart,
                (unsigned long long)hash, (int)o.keys.size(),
                (long long)o.nPart, (unsigned long long)o.hash);
    return o;
}

/// @brief Write BPred from the owner process iSrcNode into every copy of its
/// buckets, in key order and in particle order within a bucket.
void DataManager::divBGhostRecvRefresh(int iSrcNode, int nKeys, int64_t nPart,
                                       uint64_t hash, int n, const double *v)
{
    const SmoothGhosts::FromOwner &o = ghostsFrom(ghosts, iSrcNode, nKeys,
                                                  nPart, hash);
    const double *x = v;
    for (int k = 0; k < nKeys; k++) {
        const int nAct = o.copies[o.iCopy[k]]->nActual;
        for (int c = o.iCopy[k]; c < o.iCopy[k+1]; c++) {
            CacheSmoothParticle *cp = o.copies[c];
            const double *y = x;
            for (int i = 0; i <= cp->end - cp->begin; i++) {
                GravityParticle *p = &cp->partCached[i];
                if (p->iType == 0)
                    continue;
                p->BPred() = Vector3D<double>(y[0], y[1], y[2]);
                y += 3;
                }
            CkAssert(y == x + 3*nAct);
            }
        x += 3*nAct;
        }
    CkAssert(x == v + n);
    if (ghosts.arrived(ghosts.owners.size()))
        contribute(cbGhost);
}

/// @brief Sum BDot over the copies of each bucket held, send the sums to the
/// owner processes and clear the copies for the next pass B; complete when
/// this process has also received the sums of all the processes that hold
/// its buckets.
void DataManager::divBGhostReturn(const CkCallback& cb)
{
    cbGhost = cb;
    CkEntryOptions opts;
    opts.setPriority(GHOST_MSG_PRIORITY);
    std::vector<double> v;
    for (const SmoothGhosts::FromOwner &o : ghosts.owners) {
        v.assign(3*o.nPart, 0.0);
        double *x = v.data();
        for (size_t k = 0; k < o.keys.size(); k++) {
            for (int c = o.iCopy[k]; c < o.iCopy[k+1]; c++) {
                CacheSmoothParticle *cp = o.copies[c];
                double *y = x;
                for (int i = 0; i <= cp->end - cp->begin; i++) {
                    GravityParticle *p = &cp->partCached[i];
                    if (p->iType == 0)
                        continue;
                    y[0] += p->BDot().x;
                    y[1] += p->BDot().y;
                    y[2] += p->BDot().z;
                    p->BDot() = 0.0;
                    y += 3;
                    }
                }
            x += 3*o.copies[o.iCopy[k]]->nActual;
            }
        CkAssert(x == v.data() + v.size());
        thisProxy[o.iNode].divBGhostRecvReturn(CkMyNode(), o.keys.size(),
            o.nPart, o.hash, v.size(), v.data(), &opts);
        }
    if (ghosts.arrived(ghosts.holders.size()))
        contribute(cbGhost);
}

/// @brief Add the BDot sums of the holder process iSrcNode to the particles
/// of its buckets.
void DataManager::divBGhostRecvReturn(int iSrcNode, int nKeys, int64_t nPart,
                                      uint64_t hash, int n, const double *v)
{
    if (iSrcNode < 0 || iSrcNode >= (int)ghosts.iHolderOf.size()
        || ghosts.iHolderOf[iSrcNode] < 0)
        CkAbort("divB ghosts: process %d got a return from process %d, "
                "which holds none of its buckets\n", CkMyNode(), iSrcNode);
    const SmoothGhosts::ToHolder &h = ghosts.holders[ghosts.iHolderOf[iSrcNode]];
    if (nKeys != (int)h.keys.size() || nPart != h.nSent || hash != h.hash)
        CkAbort("divB ghosts: return from process %d to %d has %d buckets, "
                "%lld particles, key hash %llx; expected %d, %lld, %llx\n",
                iSrcNode, CkMyNode(), nKeys, (long long)nPart,
                (unsigned long long)hash, (int)h.keys.size(),
                (long long)h.nSent, (unsigned long long)h.hash);
    const double *x = v;
    for (int k = 0; k < nKeys; k++)
        for (int i = 0; i < h.nPart[k]; i++) {
            GravityParticle *p = &h.part[k][i];
            if (!TYPETest(p, h.iType[k]))
                continue;
            // other holders may add to the same particle at the same time
            atomicAdd(p->BDot().x, x[0]);
            atomicAdd(p->BDot().y, x[1]);
            atomicAdd(p->BDot().z, x[2]);
            x += 3;
            }
    CkAssert(x == v + n);
    if (ghosts.arrived(ghosts.holders.size()))
        contribute(cbGhost);
}
#endif
