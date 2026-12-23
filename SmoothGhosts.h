#ifndef SMOOTHGHOSTS_H
#define SMOOTHGHOSTS_H

/** @file SmoothGhosts.h
 *
 *  Ghost copies of other processes' particles kept between ReSmooths of
 *  unmoved particles (SmoothParams::iNbrs): the recording pass keeps the
 *  particle cache copies of its remote buckets, and the saved neighbour
 *  lists point into them.  These tables tie every kept bucket to its owner
 *  process and every bucket of this process to the processes that hold it,
 *  so that later passes need no walk and no cache: each owner pushes the
 *  changed fields to the holders and the holders return what they add.
 *  One instance per process (DataManager::ghosts).
 */

#include <vector>
#include <atomic>
#include <stdint.h>
#include "keytype.h"

class GravityParticle;
class CacheSmoothParticle;

class SmoothGhosts {
 public:
    /// A bucket of this process sent with the keep flag, recorded at the fill
    struct Sub {
        KeyType key;            ///< cache key of the bucket
        int iNode;              ///< process that requested it
        int nPart;              ///< particles in the bucket
        unsigned int iType;     ///< type of the particles sent
        GravityParticle *part;  ///< first particle of the bucket
    };
    /// A kept copy of another process's bucket in a PE's cache, recorded
    /// when the fill is unpacked
    struct Copy {
        KeyType key;            ///< cache key of the bucket
        int iNode;              ///< owner process
        CacheSmoothParticle *data;
    };
    /// The buckets this process holds from one owner process, by key
    struct FromOwner {
        int iNode;
        std::vector<KeyType> keys;
        /// copies of keys[k]: copies[iCopy[k]] to copies[iCopy[k + 1] - 1],
        /// one per PE that fetched the bucket
        std::vector<int> iCopy;
        std::vector<CacheSmoothParticle *> copies;
        int64_t nPart;          ///< particles sent per bucket, summed
        uint64_t hash;          ///< of the key list
    };
    /// The buckets of this process that one other process holds, by key
    struct ToHolder {
        int iNode;
        std::vector<KeyType> keys;
        std::vector<GravityParticle *> part;
        std::vector<int> nPart;
        std::vector<unsigned int> iType;
        int64_t nSent;          ///< particles sent per bucket, summed
        uint64_t hash;
    };
    /// Per-process sizes, as Main reports them
    enum { ST_NODE, ST_BUCKETS, ST_PARTS, ST_COPIES, ST_COPYPARTS,
           ST_OWNERS, ST_HOLDERS, ST_SENTBUCKETS, ST_SENTPARTS, ST_MB, ST_N };

    /// Recording pass, filled by each PE (rank) for itself: no lock
    std::vector<std::vector<Sub> > subsPe;
    std::vector<std::vector<Copy> > copiesPe;

    std::vector<FromOwner> owners;
    std::vector<ToHolder> holders;
    /// Index in owners / holders of each process, -1 if none
    std::vector<int> iOwnerOf;
    std::vector<int> iHolderOf;

    /// Messages handled in the current exchange, plus its broadcast
    std::atomic<int> nArrived;

    void init(int nRank);
    void addSub(int iRank, const Sub &s) { subsPe[iRank].push_back(s); }
    void addCopy(int iRank, const Copy &c) { copiesPe[iRank].push_back(c); }
    /// Builds the tables from the records of the recording pass and fills
    /// stats[ST_N] with this process's sizes
    void build(double *stats);
    /// Deletes the kept copies and empties the tables and records
    void clear();
    /// One more message (or the broadcast) of an exchange that expects
    /// nExpected messages: true for the call that completes it
    bool arrived(int nExpected);
    static uint64_t hashKeys(const std::vector<KeyType> &keys);
};

#endif
