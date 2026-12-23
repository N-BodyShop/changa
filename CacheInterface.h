#ifndef __CACHEINTERFACE_H__
#define __CACHEINTERFACE_H__

/** @file CacheInterface.h
 *
 *  Declares the interfaces used by the CacheManager: the software
 *  cache for requesting off processor particle and node data.
 */

#include <CkCache.h>
#if CHANGA_SMPCACHE
#include <CkTreeCache.h>
#include <atomic>
#endif
#include "config.h"
#include "gravity.h"
#include "GenericTreeNode.h"
#include "keytype.h"

/// Space in front of each node of a node cache fill message, where
/// EntryTypeGravityNode::unpackSingle() stores the message pointer.
static const int PAD_reply = sizeof(Tree::NodeKey);  // Assume this is bigger
                                                 // than a pointer

/*********************************************************
 * Gravity interface: Particles
 *********************************************************/

/// @brief The data in a GravityParticle cache entry.
class CacheParticle {
public:
  /// Message containing the data for this entry.
  CkCacheFillMsg<KeyType> *msg;
  /// Index of the first particle in the home processor's myParticles array.
  int begin;
  /// Index of the last particle in the home processor's myParticles array.
  int end;
  /// The rest of the structure is an array of particles.  Declared as
  /// length 1, but can be arbitrary length.  It is assumed that these
  /// particles are contiguous in the myParticles array.
  ExternalGravityParticle part[1];
};

/// @brief Cache interface to particles for the gravity calculation.
/// This is a read-only cache of particles.
class EntryTypeGravityParticle : public CkCacheEntryType<KeyType> {
public:
  EntryTypeGravityParticle();
  /// @brief Request a bucket of particles from a TreePiece.
  void * request(CkArrayIndexMax&, KeyType);
  /// @brief Return data from fufilled cache request.
  void * unpack(CkCacheFillMsg<KeyType> *, int, CkArrayIndexMax &);
  /// @brief Do nothing: this is a read-only cache.
  void writeback(CkArrayIndexMax&, KeyType, void *);
  /// @brief free cached data.
  void free(void *);
  /// @brief return size of cached data.
  int size(void *);
  
  /// @brief callback to TreePiece after data is received.
  static void callback(CkArrayID, CkArrayIndexMax&, KeyType, CkCacheUserData &, void*, int);
};

/*********************************************************
 * Smooth interface: Particles
 *********************************************************/

/// @brief particle data in the smooth particle cache messages
class CacheSmoothParticle {
public:
    int begin;  ///< Beginning particle number
    int end;    ///< ending Particle number
    int nActual; ///< actual number of particles sent
    int bWriteback; ///< owner expects the cached copies back (bScatter())
    int iWbRecord; ///< SmoothRecord of the writeback (iWritebackRecord())
    int iFillRecord; ///< SmoothRecord of this fill (iFillRecord())
    int bKeep; ///< the copy outlives the pass as a ghost (SmoothParams::iNbrs 1)
    int iOwnerNode; ///< process of the bucket's owner
    KeyType key; ///< Key of this bucket (for writeback)
    GravityParticle *partCached;        ///< particle data
    extraSPHData *extraSPHCached;       ///< particle extraData
    ExternalSmoothParticle partExt[1];  ///< particle data in the message
};

/// @brief One particle of a compact writeback: the fields a cleaning pass B
/// combine reads, instead of a whole ExternalSmoothParticle
struct CompactSmoothWriteback {
    int iBucketOff;
    double BDot[3];
    double BCleanDot;
    double divB;
};

/// @brief One particle of a compact fill: what the cleaning passes read of
/// a neighbour, instead of a whole ExternalSmoothParticle
struct CompactSmoothFill {
    int iBucketOff;
    unsigned int iType;
    int rung;
    double position[3];
    double mass;
    double fDensity;
#ifdef MHD
    double BPred[3];
    double BCleanPred;
#endif
#ifdef CORRPARTITION
    double fDivvCGradH;
#endif
};

/// @brief One particle of a pre-force fill (SR_PREFORCE): what
/// PreForceGradientsParams, and the kNN and flag passes that wrap it, read
/// of a neighbour.
struct PreForceFill {
    int iBucketOff;
    unsigned int iType;
    int rung;
    double position[3];
    double mass;
    double fDensity;
    double vPred[3];
    double uPred;
#ifdef CORRPARTITION
    double fDensityQ;
#endif
#ifdef MHD
    double BPred[3];
#endif
};

/// @brief One particle of a pressure fill (SR_PRESSURE): what the scatter
/// and gather pressure passes read of a neighbour, also as the centre of
/// the gather's faces centred on it.  dtNew is what a copy starts from
/// where initSmoothCache() keeps it (inactive neighbours).
struct PressureFill {
    int iBucketOff;
    unsigned int iType;
    int rung;
    double position[3];
    double fBall;
    double mass;
    double fDensity;
    double vPred[3];
#ifdef NEED_DT
    double dt;
#endif
#ifdef DTADJUST
    double dtNew;
#endif
    double vSig;
    double PoverRho2;
    double uPred;
    double fMetals;
    double fMFracOxygen;
    double fMFracIron;
#ifdef DIFFUSION
    double diff;
#endif
#ifdef SUPERBUBBLE
    double fThermalCond;
#endif
#ifdef HYPCOND
    double c;
    double QCondPred[3];
#endif
#ifdef ISPH
    double IgrD[3];
    double IgrOD[3];
#endif
#ifdef CORRPARTITION
    double fDensityQ;
    double fDivvCGradH;
    double faceNorm;
#endif
#ifdef CORRPARTITION_AV
    double CullenAlpha;
#endif
#ifdef MHD
    double BPred[3];
    double BCleanPred;
#endif
#ifdef RECONSTRUCTION
    double dvdxD[3];
    double dvdxOD[3];
#ifdef MHD
    double dBdxD[3];
    double dBdxUOD[3];
    double dBdxLOD[3];
#endif
#endif
};

/// @brief One particle of a scatter pressure writeback (SR_PRESSURE): what
/// PressureSmoothParams::combSmoothCache() reads.
struct PressureWriteback {
    int iBucketOff;
    double treeAcceleration[3];
    double PdV;
    double uDotPdV;
    double uDotDiff;
    double uDotAV;
    double mumax;
#ifdef DTADJUST
    double dtNew;
#endif
#ifdef DIFFUSION
    double fMetalsDot;
    double fMFracOxygenDot;
    double fMFracIronDot;
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
    double fDivv_PdV;
#endif
#ifdef MHD
    double BDot[3];
    double divB;
    double curlB[3];
    double BCleanDot;
#endif
};

/// @brief One particle of a gather pressure writeback (SR_DTNEW): the
/// gathers write only dtNew to a neighbour, and the accumulators of its
/// copy keep initSmoothCache()'s zeros.
struct DtNewWriteback {
    int iBucketOff;
    double dtNew;
};

/// Bytes before the particle records of a smooth fill or writeback message
static const size_t CacheSmoothParticleHeader =
    sizeof(CacheSmoothParticle) - sizeof(ExternalSmoothParticle);

/// @brief Cache interface to the particles for smooth calculations.
/// This cache is a writeback cache.
class EntryTypeSmoothParticle : public CkCacheEntryType<KeyType> {
    // N.B. can't have helpful attributes because of the static function.
public:
  EntryTypeSmoothParticle();
  /// @brief Request a bucket of particles from a TreePiece.
  void * request(CkArrayIndexMax&, KeyType);
  /// @brief Return data from fufilled cache request.
  void * unpack(CkCacheFillMsg<KeyType> *, int, CkArrayIndexMax &);
  void writeback(CkArrayIndexMax&, KeyType, void *);
  /// @brief free cached data.
  void free(void *);
  /// @brief return size of cached data.
  int size(void *);
  
  /// @brief callback to TreePiece after data is received.
  static void callback(CkArrayID, CkArrayIndexMax&, KeyType, CkCacheUserData &, void*, int);
};

/// @brief Delete a cached copy of a smooth bucket (also a kept one, which
/// EntryTypeSmoothParticle::free() leaves to the ghost tables).
void deleteSmoothCopy(CacheSmoothParticle *cPart);

/// @name The particle records of a smooth fill of kind iRecord
/// (SmoothRecord): their size, record j from a particle at bucket offset
/// off, and a copy p (extraData set) from record j.
//@{
size_t fillRecordSize(int iRecord);
void packFill(int iRecord, char *rec, int j, GravityParticle &p, int off);
void unpackFill(int iRecord, const char *rec, int j, GravityParticle *p);
//@}

/*********************************************************
 * Gravity interface: Nodes
 *********************************************************/

/// @brief Cache interface to the Tree Nodes.
class EntryTypeGravityNode : public CkCacheEntryType<KeyType> {
  void *vptr; // For saving a copy of the virtual function table.
	      // It's use will be compiler dependent.
  void unpackSingle(CkCacheFillMsg<KeyType> *, Tree::BinaryTreeNode *, int, CkArrayIndexMax &, bool);
public:
  EntryTypeGravityNode();
  void * request(CkArrayIndexMax&, KeyType);
  void * unpack(CkCacheFillMsg<KeyType> *, int, CkArrayIndexMax &);
  void writeback(CkArrayIndexMax&, KeyType, void *);
  void free(void *);
  int size(void *);
  
  static void callback(CkArrayID, CkArrayIndexMax&, KeyType, CkCacheUserData &, void*, int);
};

#if CHANGA_SMPCACHE
/*********************************************************
 * Process-shared node cache (CkTreeCacheManager, charm ck-libs/cache)
 *********************************************************/

/// @brief Placeholder the node cache puts in an empty child slot of the
/// DataManager's merged tree while the node is being fetched. Type stays
/// Invalid, so BinaryTreeNode::getChildren() reports it as NULL to the
/// tree walks; only the cache manager ever dereferences it.
class NodeCachePlaceholder : public Tree::BinaryTreeNode {
public:
  std::atomic<void*> parked_head{nullptr};  ///< parked requestors (CkTreeCache)
  std::atomic<int> request_latch{0};        ///< first PE to set it sends the request
  std::atomic<Tree::BinaryTreeNode*> replacement{nullptr}; ///< the node that took its place
  int chunk;
  NodeCachePlaceholder(Tree::NodeKey k, Tree::BinaryTreeNode *p, int c) : chunk(c) {
    key = k;
    parent = p;
  }
};

/// @brief Traits binding CkTreeCacheManager to ChaNGa's BinaryTreeNode
/// (contract documented in CkTreeCache.h and TreeCacheCore.h).
struct GravityNodeTraits {
  typedef Tree::BinaryTreeNode Node;
  typedef KeyType Key;
  static Key key(const Node *n) { return n->getKey(); }
  static Node *parent(const Node *n) { return (Node *)n->parent; }
  static void setParent(Node *n, Node *p) { n->parent = p; }
  static int branchFactor() { return 2; }
  static Node *rawChild(const Node *n, int i) { return __atomic_load_n(&n->children[i], __ATOMIC_ACQUIRE); }
  static Node *exchangeChild(Node *n, int i, Node *c) { return __atomic_exchange_n(&n->children[i], c, __ATOMIC_ACQ_REL); }
  static bool casChild(Node *n, int i, Node *&expected, Node *desired) {
    return __atomic_compare_exchange_n(&n->children[i], &expected, desired, false, __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE);
  }
  static void wireChild(Node *n, int i, Node *c) { n->children[i] = c; }
  static bool canHaveChildren(const Node *n) {
    switch (n->getType()) {
    case Tree::Bucket: case Tree::NonLocalBucket: case Tree::CachedBucket:
    case Tree::Empty: case Tree::CachedEmpty:
      return false;
    default:
      return true;
    }
  }
  static bool isPlaceholder(const Node *n) { return n->getType() == Tree::Invalid; }
  static Node *makePlaceholder(Key k, Node *p, int chunk) { return new NodeCachePlaceholder(k, p, chunk); }
  static void freePlaceholder(Node *n) { delete static_cast<NodeCachePlaceholder *>(n); }
  static int placeholderChunk(const Node *n) { return static_cast<const NodeCachePlaceholder *>(n)->chunk; }
  static std::atomic<void*> &parkedHead(Node *n) { return static_cast<NodeCachePlaceholder *>(n)->parked_head; }
  static std::atomic<int> &requestLatch(Node *n) { return static_cast<NodeCachePlaceholder *>(n)->request_latch; }
  static std::atomic<Node*> &replacement(Node *n) { return static_cast<NodeCachePlaceholder *>(n)->replacement; }
  static Node *root();   ///< the DataManager's merged tree (CacheInterface.cpp)
};

typedef CProxy_CkTreeCacheManager<KeyType, GravityNodeTraits> CProxy_NodeCache;
#else
/// The node cache: charm's per-PE CkCacheManager (configure --enable-smpcache=no).
typedef CProxy_CkCacheManager<KeyType> CProxy_NodeCache;
#endif

#endif


