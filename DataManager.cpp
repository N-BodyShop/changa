/** \file DataManager.cpp
 \brief Implementation of the DataManager
 \author Graeme Lufkin (gwl@u.washington.edu)
*/

#include <cstdio>
#include <unistd.h>
#include "ParallelGravity.h"
#include "DataManager.h"
#include "Reductions.h"
#include "formatted_string.h"
#include "CkLoopAPI.h"

#ifdef CUDA
#include "hapi.h"
#include "cuda_typedef.h"
#include "SFC.h"
#include "MemoryPool.h"
#include "PEList.h"
#endif

#include "Compute.h"
#include "TreeWalk.h"

void printTreeGraphViz(GenericTreeNode *node, ostream &out, const string &name);

DataManager::DataManager(const CkArrayID& treePieceID) {
  init();
  treePieces = CProxy_TreePiece(treePieceID);
}

DataManager::DataManager(CkMigrateMessage *m) : CBase_DataManager(m) {
  init();
}

void DataManager::init() {
  root = NULL;
  oldNumChunks = 0;
  chunkRoots = NULL;
#ifdef CUDA
  // This process's device (as ProjectionsControl sets it on each PE): the
  // constructing thread may not have it yet, and the pools below are set up
  // on the current device
  int numGpus;
  cudaGetDeviceCount(&numGpus);
  cudaSetDevice(CmiMyNode() % numGpus);
  // Initialize host memory pool (per OS process)
  hostPoolInit();

  // Initialize GPU memory pool (node-level synchronization inside gpuPoolInit)
  gpuPoolInit();

  treePiecesDone = 0;
  treePiecesDonePrefetch = 0;
  bEwaldDone = false;
  PEsWantParticlesBack = 0;
  treePiecesParticlesUpdated = 0;
  memLog = new MemLog();
  lockMemLog = CmiCreateLock();
  bGpuMemLogger = 0; // Default disabled
  cpuMemLog = new MemLog();
  lockCpuMemLog = CmiCreateLock();
  bCpuMemLogger = 0; // Default disabled
  dHostPoolTargetCapacityGB = 5.0; // Default target capacity
  nHostPoolMinCapacityPerBucketMB = 50; // Default minimum per bucket
  bHostPoolDebug = 0; // Default disabled

  d_localMoments = nullptr;
  d_localParts = nullptr;
  d_localVars = nullptr;
  d_activeList = nullptr;
  bufActiveList = NULL;
  d_remoteMoments = nullptr;
  d_remoteParts = nullptr;
  ewtGPU = nullptr;
  cachedData = nullptr;
  bLocalDataTransferred.store(false);
  bRemoteDataTransferred.store(false);
#endif
  Cool = CoolInit();
  iCoolTimeGen = 0;
  lockCoolTime = CmiCreateLock();
  LWData = LymanWernerTableInit();
  starLog = new StarLog();
  hmStarLog = new HMStarLog();
  lockStarLog = CmiCreateLock();
  lockHMStarLog = CmiCreateLock();
  lockShuffle = CmiCreateLock();
  nShuffleFillPending = 0;
  lockSmoothSetup = CmiCreateLock();
  nSmoothSetupExpected = 0;
  lockSavedReplay = CmiCreateLock();
  nSavedReplayExpected = 0;
  for(int i = 0; i < nPartShareShards; i++)
    partShareShards[i].lock = CmiCreateLock();
  lockProcMoments = CmiCreateLock();
  nProcMomentsPieces = 0;
  for(int i = 0; i < nProcMomentsShards; i++)
    procMomentsShards[i].lock = CmiCreateLock();
  for(int i = 0; i < nMomentsServerShards; i++)
    momentsServerShards[i].lock = CmiCreateLock();
  nOwnerNode = 0;
  ghosts.init(CkMyNodeSize());
}

/// @brief A piece of this process starts the remote part of its tree build.
void DataManager::procMomentsEnter() {
  CmiLock(lockProcMoments);
  nProcMomentsPieces++;
  CmiUnlock(lockProcMoments);
}

/// @brief A piece of this process has finished its tree build.  With none
/// left, no piece waits for an entry, and the table is emptied for the
/// next tree build.
void DataManager::procMomentsLeave() {
  CmiLock(lockProcMoments);
  if(nProcMomentsPieces > 0 && --nProcMomentsPieces == 0) {
    for(int i = 0; i < nProcMomentsShards; i++) {
      CmiLock(procMomentsShards[i].lock);
      procMomentsShards[i].table.clear();
      CmiUnlock(procMomentsShards[i].lock);
    }
  }
  CmiUnlock(lockProcMoments);
}

/// @brief Piece @a piece needs the moments of the remote node @a key.
/// @return PROC_MOMENTS_SEND if no piece of this process has asked for them
/// yet (the caller sends the request), PROC_MOMENTS_WAIT if the request is
/// out (the reply will be passed on to @a piece), PROC_MOMENTS_READY if the
/// reply is here (copied into @a reply).
int DataManager::procMomentsRequest(Tree::NodeKey key, int piece,
                                    ProcMoments &reply) {
  int ret;
  ProcMomentsShard &sh = procMomentsShard(key);
  CmiLock(sh.lock);
  auto ins = sh.table.emplace(key, ProcMoments());
  ProcMoments &e = ins.first->second;
  if(ins.second) {
    e.requester = piece;
    e.bFilled = false;
    ret = PROC_MOMENTS_SEND;
  } else if(e.bFilled) {
    reply = e;
    ret = PROC_MOMENTS_READY;
  } else {
    e.waiting.push_back(piece);
    ret = PROC_MOMENTS_WAIT;
  }
  CmiUnlock(sh.lock);
  return ret;
}

/// @brief The reply for @a key has reached the piece that asked for it:
/// store it, and return in @a waiting the pieces to pass it on to.
void DataManager::procMomentsArrived(Tree::NodeKey key,
                                     const ProcMoments &reply,
                                     std::vector<int> &waiting) {
  ProcMomentsShard &sh = procMomentsShard(key);
  CmiLock(sh.lock);
  auto it = sh.table.find(key);
  CkAssert(it != sh.table.end() && !it->second.bFilled);
  if(it != sh.table.end() && !it->second.bFilled) {
    ProcMoments &e = it->second;
    waiting.swap(e.waiting);
    const int requester = e.requester;
    e = reply;
    e.requester = requester;
    e.bFilled = true;
    e.waiting.clear();
  }
  CmiUnlock(sh.lock);
}

/// @brief Piece @a piece of this process starts a tree build: @a tp if it
/// builds its local tree in TreePiece::mergeNonLocalRequestsDone(), else
/// NULL (its moment requests go to the piece).
void DataManager::momentsServerStart(int piece, TreePiece *tp) {
  MomentsServerShard &sh = momentsServerShards[piece % nMomentsServerShards];
  CmiLock(sh.lock);
  if(tp != NULL) {
    MomentsServer &e = sh.pieces[piece];
    e.tp = tp;
    e.bBuilt = false;
    e.pending.clear();
  } else {
    sh.pieces.erase(piece);
  }
  CmiUnlock(sh.lock);
}

/// @brief Piece @a piece has built its local tree: the requests that
/// waited for it go to the node queue in chunks, for any PE to answer.
void DataManager::momentsServerBuilt(int piece) {
  MomentsServerShard &sh = momentsServerShards[piece % nMomentsServerShards];
  std::vector<std::pair<Tree::NodeKey, int> > pend;
  CmiLock(sh.lock);
  auto it = sh.pieces.find(piece);
  if(it != sh.pieces.end()) {
    it->second.bBuilt = true;
    pend.swap(it->second.pending);
  }
  CmiUnlock(sh.lock);
  const int nChunk = 8;
  Tree::NodeKey keys[nChunk];
  int senders[nChunk];
  CkEntryOptions opts;
  opts.setPriority((unsigned int) -110000000);
  for(size_t i = 0; i < pend.size(); i += nChunk) {
    const int n = std::min((size_t)nChunk, pend.size() - i);
    for(int j = 0; j < n; j++) {
      keys[j] = pend[i + j].first;
      senders[j] = pend[i + j].second;
    }
    thisProxy[CkMyNode()].requestRemoteMomentsNode(n, keys, piece, senders,
                                                   &opts);
  }
}

/// @brief Moment requests for nodes @a keys of piece @a piece, from pieces
/// @a senders; runs on any PE of the process.  Once the local tree of
/// @a piece is built, its Internal and Bucket nodes stay as they are until
/// the next tree build, so any PE can answer for them.  Requests that
/// arrive earlier wait for momentsServerBuilt(); the rest go to the piece.
void DataManager::requestRemoteMomentsNode(int n, const Tree::NodeKey *keys,
                                           int piece, const int *senders) {
  TreePiece *tp = NULL;
  MomentsServerShard &sh = momentsServerShards[piece % nMomentsServerShards];
  CmiLock(sh.lock);
  auto it = sh.pieces.find(piece);
  if(it != sh.pieces.end()) {
    MomentsServer &e = it->second;
    if(!e.bBuilt) {
      for(int i = 0; i < n; i++) e.pending.emplace_back(keys[i], senders[i]);
      CmiUnlock(sh.lock);
      return;
    }
    tp = e.tp;
  }
  CmiUnlock(sh.lock);
  CkEntryOptions opts;
  opts.setPriority((unsigned int) -110000000);
  for(int i = 0; i < n; i++)
    if(tp == NULL || !tp->serveRemoteMomentsShared(keys[i], senders[i]))
      treeProxy[piece].requestRemoteMoments(keys[i], senders[i], &opts);
}

#ifdef CUDA
/// @brief Initialize CUDA stream for this DataManager
void DataManager::createStream(const CkCallback& cb) {
  cudaStreamCreate(&stream);
  contribute(cb);
}
#endif

/**
 * Fill in responsibleIndex after ORB decomposition
 */
void DataManager::acceptResponsibleIndex(const int* responsible, const int n,
					 const CkCallback& cb) {
    responsibleIndex.resize(n);
    copy(responsible, responsible + n, responsibleIndex.begin());
    setPlaceOfPiece();
    contribute(cb);
    }

/// @brief Fill placeOfPiece from responsibleIndex, once per process
/// and decomposition, so that each TreePiece finds its place without
/// searching responsibleIndex (a search costs O(number of TreePieces)
/// per piece).
void DataManager::setPlaceOfPiece() {
  placeOfPiece.assign(numTreePieces, (int)responsibleIndex.size());
  for(int i = (int)responsibleIndex.size() - 1; i >= 0; i--)
    placeOfPiece[responsibleIndex[i]] = i;
}

/// @brief A local TreePiece's domain received no particles in a re-sort
/// into the old domains.
/// @param place The domain's place in responsibleIndex.
/// @param nBefore Particles the piece held before the re-sort.
void DataManager::noteEmptiedPlace(int place, int nBefore) {
  CmiLock(__nodelock);
  emptiedPlaces.push_back(place);
  emptiedPlaces.push_back(nBefore);
  CmiUnlock(__nodelock);
}

/// @brief Contribute the (place, particles before) pairs of this
/// process's emptied domains to a set reduction, and forget them.
void DataManager::collectEmptiedDomains(const CkCallback& cb) {
  std::vector<int> mine;
  mine.swap(emptiedPlaces);
  contribute(mine.size()*sizeof(int), mine.data(), CkReduction::set, cb);
}

/// @brief Drop the domains of TreePieces that received no particles in a
/// re-sort into the old domains, as acceptFinalKeys() drops empty bins.
/// The key range of a dropped domain goes to the next domain that is
/// kept (to the last kept one at the end of the key range).  The dropped
/// ranges hold no particles, so no particle changes TreePiece.  Every
/// process gets the same list and so the same domains.
/// @param n Number of dropped places.
/// @param places Places in responsibleIndex to drop, ascending.
void DataManager::dropEmptyDomains(const int n, const int* places,
                                   const CkCallback& cb) {
  const int nDom = responsibleIndex.size();
  CkAssert(n < nDom);
  std::vector<char> drop(nDom, 0);
  for(int i = 0; i < n; i++)
    drop[places[i]] = 1;

  std::vector<int> kept;
  kept.reserve(nDom - n);
  for(int i = 0; i < nDom; i++)
    if(!drop[i])
      kept.push_back(i);

  // Kept domain j ends where domain kept[j] ended, so it also takes the
  // dropped domains just before it; the last one ends at the last key.
  const int nKept = kept.size();
  std::vector<SFC::Key> keys(nKept + 1);
  std::vector<int> resp(nKept);
  std::vector<int> counts(nKept);
  keys[0] = boundaryKeys[0];
  for(int j = 0; j < nKept; j++) {
    const int i = kept[j];
    resp[j] = responsibleIndex[i];
    counts[j] = particleCounts[i];
    keys[j + 1] = (j + 1 < nKept) ? boundaryKeys[i + 1] : boundaryKeys[nDom];
  }

  boundaryKeys.swap(keys);
  responsibleIndex.swap(resp);
  particleCounts.swap(counts);
  setPlaceOfPiece();
  contribute(cb);
}

void DataManager::acceptFinalKeys(const SFC::Key* keys, const int* responsible, uint64_t* bins, const int n, const CkCallback& cb) {

  //should not assign responsibility or place to a treepiece that will get no particles
  int ignored = 0;
  for (int i = 0; i < n - 1; i ++){
    if (bins[i] == 0)
      ignored++;
  }
  boundaryKeys.resize(n - ignored);
  responsibleIndex.resize(n - 1 - ignored);
  particleCounts.resize(n - 1 - ignored);

  //if all treepieces receiving particles, copy everything
  if (ignored == 0){
    copy(keys, keys + n, boundaryKeys.begin());
    copy(responsible, responsible + n - 1, responsibleIndex.begin());
    copy(bins, bins + n - 1, particleCounts.begin());
  } else {
    boundaryKeys[0] = keys[0];
    int idx = 0;
    int last = 0;
      
    for (int i = 0; i < n; i ++){
      //skip empty treepieces by copying in chunks
      if (bins[i] == 0 || i == n - 1){
	copy(keys + last + 1, keys + i + 1, boundaryKeys.begin() + idx + 1);
	copy(responsible + last, responsible + i, responsibleIndex.begin() + idx);
	copy(bins + last, bins + i, particleCounts.begin() + idx);
	idx += i - last;
	last = i+1;

      } 
    }
    // Trailing empty bins have no next domain to absorb them: the last
    // kept domain takes them, so the domains still end at the last key,
    // as when no bin is empty.
    boundaryKeys.back() = keys[n - 1];
  }

  setPlaceOfPiece();

  if(verbosity >= 3 && CkMyPe()==0){
    std::vector<int>::iterator iter1;
    std::vector<int>::iterator iter2;
    CkPrintf("responsible,particleCounts:");
    for(iter1=responsibleIndex.begin(),iter2=particleCounts.begin();iter1!=responsibleIndex.end();iter1++,iter2++){
      CkPrintf("(%d,%d),",*iter1,*iter2);
    }
    CkPrintf("\n");
    std::vector<SFC::Key>::iterator iter3;
    CkPrintf("Keys:");
    for(iter3=boundaryKeys.begin();iter3!=boundaryKeys.end();iter3++){
      CkPrintf("%s,", make_formatted_string(*iter3).c_str());
    }
    CkPrintf("\n");
  }

  CkCallback unshuffleCallback(CkIndex_TreePiece::unshuffleParticles(0),treePieces);

  contribute(sizeof(CkCallback), &cb, callbackReduction, unshuffleCallback);
}

///
/// @brief Class to represent key pairs that are to be sorted on the
/// first key of the pair.
///
class KeyDouble {
  SFC::Key first;
  SFC::Key second;
public:
  inline bool operator<(const KeyDouble& k) const {
    return first < k.first;
  }
};


/// @brief Register a TreePiece's outgoing bins for the node-aggregated
/// particle exchange (bNodeShuffle).
///
/// Called on the piece's own PE from TreePiece::unshuffleParticles,
/// after computeShuffleBins().  The bins are read by startNodeShuffle()
/// once the array reduction that follows has completed.
void DataManager::registerShuffle(TreePiece *tp) {
  CmiLock(lockShuffle);
  shufflePieces.push_back(tp);
  CmiUnlock(lockShuffle);
}

/// @brief Reduction target: every TreePiece has registered its bins
/// and contributed its (index, node) pair.
///
/// Builds the piece-to-node map, sizes one NodeShuffleBuf per
/// destination node with data, assigns every bin its offsets in that
/// message, then asks each local piece to copy its bins in
/// (TreePiece::fillNodeShuffle, which runs in parallel on the pieces'
/// PEs).  The last piece to finish sends the messages
/// (nodeShuffleFillDone).
void DataManager::startNodeShuffle(CkReductionMsg *msg) {
  nodeOfPiece.assign(numTreePieces, -1);
  CkReduction::setElement *el = (CkReduction::setElement *)msg->getData();
  while(el != NULL) {
    int *d = (int *)el->data;
    nodeOfPiece[d[0]] = d[1];
    el = el->next();
  }
  delete msg;

  int nNodes = CkNumNodes();
  std::vector<int> nBins(nNodes, 0), nPart(nNodes, 0), nGas(nNodes, 0),
      nStar(nNodes, 0), nLoads(nNodes, 0);
  for(size_t i = 0; i < shufflePieces.size(); i++) {
    std::vector<ShuffleBin> &bins = shufflePieces[i]->myShuffleBins;
    for(size_t j = 0; j < bins.size(); j++) {
      ShuffleBin &b = bins[j];
      b.srcIndex = i;
      b.destNode = nodeOfPiece[b.destPiece];
      CkAssert(b.destNode >= 0 && b.destNode < nNodes);
      b.iBin = nBins[b.destNode]++;
      b.iPart = nPart[b.destNode];
      nPart[b.destNode] += b.nPart;
      b.iGas = nGas[b.destNode];
      nGas[b.destNode] += b.nGas;
      b.iStar = nStar[b.destNode];
      nStar[b.destNode] += b.nStar;
      b.iLoad = nLoads[b.destNode];
      nLoads[b.destNode] += b.nLoads;
    }
  }

  outShuffleBufs.assign(nNodes, (NodeShuffleBuf *)NULL);
  int nMsgs = 0;
  long nSent = 0;
  for(int n = 0; n < nNodes; n++) {
    if(nBins[n] == 0)
      continue;
    if(n == CkMyNode()) {
      // intra-process: destination pieces copy straight out of the
      // source pieces' arrays (handed over in fillNodeShuffle)
      outShuffleBufs[n] = new NodeShuffleBuf(CkMyNode(), nBins[n], nLoads[n],
                                             (int)shufflePieces.size());
      outShuffleBufs[n]->nPart = nPart[n];
      outShuffleBufs[n]->nGas = nGas[n];
      outShuffleBufs[n]->nStar = nStar[n];
    }
    else {
      // inter-process: arrays owned by the holder, sent as one
      // nocopypost buffer
      outShuffleBufs[n] = new NodeShuffleBuf(CkMyNode(), nBins[n], nPart[n],
                                             nGas[n], nStar[n], nLoads[n]);
    }
    nMsgs++;
    nSent += nPart[n];
  }
  if(verbosity >= 2) {
    // Every bin is one (source piece, destination piece) pair with
    // particles, i.e. exactly one message of the per-piece path.
    long nBinsTotal = 0;
    for(int n = 0; n < nNodes; n++)
      nBinsTotal += nBins[n];
    fprintf(stderr, "Node %d PE %d: node shuffle: %d pieces send %ld particles in %d node transfers; %ld bins (= per-piece messages)\n",
             CkMyNode(), CkMyPe(), (int)shufflePieces.size(), nSent, nMsgs,
             nBinsTotal);
  }

  nShuffleFillPending = shufflePieces.size();
  if(nShuffleFillPending == 0) {
    // No particles on this node; nothing to fill or send.
    outShuffleBufs.clear();
    return;
  }
  for(size_t i = 0; i < shufflePieces.size(); i++)
    treePieces[shufflePieces[i]->thisIndex].fillNodeShuffle();
}

/// @brief A local TreePiece has copied its bins into the node
/// messages; the last one to do so sends them.
///
/// Called on the pieces' PEs.  The message for this node itself is
/// delivered by a direct call, outside the lock.
void DataManager::nodeShuffleFillDone() {
  CmiLock(lockShuffle);
  int left = --nShuffleFillPending;
  CmiUnlock(lockShuffle);
  if(left > 0)
    return;
  std::vector<NodeShuffleBuf *> bufs;
  bufs.swap(outShuffleBufs);
  shufflePieces.clear();
  NodeShuffleBuf *mine = NULL;
  for(size_t n = 0; n < bufs.size(); n++) {
    NodeShuffleBuf *b = bufs[n];
    if(b == NULL)
      continue;
    if((int)n == CkMyNode()) {
      mine = b;
    }
    else {
      // The particle, gas and star arrays travel as one byte buffer in
      // nocopypost chunks; every chunk carries the bin table so that
      // the receiver can set up its landing buffer from whichever chunk
      // arrives first.  The holder stays alive until the completion
      // callbacks of all chunks have arrived.
      int nChunks = b->nChunks();
      b->nChunksPending = nChunks;
      CmiLock(lockShuffle);
      sentShuffleBufs.push_back(b);
      CmiUnlock(lockShuffle);
      CkCallback cb(CkIndex_DataManager::nodeShuffleSent(NULL),
                    dMProxy[CkMyNode()]);
      if(verbosity >= 2)
        fprintf(stderr, "Node %d PE %d: node shuffle: zero-copy send to node %d: %d bins, %d particles, %zu bytes in %d chunks, source %p\n",
                CkMyNode(), CkMyPe(), (int)n, b->nBins, b->nPart, b->nBytes, nChunks, (void *)b->data);
      for(int c = 0; c < nChunks; c++) {
        size_t off = (size_t)c*NODE_SHUFFLE_CHUNK_BYTES;
        int len = (int)std::min((size_t)NODE_SHUFFLE_CHUNK_BYTES, b->nBytes - off);
        dMProxy[n].acceptNodeShuffle(CkMyNode(), b->nBins, b->bins,
            b->nLoads, b->loads, b->parts_per_phase,
            b->nPart, b->nGas, b->nStar,
            c, off, len, CkSendBuffer(b->data + off, cb));
      }
    }
  }
  if(mine != NULL)
    deliverNodeShuffle(mine);
}


/// @brief Completion of the nocopypost transfer of one chunk of a node
/// send; the holder (and its arrays) is freed after its last chunk.
void DataManager::nodeShuffleSent(CkDataMsg *msg) {
  CkNcpyBuffer *src = (CkNcpyBuffer *)(msg->data);
  const char *ptr = (const char *)src->ptr;
  NodeShuffleBuf *found = NULL;
  NodeShuffleBuf *done = NULL;
  CmiLock(lockShuffle);
  for(size_t i = 0; i < sentShuffleBufs.size(); i++) {
    NodeShuffleBuf *b = sentShuffleBufs[i];
    if(ptr >= b->data && ptr < b->data + b->nBytes) {
      found = b;
      if(--b->nChunksPending == 0) {
        done = b;
        sentShuffleBufs.erase(sentShuffleBufs.begin() + i);
      }
      break;
    }
  }
  CmiUnlock(lockShuffle);
  delete msg;
  if(verbosity >= 2)
    fprintf(stderr, "Node %d PE %d: node shuffle: chunk sent, source %p%s\n",
            CkMyNode(), CkMyPe(), (const void *)ptr,
            found == NULL ? " (UNKNOWN BUFFER)" : "");
  CkAssert(found != NULL);
  delete done;
}

/// @brief Post entry method of one chunk of a node receive: the first
/// chunk to arrive from a source node allocates the landing buffer for
/// all of them; post this chunk's part of it.  Runs when the metadata
/// (bin table, loads) arrives, before the data.
void DataManager::acceptNodeShuffle(int srcNode, int nBins, ShuffleBin *bins,
    int nLoads, double *loads, unsigned int *parts,
    int nPart, int nGas, int nStar,
    int iChunk, size_t offset, int nBytes, char *data,
    CkNcpyBufferPost *ncpyPost) {
  // Record the landing buffer BEFORE matching and posting: the data
  // entry method may run before this one returns (the transfer can
  // complete inside the runtime calls below when the peer answers
  // within the same progress call), and it must find the entry.
  CmiLock(lockShuffle);
  NodeShuffleBuf *b;
  std::map<int, NodeShuffleBuf *>::iterator it = postedShuffleBufs.find(srcNode);
  if(it == postedShuffleBufs.end()) {
    b = new NodeShuffleBuf(srcNode, nBins, nPart, nGas, nStar, nLoads);
    memcpy(b->bins, bins, nBins*sizeof(ShuffleBin));
    if(nLoads > 0) {
      memcpy(b->loads, loads, nLoads*sizeof(double));
      memcpy(b->parts_per_phase, parts, nLoads*sizeof(unsigned int));
    }
    b->nChunksPending = b->nChunks();
    postedShuffleBufs[srcNode] = b;
  }
  else
    b = it->second;
  CmiUnlock(lockShuffle);
  CkAssert(offset + nBytes <= b->nBytes);
  if(verbosity >= 2)
    fprintf(stderr, "Node %d PE %d: node shuffle: post for source node %d chunk %d: %d bins, %d particles, %d bytes, landing %p\n",
             CkMyNode(), CkMyPe(), srcNode, iChunk, nBins, nPart, nBytes,
             (void *)(b->data + offset));
  // Tag: unique per (chunk, source node) on this node; one transfer per
  // source node per decomposition, and decompositions do not overlap.
  int tag = iChunk*CkNumNodes() + srcNode;
  CkMatchBuffer(ncpyPost, 0, tag);
  CkPostBuffer(b->data + offset, nBytes, tag);
}

/// @brief One chunk of a node receive has landed in the posted buffer;
/// after the last chunk, hand the bins to the destination pieces.
void DataManager::acceptNodeShuffle(int srcNode, int nBins, ShuffleBin *bins,
    int nLoads, double *loads, unsigned int *parts,
    int nPart, int nGas, int nStar,
    int iChunk, size_t offset, int nBytes, char *data) {
  if(verbosity >= 2)
    fprintf(stderr, "Node %d PE %d: node shuffle: data from source node %d chunk %d: %d bins, %d particles, %d bytes, data %p\n",
             CkMyNode(), CkMyPe(), srcNode, iChunk, nBins, nPart, nBytes,
             (void *)data);
  CmiLock(lockShuffle);
  std::map<int, NodeShuffleBuf *>::iterator it = postedShuffleBufs.find(srcNode);
  if(it == postedShuffleBufs.end())
    CkAbort("node shuffle: data arrived from node %d with no posted buffer", srcNode);
  NodeShuffleBuf *b = it->second;
  // Checked before the decrement: once another chunk's entry has seen
  // the count reach zero, b can be delivered and freed.
  CkAssert(data == b->data + offset);
  int left = --b->nChunksPending;
  if(left == 0)
    postedShuffleBufs.erase(it);
  CmiUnlock(lockShuffle);
  if(left == 0)
    deliverNodeShuffle(b);
}

/// @brief Hand every bin of a received (or local) node buffer to its
/// destination TreePiece.
///
/// The destination pieces on the other PEs of this process can copy
/// their bins out and release them while this loop still runs, and the
/// last release frees buf.  The loop therefore holds a reference of its
/// own until its last send, so that it never reads a freed holder.
void DataManager::deliverNodeShuffle(NodeShuffleBuf *buf) {
  const int nBins = buf->nBins;
  buf->nPending = nBins + 1;
  for(int i = 0; i < nBins; i++) {
    treePieces[buf->bins[i].destPiece].acceptNodeShuffleBin((intptr_t)buf, i);
  }
  releaseNodeShuffle(buf);
}

/// @brief A destination TreePiece is done with one bin of buf; free
/// the holder (and its message or arrays) when the last bin is released.
void DataManager::releaseNodeShuffle(NodeShuffleBuf *buf) {
  CmiLock(lockShuffle);
  int left = --buf->nPending;
  CmiUnlock(lockShuffle);
  if(left == 0)
    delete buf;
}

void DataManager::pup(PUP::er& p) {
    CBase_DataManager::pup(p);
    p | treePieces;
}

void DataManager::notifyPresence(Tree::GenericTreeNode *root, TreePiece *tp) {
  CmiLock(__nodelock);
  registeredTreePieces.push_back(TreePieceDescriptor(tp, root));
#ifdef CUDA
  registeredPEs.insert(tp->getParentPE());
#if COSMO_PRINT_BK > 1
  CkPrintf("(%d) notifyPresence called by %d, length: %d\n", CkMyPe(), tp->getIndex(), registeredTreePieces.length());
#endif
#endif
  CmiUnlock(__nodelock);
}

/// @brief A piece of this process has set up its particles for a smooth
/// pass.  Returns true for the last piece of the process to arrive, with
/// the indices of all of them in ready.  No piece migrates during a pass,
/// so the location managers' counts are the pieces that will arrive.
bool DataManager::smoothSetupArrive(int iPiece, std::vector<int> &ready)
{
    CmiLock(lockSmoothSetup);
    if(nSmoothSetupExpected == 0)
        for(int r = 0; r < CkMyNodeSize(); r++)
            nSmoothSetupExpected +=
                treePieces.ckLocalBranchOther(r)->getLocMgr()->numLocalElements();
    smoothSetupArrived.push_back(iPiece);
    const bool bLast = (int)smoothSetupArrived.size() == nSmoothSetupExpected;
    if(bLast) {
        ready.swap(smoothSetupArrived);
        nSmoothSetupExpected = 0;
        }
    CmiUnlock(lockSmoothSetup);
    return bLast;
}

/// @brief A piece of this process has set up a ReSmooth over saved
/// neighbour lists (TreePiece::reSmoothSaved).  Returns true for the last
/// piece of the process to arrive, with all of them and the ranks of their
/// PEs in pieces.
bool DataManager::savedReplayArrive(TreePiece *tp,
                                    std::vector<std::pair<int, TreePiece *> > &pieces)
{
    CmiLock(lockSavedReplay);
    if(nSavedReplayExpected == 0)
        for(int r = 0; r < CkMyNodeSize(); r++)
            nSavedReplayExpected +=
                treePieces.ckLocalBranchOther(r)->getLocMgr()->numLocalElements();
    savedReplayArrived.push_back(std::make_pair(CkMyRank(), tp));
    const bool bLast = (int)savedReplayArrived.size() == nSavedReplayExpected;
    if(bLast) {
        pieces.swap(savedReplayArrived);
        nSavedReplayExpected = 0;
        }
    CmiUnlock(lockSavedReplay);
    return bLast;
}

/// @brief This PE missed a remote bucket's gravity particles (cache key key).
/// Returns them if another PE of the process has already fetched them.
/// Otherwise returns NULL, with bSend true if this PE must send the request
/// and false if a request is in flight; its reply is then copied here.
void *DataManager::partShareRequest(KeyType key, bool &bSend)
{
    void *data = NULL;
    PartShareShard &s = partShareShard(key);
    CmiLock(s.lock);
    auto it = s.map.find(key);
    if(it == s.map.end()) {
        s.map.emplace(key, PartShareEntry());
        bSend = true;
        }
    else {
        bSend = false;
        if(it->second.copy != NULL)
            data = it->second.copy->data;
        else
            it->second.waiters.push_back(CkMyPe());
        }
    CmiUnlock(s.lock);
    return data;
}

/// @brief A gravity particle reply arrived on this PE.  Returns true if it
/// answers the process's request: a copy is then kept for later requests and
/// waiters gets the PEs waiting for it.  Returns false for a copy forwarded
/// to a waiting PE.
bool DataManager::partShareArrived(CkCacheFillMsg<KeyType> *msg,
                                   std::vector<int> &waiters)
{
    bool bFirst = false;
    PartShareShard &s = partShareShard(msg->key);
    CmiLock(s.lock);
    auto it = s.map.find(msg->key);
    if(it != s.map.end() && it->second.copy == NULL) {
        auto *copy = (CkCacheFillMsg<KeyType> *) CkCopyMsg((void **) &msg);
        // The copy is freed by partShareClear(), not by a PE's cache.
        ((CacheParticle *) copy->data)->msg = NULL;
        it->second.copy = copy;
        waiters.swap(it->second.waiters);
        bFirst = true;
        }
    CmiUnlock(s.lock);
    return bFirst;
}

/// @brief Free the copies of a shared gravity particle map.
template <class Map> static void freePartShareCopies(Map &m)
{
    for(auto &e : m)
        if(e.second.copy != NULL) CkFreeMsg(e.second.copy);
    m.clear();
}

/// @brief Drop the shared gravity particles of the previous tree.  The map
/// is only swapped out here; a low-priority message frees its copies, so
/// the tree build does not wait for the frees.
void DataManager::partShareClear()
{
    bool bFree = false;
    for(PartShareShard &s : partShareShards) {
        std::map<KeyType, PartShareEntry> older;
        CmiLock(s.lock);
        older.swap(s.old);   // not freed yet: free it here
        s.old.swap(s.map);
        bFree |= !s.old.empty();
        CmiUnlock(s.lock);
        freePartShareCopies(older);
        }
    if(bFree) {
        CkEntryOptions opts;
        opts.setPriority((unsigned int) 2000000000);
        thisProxy[CkMyNode()].freeOldPartShare(&opts);
        }
}

/// @brief Free the swapped-out shared gravity particles (partShareClear()).
void DataManager::freeOldPartShare()
{
    for(PartShareShard &s : partShareShards) {
        std::map<KeyType, PartShareEntry> old;
        CmiLock(s.lock);
        old.swap(s.old);
        CmiUnlock(s.lock);
        freePartShareCopies(old);
        }
}

/// \brief Clear registeredTreePieces on this node.
void DataManager::clearRegisteredPieces(const CkCallback& cb) {
    registeredTreePieces.removeAll();
    // pieces that have moved away since the last tree build
    for(int i = 0; i < nMomentsServerShards; i++)
        momentsServerShards[i].pieces.clear();
    if(nOwnerNode != (int)numTreePieces) {
        ownerNode.reset(new std::atomic<int>[numTreePieces]);
        for(unsigned int i = 0; i < numTreePieces; i++)
            ownerNode[i].store(-1, std::memory_order_relaxed);
        nOwnerNode = numTreePieces;
    }
#ifdef CUDA
    registeredPEs.clear();
#endif
    contribute(cb);
}

/// \brief Build a local tree inside the node.
///
/// This will be an exact superset of all the trees in this
/// processor. Only the minimum number of nodes is duplicated.  The
/// actual treebuilding is in a call to DataManager::buildProcessorTree.
/// @param msg contains the callback for when we are done.
///
void DataManager::combineLocalTrees(CkReductionMsg *msg) {
  // Shared particles of the old tree's buckets: the previous gravity
  // walks, the only users, have finished.
  partShareClear();
  int totalChares = registeredTreePieces.size();
  if (totalChares > 0) {
#ifdef PRINT_MERGED_TREE
    auto fout = make_formatted_string("cache.%d.dot",CkMyPe());
    ofstream ofs(fout.c_str());
#endif

#ifdef PRINT_MERGED_TREE
    for(int i = 0; i < registeredTreePieces.length(); i++){
      ostringstream oss;
      ostringstream name;

      oss << "tree." << registeredTreePieces[i].treePiece->getIndex() << "." << CkMyPe() << ".dot";
      name << "tree_" << registeredTreePieces[i].treePiece->getIndex();

      ofstream ofs1;
      ofs1.open(oss.str().c_str());
      printTreeGraphViz(registeredTreePieces[i].root,ofs1,name.str());
      ofs1.close();
    }
#endif

    // delete old tree
    for (int i = 0; i < nodeTable.length(); i++) {
      delete nodeTable[i];
    }
    nodeTable.clear();

#ifdef CUDA
    cumNumReplicatedNodes = 0;
#endif

    CkVec<Tree::GenericTreeNode*> gtn;
    for(int i = 0; i < registeredTreePieces.length(); i++){
      gtn.push_back(registeredTreePieces[i].root);
    }
    root = buildProcessorTreeShared(totalChares, &gtn[0]);

#ifdef PRINT_MERGED_TREE
    ostringstream dmName;
    dmName << "dm_" << CkMyNode();

    printTreeGraphViz(root,ofs,dmName.str());
    ofs.close();
#endif

    // select the roots for the chunks in which computation will be divided
    if (_numChunks != oldNumChunks) {
      delete[] chunkRoots;
      oldNumChunks = _numChunks;
      chunkRoots = new Tree::NodeKey[_numChunks];
      root->getChunks(_numChunks, chunkRoots);
    } else {
      // TODO: update the chunks roots accordingly to some criteria

      // For now, simply riorder the keys if we have randomization on
      // (otherwise createLookupRoots fails if they are not sorted)
      root->getChunks(_numChunks, chunkRoots);
    }
    int numMappedRoots = createLookupRoots(root, chunkRoots);
    CkAssert(numMappedRoots = _numChunks);

    //Ramdomize the prefetchRoots
    if(_randChunks){
      for (int i=_numChunks; i>1; --i) {
        int r = rand();
        int k = (int) ((((float)r) * i) / (((float)RAND_MAX) + 1));
        Tree::NodeKey tmp = chunkRoots[i-1];
        chunkRoots[i-1] = chunkRoots[k];
        chunkRoots[k] = tmp;
      }
    }

    TreePiece *tp = registeredTreePieces[0].treePiece;
    // Get periodic parameters into DataManager
    // and build Ewald Table for use by all TPs on this node
    if(tp->bEwald) {
        fPeriod = tp->fPeriod;
        dEwhCut = tp->dEwhCut;
        fEwCut = tp->fEwCut;
        nReplicas = tp->nReplicas;
        EwaldInit();
    }
    
  } else {
    // No piece of this process holds particles: no merged tree (and no
    // node-cache phase, see TreePiece::startGravity()).  Free the previous
    // one, whose nodes point into the pieces' old trees.
    for (int i = 0; i < nodeTable.length(); i++) {
      delete nodeTable[i];
    }
    nodeTable.clear();
    root = NULL;
  }
  contribute(*(CkCallback*)msg->getData());
  delete msg;
}

/// @brief Pick a node out of equivalent nodes on different
/// TreePieces.
/// If one of the nodes is internal to a TreePiece, return that one.
/// Otherwise pick from among the others.
/// @param n Number of equivalent nodes.
/// @param gtn Array of equivalent nodes.
/// @param nUnresolved Count of boundary nodes in the array (returned).
/// @param pickedIndex Index of picked Node.
Tree::GenericTreeNode *DataManager::pickNodeFromMergeList(int n, GenericTreeNode **gtn, int &nUnresolved, int &pickedIndex){
  int pick = -1;
  nUnresolved = 0;

  for (int i=0; i<n; ++i) {
    // buildProcessorTree reads the children of the boundary nodes next:
    // fetch them (they follow the GenericTreeNode part) with the node.
    __builtin_prefetch((char *)gtn[i] + sizeof(GenericTreeNode));
    Tree::NodeType nt = gtn[i]->getType();
    if (nt == Tree::Internal || nt == Tree::Bucket) {
      // we can use this directly, noone else can have it other than NL
      CkAssert(nUnresolved == 0);
      pickedIndex = i;
      return gtn[i];
      // no change to the count of replicated nodes
    } else if (nt == Tree::Boundary) {
      // let's count up how many boundaries we find
      pick = i;
      nUnresolved++;
    } else {
      // here it can be NonLocal, NonLocalBucket or Empty. In all cases nothing to do.
    }
  }

  if(nUnresolved == 0){
    CkAssert(pick < 0);
    // only NonLocal (or Empty). any is good
    pickedIndex = 0;
    return gtn[0];
  }
  else{
    // multiple boundary nodes: return anyone of them
    pickedIndex = pick;
    return gtn[pick];
  } 
}

const char *typeString(NodeType type);
/**
 * \brief Build common tree for all pieces in a node.
 *
 * Given an array of pointers to an identical treenode in multiple
 * treepieces, return a node whose decendents will contain the union
 * of all those trees.  This is done recursively by calling this
 * function on each of the children of the treenode.  The recursion
 * stops if we hit an node that is totally contained in a single
 * processor, or there is only one copy of the node, or we have a node
 * that is non-local to all the treepieces.
 *
 * @param n number of nodes to process.
 * @param gtn array of nodes to process.  This contains the pointers
 * to the copies in each treepiece of an identical node.
 */
Tree::GenericTreeNode *DataManager::buildProcessorTree(int n, Tree::GenericTreeNode **gtn,
                                                       CkVec<GenericTreeNode *> &table) {
#ifdef CUDA
  cumNumReplicatedNodes += (n-1);
#endif
  int nUnresolved;
  int pickedIndex;
  GenericTreeNode *pickedNode = pickNodeFromMergeList(n,gtn,nUnresolved,pickedIndex);

  /*
  ostringstream oss;
  for(int i = 0; i < n; i++){
    oss << "(" << gtn[i]->getKey() << "," << typeString(gtn[i]->getType()) << ")";
    if(gtn[i] == pickedNode) oss << " * ";
    oss << "; ";
  }
  CkPrintf("[%d] %s\n", CkMyPe(), oss.str().c_str());
  */

  if(nUnresolved <= 1){
    return pickedNode;
  }
  else{
   // more than one boundary, need recursion
    Tree::GenericTreeNode *newNode = pickedNode->clone();
#if INTERLIST_VER > 0
    //newNode->particlePointer = (GravityParticle *)0;
    //newNode->firstParticle = -1;
    //newNode->lastParticle = -1;
    newNode->startBucket = -1;
#endif
    // keep track if all the children are internal, in which case we have to
    // change this node type too from boundary to internal
    bool isInternal = true;
    table.push_back(newNode);
    CkVec<Tree::GenericTreeNode*> newgtn;
    // Recurse into common children.
    for (int child=0; child<gtn[0]->numChildren(); ++child) {
      for (int i=0; i<n; ++i) {
        if (gtn[i]->getType() == Tree::Boundary){
          GenericTreeNode *childNode = gtn[i]->getChildren(child);
          newgtn.push_back(childNode);
          //CkPrintf("[%d] (%llu,%s) add child (%llu,%s)\n", CkMyPe(), pickedNode->getKey(), typeString(pickedNode->getType()), childNode->getKey(), typeString(childNode->getType()));
        }
      }
      Tree::GenericTreeNode *ch = buildProcessorTree(newgtn.length(), &newgtn[0], table);
      newgtn.length() = 0;
      newNode->setChildren(child, ch);
      if (ch->getType() == Tree::Boundary || ch->getType() == Tree::NonLocal || ch->getType() == Tree::NonLocalBucket) isInternal = false;
    }
    if (isInternal) {
      newNode->setType(Internal);
    }
    return newNode;
  }
}

/// A subtree of the process tree that one CkLoop chunk makes
struct ProcTreeTask {
  std::vector<Tree::GenericTreeNode *> gtn; ///< the copies of its root
  Tree::GenericTreeNode *parent;            ///< the node it hangs from
  int child;                                ///< its child index there
  Tree::GenericTreeNode *result;
  CkVec<Tree::GenericTreeNode *> table;     ///< the nodes it made
};

/// Top of the process tree: as buildProcessorTree(), but the subtrees
/// nLevels below gtn become tasks (their parents record the tasks'
/// results later).  The nodes made here go into top, parents first.
Tree::GenericTreeNode *DataManager::buildProcessorTreeTop(int n,
    Tree::GenericTreeNode **gtn, int nLevels, std::vector<ProcTreeTask> &tasks,
    std::vector<Tree::GenericTreeNode *> &top) {
  int nUnresolved;
  int pickedIndex;
  GenericTreeNode *pickedNode = pickNodeFromMergeList(n,gtn,nUnresolved,pickedIndex);
  if(nUnresolved <= 1)
    return pickedNode;
  Tree::GenericTreeNode *newNode = pickedNode->clone();
#if INTERLIST_VER > 0
  newNode->startBucket = -1;
#endif
  nodeTable.push_back(newNode);
  top.push_back(newNode);
  CkVec<Tree::GenericTreeNode*> newgtn;
  for (int child=0; child<gtn[0]->numChildren(); ++child) {
    for (int i=0; i<n; ++i)
      if (gtn[i]->getType() == Tree::Boundary)
        newgtn.push_back(gtn[i]->getChildren(child));
    if (nLevels > 1)
      newNode->setChildren(child, buildProcessorTreeTop(newgtn.length(),
                                    &newgtn[0], nLevels - 1, tasks, top));
    else {
      tasks.push_back(ProcTreeTask());
      ProcTreeTask &t = tasks.back();
      t.gtn.assign(&newgtn[0], &newgtn[0] + newgtn.length());
      t.parent = newNode;
      t.child = child;
      t.result = NULL;
    }
    newgtn.length() = 0;
  }
  return newNode;
}

/// CkLoop chunk of buildProcessorTreeShared(): tasks start..end
static void procTreeChunk(int start, int end, void *result, int pnum,
                          void *param) {
  std::pair<DataManager *, std::vector<ProcTreeTask> *> *d =
    (std::pair<DataManager *, std::vector<ProcTreeTask> *> *)param;
  for (int k = start; k <= end; k++) {
    ProcTreeTask &t = (*d->second)[k];
    t.result = d->first->buildProcessorTree(t.gtn.size(), &t.gtn[0], t.table);
  }
}

/// \brief buildProcessorTree() with the subtrees below the top levels
/// shared among the PEs of the process (CkLoop): the other PEs wait for
/// the process tree anyway.  The tree is the same.
Tree::GenericTreeNode *DataManager::buildProcessorTreeShared(int n,
    Tree::GenericTreeNode **gtn) {
#ifndef CUDA
  if (bUseCkLoopPar && CkMyNodeSize() > 1) {
    std::vector<ProcTreeTask> tasks;
    std::vector<Tree::GenericTreeNode *> top;
    // About 256 subtrees, for 64 chunks of a few each
    const int nChild = gtn[0]->numChildren();
    int nLevels = 1;
    for (int m = nChild; m < 256; m *= nChild) nLevels++;
    Tree::GenericTreeNode *r = buildProcessorTreeTop(n, gtn, nLevels, tasks,
                                                     top);
    if (!tasks.empty()) {
      std::pair<DataManager *, std::vector<ProcTreeTask> *> d(this, &tasks);
      CkLoop_Parallelize(procTreeChunk, 1, &d,
                         std::min((int)tasks.size(), 64), 0,
                         (int)tasks.size() - 1);
    }
    for (size_t k = 0; k < tasks.size(); k++) {
      tasks[k].parent->setChildren(tasks[k].child, tasks[k].result);
      for (int i = 0; i < tasks[k].table.length(); i++)
        nodeTable.push_back(tasks[k].table[i]);
    }
    // A top node is internal if none of its children is boundary or
    // non-local: decide for the children first
    for (int k = (int)top.size() - 1; k >= 0; --k) {
      bool isInternal = true;
      for (int child = 0; child < top[k]->numChildren(); ++child) {
        Tree::NodeType t = top[k]->getChildren(child)->getType();
        if (t == Tree::Boundary || t == Tree::NonLocal
            || t == Tree::NonLocalBucket)
          isInternal = false;
      }
      if (isInternal)
        top[k]->setType(Internal);
    }
    return r;
  }
#endif
  return buildProcessorTree(n, gtn, nodeTable);
}

/// \brief Fill in chunkRootTable, mapping keys to nodes.
int DataManager::createLookupRoots(Tree::GenericTreeNode *node, Tree::NodeKey *keys) {
  // assumes that the keys are ordered in tree depth first!
  if (node->getKey() == *keys) {
    // ok, found a chunk root, we can end the recursion
    //CkPrintf("mapping key %s\n",keyBits(*keys,KeyBits).c_str());
    chunkRootTable[*keys] = node;
    return 1;
  }
  // need to continue the recursion on the children
  int count = 0;
  for (int i=0; i<node->numChildren(); ++i) {
    Tree::GenericTreeNode *child = node->getChildren(i);
    int partial;
    if (child != NULL) {
      // child present, get the recursion going
      partial = createLookupRoots(node->getChildren(i), keys);
      keys += partial;
    } else {
      // the child does not exist, count the keys falling under it
      Tree::NodeKey childKey = node->getChildKey(i);
      for (partial=0; ; ++partial, ++keys) {
        int k;
        for (k=0; k<NodeKeyBits-1; ++k) {
          if (childKey == ((*keys)>>k)) break;
        }
        if (((*keys)|(~0 << k)) == ~0) break;
      }
      // add the last key found to the count
      ++partial;
      ++keys;
      //CkPrintf("missed keys of %s, %d\n",keyBits(childKey,63).c_str(),partial);
    }
    count += partial;
  }
  return count;
}

/// @brief return the number of chunks and the roots of the remote
/// walk subtrees.
/// @param num number of chunks (returned)
/// @param roots roots of the chunks (returned)
/// The remote walk is broken up into "chunks", which are subtrees.
/// This method returns the number of these chunks and the roots of
/// the corresponding subtrees.

void DataManager::getChunks(int &num, Tree::NodeKey *&roots) {
  num = oldNumChunks;
  roots = chunkRoots;
}

/*
 * obtain memory utilization statistics: the resident size of the process
 * in MB, from /proc/self/statm (a read of the kernel's counters).
 * CmiMemoryUsage() (malloc's bytes in use; mallinfo2() in reconverse)
 * walks every free chunk of every malloc arena, and the walk grows as the
 * heap fragments: on one hyades node it took 33 ms at the start of a Sedov
 * 128^3 run and 60 ms after 200 big steps, 9 s of the 165 s run.  It is
 * the fallback where /proc is missing.
 */
void DataManager::memoryStats(const CkCallback& cb)
{
    int mem = -1;
    if(FILE *f = fopen("/proc/self/statm", "r")) {
        unsigned long long size = 0, resident = 0;
        if(fscanf(f, "%llu %llu", &size, &resident) == 2)
            mem = (int)(resident*sysconf(_SC_PAGESIZE)/(1024*1024));
        fclose(f);
    }
    if(mem < 0)
        mem = CmiMemoryUsage()/(1024*1024);
    contribute(sizeof(int), &mem, CkReduction::max_int, cb);
    }

/*
 * reset readonly variables after a restart
 */
void DataManager::resetReadOnly(Parameters param, const CkCallback &cb) 
{
    /*
     * Insert any variables that can change due to a restart.
     */
    _cacheLineDepth = param.cacheLineDepth;
    verbosity = param.iVerbosity;
    dExtraStore = param.dExtraStore;
    dMaxBalance = param.dMaxBalance;
    nIOProcessor = param.nIOProcessor;
    theta = param.dTheta;
    thetaMono = theta*theta*theta*theta;
#if CMK_SMP
    bUseCkLoopPar = param.bUseCkLoopPar;
#else
    bUseCkLoopPar = 0;
#endif
#ifdef CUDA
    bGpuMemLogger = param.bGpuMemLogger;
    bCpuMemLogger = param.bCpuMemLogger;
    dHostPoolTargetCapacityGB = param.dHostPoolTargetCapacityGB;
    nHostPoolMinCapacityPerBucketMB = param.nHostPoolMinCapacityPerBucketMB;
    bHostPoolDebug = param.bHostPoolDebug;
#endif
    contribute(cb);
    // parameter structure requires some cleanup
    delete param.stfm;
    free(param.csm);
    delete param.feedback;
}
  
	 
const char *typeString(NodeType type);

#ifdef CUDA
#include "HostCUDA.h"

/// @brief After all treepieces have registered, tranfer tree of entire node
/// to GPU.
void DataManager::serializeLocalTree(){
  CmiLock(__nodelock);
  treePiecesDone++;
#if COSMO_PRINT_BK > 1
  CkPrintf("(%d) serializeLocalTree treePiecesDone: %d, registered: %d\n", CkMyPe(), treePiecesDone, registeredTreePieces.length());
#endif
  if(treePiecesDone == registeredTreePieces.length()){
    treePiecesDone = 0;
    CmiUnlock(__nodelock);

    if(verbosity > 1)
        CkPrintf("[%d] Registered tree pieces length: %lu\n", CkMyPe(), registeredTreePieces.length());
    serializeLocal(root);
    if(verbosity > 1)
        CkPrintf("[%d] Registered tree pieces length after serialize local: %lu\n", CkMyPe(), registeredTreePieces.length());
  }
  else
      CmiUnlock(__nodelock);
}

/// @brief Get the data produced by DataManager::EwaldInit and launch
/// the Ewald kernel on the GPU
void DataManager::startEwaldGPU() {
  // Early exit when no Ewald work to do: no particles on this node, or GPU
  // buffers were never allocated (e.g. no-local-parts run).
  //
  // We must still call cudaFinishAllBuckets(1) here. Normally that happens in
  // finishEwaldGPU() (the callback passed to DataManagerEwald). When we skip
  // the kernel, finishEwaldGPU never runs, so we replicate its behavior here
  // to avoid deadlock: TPs are waiting for their buckets to be marked finished.
  if (savedNumTotalParticles <= 0 || d_localParts == nullptr || d_localVars == nullptr) {
    for (int i = 0; i < registeredTreePieces.length(); i++) {
        if(registeredTreePieces[i].treePiece->getNumActiveParticles() > 0) {
            int in = registeredTreePieces[i].treePiece->getIndex();
            treePieces[in].cudaFinishAllBuckets(1);
        }
    }
    return;
  }

  int nEwhLoop = ewt.size();
  if (nEwhLoop > NEWH) {
    CkAbort("DataManager::startEwaldGPU: nEwhLoop (%d) exceeds NEWH (%d); increase NEWH in EwaldCUDA.h",
            nEwhLoop, NEWH);
  }

  if(ewtGPU == nullptr) {
#ifdef PINNED_HOST_MEMORY
      const char* funcTag = "DataManager::startEwaldGPU";
      hostMalloc(&ewtGPU, sizeof(EwtData)*NEWH, funcTag);
      hostMalloc(&cachedData, sizeof(EwaldReadOnlyData), funcTag);
#else
      ewtGPU = (EwtData *) malloc(sizeof(EwtData)*NEWH);
      cachedData = (EwaldReadOnlyData *) malloc(sizeof(EwaldReadOnlyData));
#endif
  }

  MultipoleMoments *mm = &root->moments;
  for (int i=0; i<nEwhLoop; i++) {
      ewtGPU[i].hx = (cudatype) ewt[i].hx;
      ewtGPU[i].hy = (cudatype) ewt[i].hy;
      ewtGPU[i].hz = (cudatype) ewt[i].hz;
      ewtGPU[i].hCfac = (cudatype) ewt[i].hCfac;
      ewtGPU[i].hSfac = (cudatype) ewt[i].hSfac;
  }

#ifdef HEXADECAPOLE
  cachedData->momcRoot.m    = (cudatype)     momcRoot.m;
  cachedData->momcRoot.xx   = (cudatype)    momcRoot.xx;
  cachedData->momcRoot.yy   = (cudatype)    momcRoot.yy;
  cachedData->momcRoot.xy   = (cudatype)    momcRoot.xy;
  cachedData->momcRoot.xz   = (cudatype)    momcRoot.xz;
  cachedData->momcRoot.yz   = (cudatype)    momcRoot.yz;
  cachedData->momcRoot.xxx  = (cudatype)   momcRoot.xxx;
  cachedData->momcRoot.xyy  = (cudatype)   momcRoot.xyy;
  cachedData->momcRoot.xxy  = (cudatype)   momcRoot.xxy;
  cachedData->momcRoot.yyy  = (cudatype)   momcRoot.yyy;
  cachedData->momcRoot.xxz  = (cudatype)   momcRoot.xxz;
  cachedData->momcRoot.yyz  = (cudatype)   momcRoot.yyz;
  cachedData->momcRoot.xyz  = (cudatype)   momcRoot.xyz;
  cachedData->momcRoot.xxxx = (cudatype)  momcRoot.xxxx;
  cachedData->momcRoot.xyyy = (cudatype)  momcRoot.xyyy;
  cachedData->momcRoot.xxxy = (cudatype)  momcRoot.xxxy;
  cachedData->momcRoot.yyyy = (cudatype)  momcRoot.yyyy;
  cachedData->momcRoot.xxxz = (cudatype)  momcRoot.xxxz;
  cachedData->momcRoot.yyyz = (cudatype)  momcRoot.yyyz;
  cachedData->momcRoot.xxyy = (cudatype)  momcRoot.xxyy;
  cachedData->momcRoot.xxyz = (cudatype)  momcRoot.xxyz;
  cachedData->momcRoot.xyyz = (cudatype)  momcRoot.xyyz;
  cachedData->momcRoot.zz   = (cudatype)    momcRoot.zz;
  cachedData->momcRoot.xzz  = (cudatype)   momcRoot.xzz;
  cachedData->momcRoot.yzz  = (cudatype)   momcRoot.yzz;
  cachedData->momcRoot.zzz  = (cudatype)   momcRoot.zzz;
  cachedData->momcRoot.xxzz = (cudatype)  momcRoot.xxzz;
  cachedData->momcRoot.xyzz = (cudatype)  momcRoot.xyzz;
  cachedData->momcRoot.xzzz = (cudatype)  momcRoot.xzzz;
  cachedData->momcRoot.yyzz = (cudatype)  momcRoot.yyzz;
  cachedData->momcRoot.yzzz = (cudatype)  momcRoot.yzzz;
  cachedData->momcRoot.zzzz = (cudatype)  momcRoot.zzzz;
#else
  cachedData->mm.xx = (cudatype) mm->xx;
  cachedData->mm.xy = (cudatype) mm->xy;
  cachedData->mm.xz = (cudatype) mm->xz;
  cachedData->mm.yy = (cudatype) mm->yy;
  cachedData->mm.yz = (cudatype) mm->yz;
  cachedData->mm.zz = (cudatype) mm->zz;
#endif
  cudatype L = fPeriod.x;
  cudatype alpha = 2.0f/L;

  cachedData->mm.totalMass = (cudatype) mm->totalMass;
  cachedData->mm.cmx = (cudatype) mm->cm.x;
  cachedData->mm.cmy = (cudatype) mm->cm.y;
  cachedData->mm.cmz = (cudatype) mm->cm.z;
  cachedData->fEwCut = (cudatype) fEwCut;
  cachedData->nReps = nReplicas;
  cachedData->nEwReps = (int) ceil(fEwCut);
  cachedData->nEwhLoop = nEwhLoop;
  cachedData->L = L;
  cachedData->alpha =  alpha;
  cachedData->alpha2 = alpha*alpha;
  cachedData->k1 = (cudatype) M_PI/(alpha*alpha*L*L*L);
  cachedData->ka = (cudatype) 2.0*alpha/sqrt(M_PI);
  cachedData->fEwCut2 = (cudatype) fEwCut*fEwCut*L*L;

  /*
  Break between Taylor expansion for small r and multipole expansion.
  This value is for double precision.
  roData->fInner2 = (cudatype) 1.2e-3*L*L;
  The following is for single precision.  The CUDA version currently uses
  erff() and erfcf().  If these ever get changed then the following line
  needs to be changed accordingly.
 */
  cachedData->fInner2 = (cudatype) 1.1e-2*L*L;

  ewaldCallback
    = new CkCallback(CkIndex_DataManager::finishEwaldGPU(), CkMyNode(), dMProxy);

  DataManagerEwald(d_localParts, d_localVars, d_activeList, ewtGPU, cachedData,
                   d_activeList != nullptr ? savedNumActiveParticles : savedNumTotalParticles,
                   stream, ewaldCallback);
}

/// @brief Callback from Ewald kernel launch on GPU
void DataManager::finishEwaldGPU() {
  delete ewaldCallback;

  for(int i = 0; i < registeredTreePieces.length(); i++){
      if(registeredTreePieces[i].treePiece->getNumActiveParticles() > 0) {
          int in = registeredTreePieces[i].treePiece->getIndex();
          treePieces[in].cudaFinishAllBuckets(1);
      }
  }
  transferParticleVarsBack(true);
}


/// @brief Callback from local tree walk on GPU
/// Call finishBucket for all buckets and TreePieces
/// Start Ewald calculation if enabled
void DataManager::finishLocalWalk() {
  delete localWalkCallback;
  delete lwReq;

#ifdef GPU_LOCAL_TREE_WALK
#ifdef PINNED_HOST_MEMORY
  // Back to the pinned pool: cudaFreeHost would wait for the device
  const char* funcTag = "DataManager::finishLocalWalk";
  hostPoolFree(bufLocalMoments, funcTag);
  hostPoolFree(bufLocalParts, funcTag);
#else
  free(bufLocalMoments);
  free(bufLocalParts);
#endif

  for(int i = 0; i < registeredTreePieces.length(); i++){
      if(registeredTreePieces[i].treePiece->getNumActiveParticles() > 0) {
          int in = registeredTreePieces[i].treePiece->getIndex();
          treePieces[in].cudaFinishAllBuckets(0);
      }
  }
#endif

  if (registeredTreePieces[0].treePiece->bEwald) {
    startEwaldGPU();
  }
  else {
      transferParticleVarsBack(true);
  }
}

/// @brief Callback from local data transfer to GPU
/// Indicate the transfer is done, and start the local gravity walk
/// in one big kernel launch
void DataManager::startLocalWalk() {
    delete localTransferCallback;
    bLocalDataTransferred.store(true);
    // The active list is on the device now
    if (bufActiveList != NULL) {
#ifdef PINNED_HOST_MEMORY
        hostPoolFree(bufActiveList, "DataManager::startLocalWalk");
#else
        free(bufActiveList);
#endif
        bufActiveList = NULL;
    }

    // Delayed local kernels can now launch (remote may have completed first).
    int pe;
    int firstPE = CkNodeFirst(CkMyNode());
    int nPEs = CkNodeSize(CkMyNode());
    for (int i = 0; i < numPEListProxies; i++) {
        for (int j = 0; j < nPEs; j++) {
            pe = firstPE + j;
            (*(PEListProxies[i]))[pe].tryLaunchDelayedKernel();
        }
    }

    // We arent calculating local gravity on the CPU, but bookkeeping
    // still needs to be handled
    for(int i = 0; i < registeredTreePieces.length(); i++){
        /// Pieces with no active particles have been short-cut.
        if(registeredTreePieces[i].treePiece->getNumActiveParticles() > 0) {
            int in = registeredTreePieces[i].treePiece->getIndex();
            treePieces[in].commenceCalculateGravityLocal();
        }
    }

#ifdef GPU_LOCAL_TREE_WALK
    localWalkCallback
      = new CkCallback(CkIndex_DataManager::finishLocalWalk(), CkMyNode(), dMProxy);

    lwReq = new CudaRequest;

    lwReq->d_localMoments = d_localMoments;
    lwReq->d_localParts = d_localParts;
    lwReq->d_localVars = d_localVars;
    lwReq->sMoments = sMoments;
    lwReq->sCompactParts = sCompactParts;
    lwReq->sVarParts = sVarParts;
    lwReq->stream = stream;

    lwReq->numBucketsPlusOne = 0;
    lwReq->affectedBuckets = 0;
    lwReq->tp = this;
    lwReq->state = NULL;
    lwReq->node = true;
    lwReq->remote = false;
    lwReq->d_activeList = d_activeList;
    lwReq->firstParticle = 0;
    lwReq->lastParticle = (d_activeList != nullptr ? savedNumActiveParticles
                           : savedNumTotalParticles) - 1;

    lwReq->rootIdx = 0;
    lwReq->theta = theta;
    lwReq->thetaMono = thetaMono;
    lwReq->nReplicas = registeredTreePieces[0].treePiece->nReplicas;
    lwReq->fperiod = registeredTreePieces[0].treePiece->fPeriod.x;
    lwReq->fperiodY = registeredTreePieces[0].treePiece->fPeriod.y;
    lwReq->fperiodZ = registeredTreePieces[0].treePiece->fPeriod.z;
    lwReq->cb = localWalkCallback;

    lwReq->list = NULL;
    lwReq->bucketMarkers = NULL;
    lwReq->bucketStarts = NULL;
    lwReq->bucketSizes = NULL;
    lwReq->numInteractions = 0;

    DataManagerLocalTreeWalk(lwReq);
#else
    finishLocalWalk();
#endif
}

/// @brief Callback from remote data transfer to GPU.
/// The data for remote interactions is on the GPU, so continue the
/// remote walk.
void DataManager::resumeRemoteChunk() {
  if(verbosity > 1) CkPrintf("[%d] resumeRemoteChunk registered: %lu\n", CkMyPe(), registeredTreePieces.length());
  delete currentChunkBuffers->moments;
  delete currentChunkBuffers->particles;
  delete currentChunkBuffers->cb;
  delete currentChunkBuffers;
  bRemoteDataTransferred.store(true);

  // Check and see if the remote walks already finished and are waiting
  // to launch their GPU kernels
  int pe;
  int firstPE = CkNodeFirst(CkMyNode());
  int nPEs = CkNodeSize(CkMyNode());
  for (int i = 0; i < numPEListProxies; i++) {
      for (int j = 0; j < nPEs; j++) {
          pe = firstPE + j;
          (*(PEListProxies[i]))[pe].tryLaunchDelayedKernel();
      }
  }
}

/// @brief record when all TreePieces have finished their prefetch.
void DataManager::donePrefetch(int chunk){
  CmiLock(__nodelock);

  savedChunk = chunk;

  treePiecesDonePrefetch++;
  if(treePiecesDonePrefetch == registeredTreePieces.length()){
    treePiecesDonePrefetch = 0;

#ifdef HAPI_TRACE
    double starttime = CmiWallTimer();
#endif
    currentChunkBuffers = serializeRemoteChunk(root);
#ifdef HAPI_TRACE
    traceUserBracketEvent(CUDA_SER_TREE, starttime, CmiWallTimer());
#endif

  // Commence the remote walk
  for(int i = 0; i < registeredTreePieces.length(); i++){
      if(verbosity > 1) CkPrintf("[%d] continueStartRemoteChunk %d\n", CkMyNode(), i);
      if(registeredTreePieces[i].treePiece->getNumActiveParticles() > 0) {
          int in = registeredTreePieces[i].treePiece->getIndex();
#if COSMO_PRINT_BK > 1
          CkPrintf("(%d) dm->%d\n", CkMyNode(), in);
#endif
          treePieces[in].continueStartRemoteChunk(0); // 0 is the chunk number;
                                                      // assuming only one remote chunk
      }
    }

    PendingBuffers *buffers = currentChunkBuffers;
    lastChunkMoments = buffers->moments->length();
    lastChunkParticles = buffers->particles->length();

    CkCallback *remoteChunkTransferCallback
	= new CkCallback(CkIndex_DataManager::resumeRemoteChunk(), CkMyNode(),
			 dMProxy);
    buffers->cb = remoteChunkTransferCallback;
    // XXX copies can be saved here.
    size_t sRemMoments = lastChunkMoments*sizeof(CudaMultipoleMoments);
    if(sRemMoments > 0) {
#ifdef PINNED_HOST_MEMORY
	const char* funcTag = "DataManager::transferPrefetch";
	hostPoolMalloc(&bufRemoteMoments, sRemMoments, funcTag);
#else
	bufRemoteMoments = (CudaMultipoleMoments *) malloc(sRemMoments);
#endif
	memcpy(bufRemoteMoments, buffers->moments->getVec(), sRemMoments);
	}
    else
	bufRemoteMoments = NULL;
    size_t sRemParts = lastChunkParticles*sizeof(CompactPartData);
    if(sRemParts > 0) {
#ifdef PINNED_HOST_MEMORY
	const char* funcTag = "DataManager::transferPrefetch";
	hostPoolMalloc(&bufRemoteParts, sRemParts, funcTag);
#else
	bufRemoteParts = (CompactPartData *) malloc(sRemParts);
#endif
	memcpy(bufRemoteParts, buffers->particles->getVec(), sRemParts);
	}
    else
	bufRemoteParts = NULL;

    // Transfer moments and particle cores to gpu
    DataManagerTransferRemoteChunk(bufRemoteMoments, sRemMoments,
				   bufRemoteParts, sRemParts,
				   (void **)&d_remoteMoments,  (void **)&d_remoteParts,
				   stream,
				   remoteChunkTransferCallback);
  }
  CmiUnlock(__nodelock);
}

typedef std::map<KeyType, CkCacheEntry<KeyType>*> cacheType;

/// @brief add a node to the moment list and record its index
static inline void addNodeToList(GenericTreeNode *nd,
                                 CkVec<CudaMultipoleMoments> &list,
                                 int &index) {
    nd->nodeArrayIndex = index;
    list.push_back(CudaMultipoleMoments(nd->moments));
    index++;
}

/// @brief add a node the moment list (using pointer) and record its index
static inline void addNodeToListPtr(GenericTreeNode *nd,
                                    CkVec<CudaMultipoleMoments> *list,
                                    int &index) {
    nd->nodeArrayIndex = index;
    list->push_back(CudaMultipoleMoments(nd->moments));
    index++;
}

/// @brief add a node with walk information to the moment list and
/// record its index.  The box of a bucket is the target box of the GPU
/// walk's opening tests: with -actbox it is the box of the bucket's active
/// particles, as in the CPU walks.  A remote walk that leaves a boundary
/// node to the local walk and a local walk that opens it (a larger box)
/// would drop the node's non-local part.
#ifdef GPU_LOCAL_TREE_WALK
static inline void addTreeNodeToList(GenericTreeNode *nd,
                                     CkVec<CudaMultipoleMoments> &list,
                                     int &index, int activeRung) {
    nd->nodeArrayIndex = index;
    CudaMultipoleMoments cmm(nd->moments);
    // A bucket without active particles was not visited by
    // setActiveBoxes(): its activeBox is stale
    const bool bActive = gravActiveBox && nd->getType() == Bucket
        && nd->rungs >= activeRung;
    OrientedBox<cosmoType> &box = bActive ? nd->activeBox
                                          : nd->boundingBox;
    cmm.lesser_corner = box.lesser_corner;
    cmm.greater_corner = box.greater_corner;
    cmm.children[0] = -1;
    cmm.children[0] = -1;
    list.push_back(cmm);
    index++;
    }
#endif //GPU_LOCAL_TREE_WALK

const char *typeString(NodeType type);

/// @brief Create a vector of remote nodes from a remote prefetch.
PendingBuffers *DataManager::serializeRemoteChunk(GenericTreeNode *node){
  CkQ<GenericTreeNode *> queue;
  int chunk = savedChunk;

  int numTreePieces = registeredTreePieces.length();
  int numNodes = 0;
  int numParticles = 0;

#if CHANGA_SMPCACHE
  /// For the CkTreeCache, this only needed to find the size of the cache
  CkTreeCacheView *ctNode = cacheNode.ckLocalBranch()->getCache();
#else
  cacheType *wholeNodeCache = cacheNode.ckLocalBranch()->getCache();
  cacheType *ctNode = &wholeNodeCache[chunk];
#endif
  cacheType *wholePartCache = cacheGravPart.ckLocalBranch()->getCache();
  cacheType *ctPart = &wholePartCache[chunk];

  // find out number of particles and nodes cached
  // get them from cache - iterate and count each type

  CkVec<CudaMultipoleMoments> *postPrefetchMoments = new CkVec<CudaMultipoleMoments>;
  CkVec<CompactPartData> *postPrefetchParticles = new CkVec<CompactPartData>;
  PendingBuffers *pendingBuffers = new PendingBuffers;

  // XXX - better way to estimate NL, NLB, C, CB nodes/particles? 
  // thse are just guessed initial sizes for CkVecs
  numNodes = ctNode->size();
  numParticles = ctPart->size();

  postPrefetchMoments->reserve(numNodes);
  postPrefetchParticles->reserve(numParticles);

  postPrefetchMoments->length() = 0;
  postPrefetchParticles->length() = 0;
  // Indices into the previous chunk's particle buffer are stale
  cachedPartsOnGpu.clear();

  // fill up postPrefetchMoments with node moments
  int nodeIndex = 0;
  int partIndex = 0;

#ifdef CUDA_DM_PRINT_TREES
  CkPrintf("*************\n");
  CkPrintf("[%d] DM remote chunk %d\n", CkMyPe(), chunk);
  CkPrintf("*************\n");
#endif
  queue.enq(node);
  while(!queue.isEmpty()){
    GenericTreeNode *node = queue.deq();

    switch (node->getType()) {
    case NonLocal:
    case Cached:
        addNodeToListPtr(node,postPrefetchMoments,nodeIndex);
        // fall through
    case Boundary:
        // enqueue children
        for(int i = 0; i < node->numChildren(); i++){
            GenericTreeNode *child = node->getChildren(i);
            if(child) {
                queue.enq(child);
            }
#if !CHANGA_SMPCACHE
            else{ // look in cache
                NodeKey childKey = node->getChildKey(i);
                cacheType::iterator p = ctNode->find(childKey);
                if (p != ctNode->end() && p->second->replyRecvd) {
                    // found node, enqueue
                    queue.enq((GenericTreeNode *)p->second->data);
                }
            }
#endif
        }
        break;
    case CachedBucket:
          addNodeToListPtr(node,postPrefetchMoments,nodeIndex);
          // fall through
    case NonLocalBucket:
        {
          // if this is a NonLocalBucket, don't need node itself, just its particles
          ExternalGravityParticle *parts;
          int nParticles = node->lastParticle-node->firstParticle+1;
          NodeKey key = node->getKey();
          // N.B. Key for particles is shifted to distinguish it from the Key
          // for the node.
          key <<= 1;

          cacheType::iterator p = ctPart->find(key);
          if (p != ctPart->end() && p->second->replyRecvd) {
            // found particles
            // mark presence and add to data to ship
            // The entry is a CacheParticle: header, then the particles
            parts = ((CacheParticle *)p->second->data)->part;
            cachedPartsOnGpu[key] = partIndex;
#ifdef CUDA_DM_PRINT_TREES
            CkPrintf("(%d) type %s parts (key %ld) start: %d\n", CkMyPe(),
                     typeString(type), key, partIndex);
#endif
            // put particles in array:
            for(int i = 0; i < nParticles; i++){
              postPrefetchParticles->push_back(CompactPartData(parts[i]));
              partIndex++;
            }
          }
        }
    default: break;
    }
  }// end while queue not empty

#ifdef CUDA_DM_PRINT_TREES
  CkPrintf("*************\n");
#endif

  pendingBuffers->moments = postPrefetchMoments;
  pendingBuffers->particles = postPrefetchParticles;
  pendingBuffers->chunk = chunk;

  return pendingBuffers;

}// end serializeNodes

/// @brief gather local nodes and particles and send to GPU
/// @param nodeRoot Root of tree to walk.
void DataManager::serializeLocal(GenericTreeNode *nodeRoot){
  /// queue for breadth first treewalk.
  CkQ<GenericTreeNode *> queue;

  int numTreePieces = registeredTreePieces.length();
  int numNodes = 0;
  int numParticles = 0;
  int numActive = 0;

  for(int i = 0; i < numTreePieces; i++){
    TreePiece *tp = registeredTreePieces[i].treePiece;
    numNodes += tp->getNumNodes();
    numParticles += tp->getDMNumParticles();
    numActive += tp->getNumActiveParticles();
  }
  numNodes -= cumNumReplicatedNodes;

  localMoments.reserve(numNodes);

  localMoments.length() = 0;

  // fill up postPrefetchMoments with node moments
  int nodeIndex = 0;
#ifdef GPU_LOCAL_TREE_WALK
  const int activeRung = registeredTreePieces[0].treePiece->getActiveRung();
#endif

#ifdef CUDA_DM_PRINT_TREES
  CkPrintf("*************\n");
  CkPrintf("[%d] DM local tree\n", CkMyPe());
  CkPrintf("*************\n");
#endif
  double  starttime = CmiWallTimer();
  // Walk local tree
  queue.enq(nodeRoot);
  while(!queue.isEmpty()){
    GenericTreeNode *node = queue.deq();
    NodeType type = node->getType();

#ifdef CUDA_DM_PRINT_TREES
    //CkPrintf("Process [%d] %ld (%s)\n", CkMyPe(), node->getKey(), typeString(type));
#endif

    if(type == Empty || type == CachedEmpty){ // skip
      continue;
    }
    else if(type == Bucket || type == NonLocalBucket){ // NLB
      // don't need the particles, only the moments
#ifdef GPU_LOCAL_TREE_WALK
        addTreeNodeToList(node,localMoments,nodeIndex,activeRung);
#else
        addNodeToList(node,localMoments,nodeIndex);
#endif //GPU_LOCAL_TREE_WALK
    }
    else if(type == Boundary || type == Internal){ // B,I 
#ifdef GPU_LOCAL_TREE_WALK
        addTreeNodeToList(node,localMoments,nodeIndex,activeRung);
#else
        addNodeToList(node,localMoments,nodeIndex);
#endif //GPU_LOCAL_TREE_WALK
      for(int i = 0; i < node->numChildren(); i++){
        GenericTreeNode *child = node->getChildren(i);
        queue.enq(child);
      }
    }
  }// end while queue not empty

#ifdef HAPI_TRACE
  traceUserBracketEvent(SER_LOCAL_WALK, starttime, CmiWallTimer());
#endif

  // used later, when copying particle vars back to the host
  savedNumTotalParticles = numParticles;
  savedNumTotalNodes = localMoments.length();
  savedNumActiveParticles = numActive;

#ifdef CUDA_DM_PRINT_TREES
  CkPrintf("*************\n");
#endif

#if COSMO_PRINT_BK > 1
  CkPrintf("(%d): DM->GPU local tree\n", CkMyPe());
#endif
  size_t sLocalParts = numParticles*sizeof(CompactPartData);
  size_t sLocalMoments = localMoments.length()*sizeof(CudaMultipoleMoments);
#ifdef PINNED_HOST_MEMORY
  const char* funcTag = "DataManager::sendLocalData";
  hostPoolMalloc(&bufLocalParts, sLocalParts, funcTag);
  hostPoolMalloc(&bufLocalMoments, sLocalMoments, funcTag);
#else
  bufLocalParts = (CompactPartData *) malloc(sLocalParts);
  bufLocalMoments = (CudaMultipoleMoments *) malloc(sLocalMoments);
#endif
  // The local walk and Ewald run for the active particles only
  bufActiveList = NULL;
  if (numActive < numParticles) {
#ifdef PINNED_HOST_MEMORY
    hostPoolMalloc(&bufActiveList, std::max(numActive, 1)*sizeof(int), funcTag);
#else
    bufActiveList = (int *) malloc(std::max(numActive, 1)*sizeof(int));
#endif
  }

  int pTPindex = 0;
  int activeIndex = 0;
  treePiecesBufferFilled = 0;
  for(int i = 0; i < numTreePieces; i++){
      // Give fillGPUBuffer priority over SPH
      // We want the GPU kernels to start ASAP to minimize idle time on the host
      fillGPUMsg *msg = new (8*sizeof(int)) fillGPUMsg;
      msg->partIndex = pTPindex;
      msg->nParts = numParticles;
      msg->activeIndex = activeIndex;
      *((int *)CkPriorityPtr(msg)) = -100000000 - i;
      CkSetQueueing(msg,CK_QUEUEING_IFIFO);
      treePieces[registeredTreePieces[i].treePiece->getIndex()].fillGPUBuffer(msg);
      pTPindex += registeredTreePieces[i].treePiece->getDMNumParticles();
      activeIndex += registeredTreePieces[i].treePiece->getNumActiveParticles();
      }
}

#ifdef GPU_LOCAL_TREE_WALK_DEBUG
static std::unordered_set<int> myLoopCheck;
int maxDepth(int iNode, CkVec<CudaMultipoleMoments>& localMoments, int inDepth = 0) {
    if(iNode == -1) return 0;
    if(inDepth > 64)
        CkPrintf("%d: indepth %d\n", CkMyNode(), inDepth);
    if(myLoopCheck.find(iNode) != myLoopCheck.end())
        CkPrintf("%d: duplicate node %d depth %d type %d\n", CkMyNode(), iNode, inDepth,
                 localMoments[iNode].type);
    CkAssert(myLoopCheck.find(iNode) == myLoopCheck.end());
    myLoopCheck.insert(iNode);
    CkAssert((iNode >= -1) && (iNode < (int) localMoments.length()));
    int depth = 1 + max(maxDepth(localMoments[iNode].children[0], localMoments, inDepth+1),
                        maxDepth(localMoments[iNode].children[1], localMoments, inDepth+1));
    return depth;
}
#endif

///
/// @brief After all pieces have filled the buffer, initiate the transfer.
/// @param numParticles total number of particles on this node
///
void DataManager::transferLocalToGPU(int numParticles)
{
    CmiLock(__nodelock);
    treePiecesBufferFilled++;
    if(treePiecesBufferFilled == registeredTreePieces.length()){
        treePiecesBufferFilled = 0;
        CmiUnlock(__nodelock);
    }
    else {
        CmiUnlock(__nodelock);
        return;
    }

  double starttime = CmiWallTimer();
#ifdef GPU_LOCAL_TREE_WALK
  transformLocalTreeRecursive(root, localMoments);
  // Sanitiy check on tree
#ifdef GPU_LOCAL_TREE_WALK_DEBUG
  myLoopCheck.clear();
  for(int i = 0; i < localMoments.length(); i++) {
      CkAssert(localMoments[i].type != NonLocal);
      CkAssert(localMoments[i].type != Empty);
      CkAssert(localMoments[i].type != CachedEmpty);
      for (int j = 0; j < 2; j ++) {
          int child = localMoments[i].children[j];
          if((child < -1) || (child >= (int) localMoments.length()))
              CkPrintf("%d %d: Bad moment %d of %ld: type %d child %d %d %d\n",
                       CkMyNode(), CkMyPe(),
                       i, localMoments.length(),
                       localMoments[i].type,
                       child,
                       localMoments[i].children[0],
                       localMoments[i].children[1]);
          if(child >= 0) {
              if(myLoopCheck.find(child) != myLoopCheck.end())
                  CkPrintf("%d: duplicate child node %d type %d child %d index %d\n",
                           CkMyNode(), i, localMoments[i].type, j, child);
              CkAssert(myLoopCheck.find(child) == myLoopCheck.end());
              myLoopCheck.insert(child);
          }
          CkAssert((child >= -1) && (child < (int) localMoments.length()));
      }
  }
  myLoopCheck.clear();
  CkPrintf("%d %d: maxDepth: %d\n", CkMyNode(), CkMyPe(),
           maxDepth(0, localMoments));
#endif

#endif //GPU_LOCAL_TREE_WALK
#ifdef HAPI_TRACE
  traceUserBracketEvent(SER_LOCAL_TRANSFORM, starttime, CmiWallTimer());
#endif

  localTransferCallback
      = new CkCallback(CkIndex_DataManager::startLocalWalk(), CkMyNode(), dMProxy);

  // XXX copies can be saved here.
  starttime = CmiWallTimer();
  size_t sLocalVars = numParticles*sizeof(VariablePartData);
  size_t sLocalParts = numParticles*sizeof(CompactPartData);
  size_t sLocalMoments = localMoments.length()*sizeof(CudaMultipoleMoments);

  memcpy(bufLocalMoments, localMoments.getVec(), sLocalMoments);
#ifdef HAPI_TRACE
  traceUserBracketEvent(SER_LOCAL_MEMCPY, starttime, CmiWallTimer());
#endif

  // Transfer moments and particle cores to gpu
  DataManagerTransferLocalTree(bufLocalMoments, sLocalMoments, bufLocalParts,
                               sLocalParts, sLocalVars,
			       (void **)&d_localMoments, (void **)&d_localParts, (void **)&d_localVars,
                               bufActiveList, std::max(savedNumActiveParticles, 1)*sizeof(int),
                               (void **)&d_activeList,
			       stream, numParticles,
                               localTransferCallback);
}

#ifdef GPU_LOCAL_TREE_WALK
// Add more information to each Moment, basically transform moment to a computable tree node
void DataManager::transformLocalTreeRecursive(GenericTreeNode *node, CkVec<CudaMultipoleMoments>& localMoments) {
  NodeType type = node->getType();
  int node_index = node->nodeArrayIndex;

  CkAssert(type != NonLocal);

  if(type == Empty || type == CachedEmpty){ // skip
    return;
  } else if(type == Bucket || type == NonLocalBucket) {
    localMoments[node_index].type = (int)type;
    localMoments[node_index].nodeArrayIndex = node_index;
    localMoments[node_index].particleCount = node->particleCount;
    if(type == NonLocalBucket) // NonLocalBucket has no particles on
                               // the GPU.
        localMoments[node_index].bucketSize = 0;
    for (int i = 0; i < 2; i ++) {
      localMoments[node_index].children[i] = -1;
    }
  } else if(type == Boundary || type == Internal){ // B,I
    localMoments[node_index].type = (int)type;
    localMoments[node_index].nodeArrayIndex = node_index;
    localMoments[node_index].particleCount = node->particleCount;

    localMoments[node_index].bucketStart = INT_MAX;
    localMoments[node_index].bucketSize = 0;

    for (int i = 0; i < 2; i ++) {
      localMoments[node_index].children[i] = -1;
    }
    for(int i = 0; i < node->numChildren(); i++){
      GenericTreeNode *child = node->getChildren(i);
      if(child->getType() != NonLocal) { // NonLocal nodes are not in
                                         // the localMoments vector.
          int child_index = child->nodeArrayIndex;
          localMoments[node_index].children[i] = child_index;
          transformLocalTreeRecursive(child, localMoments);

          // child_index == -1 can indicate an empty node or a non-local node.
          if (child_index != -1 && localMoments[child_index].bucketSize > 0) {
            localMoments[node_index].bucketStart = std::min(localMoments[node_index].bucketStart, localMoments[child_index].bucketStart);
            localMoments[node_index].bucketSize += localMoments[child_index].bucketSize;
          }
      }
    }
  }
}
#endif //GPU_LOCAL_TREE_WALK

void updateParticlesCallback(void *, void *);

/// @brief Copy particle accelerations back from GPU to host memory and
///        deallocate the device memory
/// This is triggered when all TreePieces call finishBucket
/// @param bFromEwald the checkin is from the finishEwaldGPU OR Ewald
///        was skipped (non-periodic)
void DataManager::transferParticleVarsBack(bool bFromEwald){
  UpdateParticlesStruct *data;
  CmiLock(__nodelock);
  if(bFromEwald)
      bEwaldDone = true;
  else
      PEsWantParticlesBack++;
  if(PEsWantParticlesBack == registeredPEs.size()*numPEListProxies && bEwaldDone){
    bEwaldDone = false;
    PEsWantParticlesBack = 0;
    VariablePartData *buf;
    
    if(savedNumTotalParticles > 0){
#ifdef PINNED_HOST_MEMORY
      const char* funcTag = "DataManager::transferParticleVarsBack";
      hostPoolMalloc(&buf, savedNumTotalParticles*sizeof(VariablePartData), funcTag);
#else
      buf = (VariablePartData *) malloc(savedNumTotalParticles*sizeof(VariablePartData));
#endif
    }
    else{
      buf = NULL;
    }

    data = new UpdateParticlesStruct;
    data->cb = new CkCallback(updateParticlesCallback, data);
    data->dm = this;
    data->buf = buf;
    data->size = savedNumTotalParticles;

    if(verbosity > 1) CkPrintf("[%d] transferParticleVarsBack\n", CkMyNode());
    TransferParticleVarsBack(buf, 
                             savedNumTotalParticles*sizeof(VariablePartData),
			     d_localVars,
			     stream,
                             data->cb);
  }
  CmiUnlock(__nodelock);
}

void DataManager::updateParticles(UpdateParticlesStruct *data){
  int partIndex = 0;

#ifdef CUDA_PRINT_TRANSFER_BACK_PARTICLES
  CkPrintf("(%d) In DM::updateParticles %d tps\n", CkMyNode(), (int) registeredTreePieces.length());
#endif

  for(int i = 0; i < registeredTreePieces.length(); i++){
    TreePiece *tp = registeredTreePieces[i].treePiece;
    int numParticles = tp->getNumParticles();
#ifdef CUDA_PRINT_TRANSFER_BACK_PARTICLES
    CkPrintf("(%d) tp %d, numParticles: %d\n", CkMyPe(), tp->getIndex(), numParticles);
#endif
#ifdef CHANGA_REFACTOR_MEMCHECK 
    CkPrintf("(%d) memcheck before updating tp %d particles\n", CkMyPe(), tp->getIndex());
    CmiMemoryCheck();
#endif

    // N.B. passing a pointer to an entry method is not normally done.
    // It is OK here because we know that the treePiece is on our own
    // SMP node, but we need a kludgey cast to get it to work.
    treePieces[registeredTreePieces[i].treePiece->getIndex()].updateParticles((intptr_t) data, partIndex);
    partIndex += numParticles;

  }

}

/// @brief A piece starts gravity on rung iRung: the first piece of the
/// process notes the start time.
void DataManager::gravityStart(int iRung, int bUseCpu)
{
    if(nGravStarted.fetch_add(1) == 0) {
        tGravStart = CmiWallTimer();
        iGravRung = iRung;
        iGravPath = bUseCpu ? 0 : 1;
        bGravRecordTaken.store(false);
    }
}

/// @brief A piece has finished its gravity walks.
void DataManager::gravityPieceDone()
{
    const double t = CmiWallTimer();
    double tOld = tGravEnd.load();
    while(tOld < t && !tGravEnd.compare_exchange_weak(tOld, t))
        ;
}

/// @brief Called by every piece after all pieces have finished gravity.
/// The first piece of the process gets the record of the process and
/// updates its mean times, the others get zeros (for a max reduction).
/// The record: the mean time on the CPU and on the GPU on this rung, the
/// smaller of the two, the time of this call and the active particles.
void DataManager::gravityRecord(double rec[nGravRecord])
{
    for(int i = 0; i < nGravRecord; i++)
        rec[i] = 0.0;
    if(bGravRecordTaken.exchange(true))
        return;
    if(tGravMean.empty()) {
        tGravMean.assign(2*(MAXRUNG + 1), 0.0);
        iGravLastPath.assign(MAXRUNG + 1, -1);
    }
    const double tEnd = tGravEnd.load();
    const double t = tEnd > tGravStart ? tEnd - tGravStart : 0.0;
    double *tm = &tGravMean[2*iGravRung];
    if(t > 0.0) {
        tm[iGravPath] = (iGravLastPath[iGravRung] == iGravPath
                         && tm[iGravPath] > 0.0)
            ? 0.7*tm[iGravPath] + 0.3*t : t;
        iGravLastPath[iGravRung] = iGravPath;
    }
    rec[0] = tm[0];
    rec[1] = tm[1];
    rec[2] = (tm[0] > 0.0 && tm[1] > 0.0) ? std::min(tm[0], tm[1])
        : std::max(tm[0], tm[1]);
    rec[3] = t;
    rec[4] = (double) nGravActive.load();
    nGravActive.store(0);
    tGravEnd.store(0.0);
    nGravStarted.store(0);
}

void updateParticlesCallback(void *param, void *msg){  
  UpdateParticlesStruct *data = (UpdateParticlesStruct *)param;
  data->dm->updateParticles(data);
}

/// @brief clean up buffer for GPU transfer back.
void DataManager::updateParticlesFreeMemory(UpdateParticlesStruct *data)
{
    CmiLock(__nodelock);
    treePiecesParticlesUpdated++;
    if(treePiecesParticlesUpdated == registeredTreePieces.length()){
        treePiecesParticlesUpdated = 0;

    // Free host buffers for remote chunk data
#ifdef PINNED_HOST_MEMORY
    const char* funcTagHost = "DataManager::updateParticlesFreeMemory";
    if(bufRemoteMoments != NULL)
        hostPoolFree(bufRemoteMoments, funcTagHost);
    if(bufRemoteParts != NULL)
        hostPoolFree(bufRemoteParts, funcTagHost);
    bufRemoteMoments = NULL;
    bufRemoteParts = NULL;
#else
    if(bufRemoteMoments != NULL)
        free(bufRemoteMoments);
    if(bufRemoteParts != NULL)
        free(bufRemoteParts);
#endif

    // Free device memory
    const char* funcTag = "DataManager::updateParticlesFreeMemory";
    gpuFree(d_localMoments, stream, funcTag);   
    gpuFree(d_localParts, stream, funcTag);    
    gpuFree(d_localVars, stream, funcTag);     
    if (d_activeList != nullptr)
        gpuFree(d_activeList, stream, funcTag);
    gpuPoolFree(d_remoteMoments, stream, funcTag);
    gpuPoolFree(d_remoteParts, stream, funcTag);

    bLocalDataTransferred.store(false);
    bRemoteDataTransferred.store(false);
    // Set device pointers to nullptr
    d_localMoments = nullptr;
    d_localParts = nullptr;
    d_localVars = nullptr;
    d_activeList = nullptr;
    d_remoteMoments = nullptr;
    d_remoteParts = nullptr;

        if(data->size > 0){
#ifdef PINNED_HOST_MEMORY
            const char* funcTag = "DataManager::updateParticlesFreeMemory";
            hostPoolFree(data->buf, funcTag);
#else
            free(data->buf);
#endif
        }
        delete (data->cb);
        delete data;
        cudaDeviceSynchronize();

    }
    CmiUnlock(__nodelock);
}

// After after each BigStep, trims the host pool to reclaim memory
void DataManager::trimHostPool(double targetCapacityGB, const CkCallback& cb){
  hostPoolTrim(targetCapacityGB, nHostPoolMinCapacityPerBucketMB);
  contribute(cb);
}

// After trimming, refills hot buckets to prepare for next timestep
void DataManager::refillHostPool(const CkCallback& cb){
  hostPoolAdaptiveRefill();
  contribute(cb);
}


#endif // CUDA
