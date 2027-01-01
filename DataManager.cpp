/** \file DataManager.cpp
 \brief Implementation of the DataManager
 \author Graeme Lufkin (gwl@u.washington.edu)
*/

#include "ParallelGravity.h"
#include "DataManager.h"
#include "Reductions.h"
#include "formatted_string.h"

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
#ifdef CUDACOOL
  numActiveGasParts = 0;
  Cool_nv = COOL_NV;
  // Set by coolDataToGPU(); ~DataManager frees them, so they must be
  // null if that never runs (e.g. cooling off).
  d_Cool = nullptr;
  d_Rates_T = nullptr;
  d_Uvspectrum = nullptr;
  d_MetalCoolln = nullptr;
  d_MetalHeatln = nullptr;
#endif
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
  d_remoteMoments = nullptr;
  d_remoteParts = nullptr;
  ewtGPU = nullptr;
  cachedData = nullptr;
  bLocalDataTransferred.store(false);
  bRemoteDataTransferred.store(false);
#endif
  Cool = CoolInit();
  LWData = LymanWernerTableInit();
  starLog = new StarLog();
  hmStarLog = new HMStarLog();
  lockStarLog = CmiCreateLock();
  lockHMStarLog = CmiCreateLock();
  lockShuffle = CmiCreateLock();
  nShuffleFillPending = 0;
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
  }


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
/// Builds the piece-to-node map, sizes the NodeShuffleBufs
/// (one per destination node with data, more above
/// NODE_SHUFFLE_MAX_BYTES), assigns every bin its offsets in that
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

  // Assign every bin to a holder.  A process pair gets one holder, or
  // several when its data exceeds NODE_SHUFFLE_MAX_BYTES; the split is
  // between bins, so each holder is complete by itself.  The
  // intra-process holder has no data buffer and is never split.
  struct BufPlan {
    int destNode, iSplit;
    int nBins, nPart, nGas, nStar, nLoads;
  };
  int nNodes = CkNumNodes();
  std::vector<BufPlan> plans;
  std::vector<int> openPlan(nNodes, -1);  // holder being filled, per node
  for(size_t i = 0; i < shufflePieces.size(); i++) {
    std::vector<ShuffleBin> &bins = shufflePieces[i]->myShuffleBins;
    for(size_t j = 0; j < bins.size(); j++) {
      ShuffleBin &b = bins[j];
      b.srcIndex = i;
      b.destNode = nodeOfPiece[b.destPiece];
      CkAssert(b.destNode >= 0 && b.destNode < nNodes);
      int iOpen = openPlan[b.destNode];
      if(iOpen < 0 || (b.destNode != CkMyNode()
           && NodeShuffleBuf::dataBytes((int64_t)plans[iOpen].nPart + b.nPart,
                                        (int64_t)plans[iOpen].nGas + b.nGas,
                                        (int64_t)plans[iOpen].nStar + b.nStar)
              > NODE_SHUFFLE_MAX_BYTES)) {
        BufPlan fresh = {b.destNode, iOpen < 0 ? 0 : plans[iOpen].iSplit + 1,
                         0, 0, 0, 0, 0};
        iOpen = openPlan[b.destNode] = (int)plans.size();
        plans.push_back(fresh);
      }
      BufPlan &p = plans[iOpen];
      b.iBuf = iOpen;
      b.iBin = p.nBins++;
      b.iPart = p.nPart;
      p.nPart += b.nPart;
      b.iGas = p.nGas;
      p.nGas += b.nGas;
      b.iStar = p.nStar;
      p.nStar += b.nStar;
      b.iLoad = p.nLoads;
      p.nLoads += b.nLoads;
    }
  }

  outShuffleBufs.assign(plans.size(), (NodeShuffleBuf *)NULL);
  int nMsgs = (int)plans.size();
  long nSent = 0;
  long nBinsTotal = 0;
  for(size_t n = 0; n < plans.size(); n++) {
    const BufPlan &p = plans[n];
    if(p.destNode == CkMyNode()) {
      // intra-process: destination pieces copy straight out of the
      // source pieces' arrays (handed over in fillNodeShuffle)
      outShuffleBufs[n] = new NodeShuffleBuf(CkMyNode(), p.nBins, p.nLoads,
                                             (int)shufflePieces.size());
      outShuffleBufs[n]->nPart = p.nPart;
      outShuffleBufs[n]->nGas = p.nGas;
      outShuffleBufs[n]->nStar = p.nStar;
    }
    else {
      // inter-process: arrays owned by the holder, sent as one
      // nocopypost buffer
      outShuffleBufs[n] = new NodeShuffleBuf(CkMyNode(), p.destNode, p.iSplit,
                                             p.nBins, p.nPart, p.nGas, p.nStar,
                                             p.nLoads);
    }
    nSent += p.nPart;
    nBinsTotal += p.nBins;
  }
  if(verbosity >= 2) {
    // Every bin is one (source piece, destination piece) pair with
    // particles, i.e. exactly one message of the per-piece path.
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
  // Once the last message is sent, the pieces may finish and clear
  // shufflePieces, so the loop bound must not be read from it.
  const size_t nPieces = shufflePieces.size();
  for(size_t i = 0; i < nPieces; i++)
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
    if(b->isSelf()) {
      mine = b;
    }
    else {
      // The particle, gas and star arrays travel as ONE nocopypost
      // buffer (one RDMA operation); the holder stays alive until the
      // completion callback arrives.
      CmiLock(lockShuffle);
      sentShuffleBufs.push_back(b);
      CmiUnlock(lockShuffle);
      CkCallback cb(CkIndex_DataManager::nodeShuffleSent(NULL),
                    dMProxy[CkMyNode()]);
      if(verbosity >= 2)
        fprintf(stderr, "Node %d PE %d: node shuffle: zero-copy send to node %d split %d: %d bins, %d particles, %d bytes, source %p\n",
                CkMyNode(), CkMyPe(), b->destNode, b->iSplit, b->nBins, b->nPart, b->nBytes, (void *)b->data);
      dMProxy[b->destNode].acceptNodeShuffle(CkMyNode(), b->iSplit, b->nBins, b->bins,
          b->nLoads, b->loads, b->parts_per_phase,
          b->nPart, b->nGas, b->nStar,
          b->nBytes, CkSendBuffer(b->data, cb));
    }
  }
  if(mine != NULL)
    deliverNodeShuffle(mine);
}


/// @brief Completion of the nocopypost transfer of a node send; the
/// holder (and its arrays) can be freed.
void DataManager::nodeShuffleSent(CkDataMsg *msg) {
  CkNcpyBuffer *src = (CkNcpyBuffer *)(msg->data);
  const void *ptr = src->ptr;
  NodeShuffleBuf *done = NULL;
  CmiLock(lockShuffle);
  for(size_t i = 0; i < sentShuffleBufs.size(); i++) {
    if(ptr == sentShuffleBufs[i]->data) {
      done = sentShuffleBufs[i];
      sentShuffleBufs.erase(sentShuffleBufs.begin() + i);
      break;
    }
  }
  CmiUnlock(lockShuffle);
  delete msg;
  if(verbosity >= 2)
    fprintf(stderr, "Node %d PE %d: node shuffle: send complete, source %p%s\n",
            CkMyNode(), CkMyPe(), ptr, done == NULL ? " (UNKNOWN BUFFER)" : "");
  CkAssert(done != NULL);
  delete done;
}

/// @brief Post entry method of the node receive: allocate the landing
/// buffer for this source node and post it.  Runs when the metadata
/// (bin table, loads) arrives, before the data.
void DataManager::acceptNodeShuffle(int srcNode, int iSplit, int nBins, ShuffleBin *bins,
    int nLoads, double *loads, unsigned int *parts,
    int nPart, int nGas, int nStar, int nBytes, char *data,
    CkNcpyBufferPost *ncpyPost) {
  NodeShuffleBuf *b = new NodeShuffleBuf(srcNode, CkMyNode(), iSplit, nBins,
                                         nPart, nGas, nStar, nLoads);
  CkAssert(b->nBytes == nBytes);
  if(verbosity >= 2)
    fprintf(stderr, "Node %d PE %d: node shuffle: post for source node %d split %d: %d bins, %d particles, %d bytes, landing %p\n",
             CkMyNode(), CkMyPe(), srcNode, iSplit, nBins, nPart, nBytes, (void *)b->data);
  memcpy(b->bins, bins, nBins*sizeof(ShuffleBin));
  if(nLoads > 0) {
    memcpy(b->loads, loads, nLoads*sizeof(double));
    memcpy(b->parts_per_phase, parts, nLoads*sizeof(unsigned int));
  }
  // Tag: unique per (source node, split) on this node; decompositions
  // do not overlap.
  int tag = iSplit*CkNumNodes() + srcNode;
  // Record the landing buffer BEFORE matching and posting: the data
  // entry method may run before this one returns (the transfer can
  // complete inside the runtime calls below when the peer answers
  // within the same progress call), and it must find the entry.
  CmiLock(lockShuffle);
  CkAssert(postedShuffleBufs.find(tag) == postedShuffleBufs.end());
  postedShuffleBufs[tag] = b;
  CmiUnlock(lockShuffle);
  CkMatchBuffer(ncpyPost, 0, tag);
  CkPostBuffer(b->data, nBytes, tag);
}

/// @brief The node receive has landed in the posted buffer; hand the
/// bins to the destination pieces.
void DataManager::acceptNodeShuffle(int srcNode, int iSplit, int nBins, ShuffleBin *bins,
    int nLoads, double *loads, unsigned int *parts,
    int nPart, int nGas, int nStar, int nBytes, char *data) {
  if(verbosity >= 2)
    fprintf(stderr, "Node %d PE %d: node shuffle: data from source node %d split %d: %d bins, %d particles, %d bytes, data %p\n",
             CkMyNode(), CkMyPe(), srcNode, iSplit, nBins, nPart, nBytes, (void *)data);
  int tag = iSplit*CkNumNodes() + srcNode;
  CmiLock(lockShuffle);
  std::map<int, NodeShuffleBuf *>::iterator it = postedShuffleBufs.find(tag);
  if(it == postedShuffleBufs.end())
    CkAbort("node shuffle: data arrived from node %d split %d with no posted buffer", srcNode, iSplit);
  NodeShuffleBuf *b = it->second;
  postedShuffleBufs.erase(it);
  CmiUnlock(lockShuffle);
  CkAssert(data == b->data);
  deliverNodeShuffle(b);
}

/// @brief Hand every bin of a received (or local) node buffer to its
/// destination TreePiece.
void DataManager::deliverNodeShuffle(NodeShuffleBuf *buf) {
  // Once the last bin is sent, other PEs may consume every bin and
  // delete buf, so the loop bound must not be read from it.
  const int nBins = buf->nBins;
  buf->nPending = nBins;
  for(int i = 0; i < nBins; i++) {
    treePieces[buf->bins[i].destPiece].acceptNodeShuffleBin((intptr_t)buf, i);
  }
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

/// \brief Clear registeredTreePieces on this node.
void DataManager::clearRegisteredPieces(const CkCallback& cb) {
    registeredTreePieces.removeAll();
#ifdef CUDA
    registeredPEs.clear();
#endif
    contribute(cb);
}

#ifdef CUDA
#ifdef CUDACOOL
/// @brief Count the number of active gas particles on this node
/// @param cb Callback function to re-start the main thread
void DataManager::setupuDot(const CkCallback& cb){
   numActiveGasParts = 0;
   for (int i = 0; i < registeredTreePieces.size(); i++) {
        numActiveGasParts += registeredTreePieces[i].treePiece->getNumActiveGasParticles();
   }
   contribute(cb);
}
#endif
#endif

/// \brief Build a local tree inside the node.
///
/// This will be an exact superset of all the trees in this
/// processor. Only the minimum number of nodes is duplicated.  The
/// actual treebuilding is in a call to DataManager::buildProcessorTree.
/// @param msg contains the callback for when we are done.
///
void DataManager::combineLocalTrees(CkReductionMsg *msg) {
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
    root = buildProcessorTree(totalChares, &gtn[0]);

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
Tree::GenericTreeNode *DataManager::buildProcessorTree(int n, Tree::GenericTreeNode **gtn) {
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
    nodeTable.push_back(newNode);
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
      Tree::GenericTreeNode *ch = buildProcessorTree(newgtn.length(), &newgtn[0]);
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
 * obtain memory utilization statistics
 */
void DataManager::memoryStats(const CkCallback& cb)
{
    int mem = CmiMemoryUsage()/(1024*1024);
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

  DataManagerEwald(d_localParts, d_localVars, ewtGPU, cachedData,
                   savedNumTotalParticles, stream, ewaldCallback);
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
  // Direct free for large local tree buffers (bypasses pool but logs analytics)
  const char* funcTag = "DataManager::finishLocalWalk";
  hostFree(bufLocalMoments, funcTag);
  hostFree(bufLocalParts, funcTag);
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
    lwReq->firstParticle = 0;
    lwReq->lastParticle = savedNumTotalParticles-1;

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
	hostMalloc(&bufRemoteMoments, sRemMoments, funcTag);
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
	hostMalloc(&bufRemoteParts, sRemParts, funcTag);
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
/// record its index
#ifdef GPU_LOCAL_TREE_WALK
static inline void addTreeNodeToList(GenericTreeNode *nd,
                                     CkVec<CudaMultipoleMoments> &list,
                                     int &index) {
    nd->nodeArrayIndex = index;
    CudaMultipoleMoments cmm(nd->moments);
    cmm.lesser_corner = nd->boundingBox.lesser_corner;
    cmm.greater_corner = nd->boundingBox.greater_corner;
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
            parts = (ExternalGravityParticle *)p->second->data;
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

  for(int i = 0; i < numTreePieces; i++){
    TreePiece *tp = registeredTreePieces[i].treePiece;
    numNodes += tp->getNumNodes();
    numParticles += tp->getDMNumParticles();
  }
  numNodes -= cumNumReplicatedNodes;

  localMoments.reserve(numNodes);

  localMoments.length() = 0;

  // fill up postPrefetchMoments with node moments
  int nodeIndex = 0;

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
        addTreeNodeToList(node,localMoments,nodeIndex);
#else
        addNodeToList(node,localMoments,nodeIndex);
#endif //GPU_LOCAL_TREE_WALK
    }
    else if(type == Boundary || type == Internal){ // B,I 
#ifdef GPU_LOCAL_TREE_WALK
        addTreeNodeToList(node,localMoments,nodeIndex);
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

#ifdef CUDA_DM_PRINT_TREES
  CkPrintf("*************\n");
#endif

#if COSMO_PRINT_BK > 1
  CkPrintf("(%d): DM->GPU local tree\n", CkMyPe());
#endif
  size_t sLocalParts = numParticles*sizeof(CompactPartData);
  size_t sLocalMoments = localMoments.length()*sizeof(CudaMultipoleMoments);
#ifdef PINNED_HOST_MEMORY
  // Bypass pool for large local tree buffers (but log analytics)
  const char* funcTag = "DataManager::sendLocalData";
  hostMalloc(&bufLocalParts, sLocalParts, funcTag);
  hostMalloc(&bufLocalMoments, sLocalMoments, funcTag);
#else
  bufLocalParts = (CompactPartData *) malloc(sLocalParts);
  bufLocalMoments = (CudaMultipoleMoments *) malloc(sLocalMoments);
#endif

  int pTPindex = 0;
  treePiecesBufferFilled = 0;
  for(int i = 0; i < numTreePieces; i++){
      // Give fillGPUBuffer priority over SPH
      // We want the GPU kernels to start ASAP to minimize idle time on the host
      fillGPUMsg *msg = new (8*sizeof(int)) fillGPUMsg;
      msg->partIndex = pTPindex;
      msg->nParts = numParticles;
      *((int *)CkPriorityPtr(msg)) = -100000000 - i;
      CkSetQueueing(msg,CK_QUEUEING_IFIFO);
      treePieces[registeredTreePieces[i].treePiece->getIndex()].fillGPUBuffer(msg);
      pTPindex += registeredTreePieces[i].treePiece->getDMNumParticles();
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
      hostMalloc(&buf, savedNumTotalParticles*sizeof(VariablePartData), funcTag);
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
        hostFree(bufRemoteMoments, funcTagHost);
    if(bufRemoteParts != NULL)
        hostFree(bufRemoteParts, funcTagHost);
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
    gpuPoolFree(d_remoteMoments, stream, funcTag);
    gpuPoolFree(d_remoteParts, stream, funcTag);

    bLocalDataTransferred.store(false);
    bRemoteDataTransferred.store(false);
    // Set device pointers to nullptr
    d_localMoments = nullptr;
    d_localParts = nullptr;
    d_localVars = nullptr;
    d_remoteMoments = nullptr;
    d_remoteParts = nullptr;

        if(data->size > 0){
#ifdef PINNED_HOST_MEMORY
            const char* funcTag = "DataManager::updateParticlesFreeMemory";
            hostFree(data->buf, funcTag);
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
