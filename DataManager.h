/** @file DataManager.h
 The DataManager holds data that TreePieces need access to, but not
 their own copy.
 @author Graeme Lufkin (gwl@u.washington.edu)
*/

#ifndef DATAMANAGER_H
#define DATAMANAGER_H

#include <vector>
#include <map>
#include <unordered_map>
#include <atomic>
#include <memory>
#include <mutex>
#include <string>
#include "GenericTreeNode.h"
#include "NodeShuffle.h"
#include "SmoothGhosts.h"
struct NodeShuffleBuf;
struct ProcTreeTask;
#include "ParallelGravity.decl.h"
#include "lymanwerner.h"
#include "supernova.h"

#ifdef CUDA
#include "memlog.h"
#include "MemoryPool.h"
#endif
#ifdef CUDACOOL
#include "CoolGPU.h"
#endif

#if CHARM_VERSION > 60401 && CMK_BALANCED_INJECTION_API
#include "ckBIconfig.h"
#endif

/// Answers of DataManager::procMomentsRequest()
enum { PROC_MOMENTS_SEND, PROC_MOMENTS_WAIT, PROC_MOMENTS_READY };

/// @brief Particles iFirst to iLast of a piece: a chunk of a ReSmooth over
/// saved neighbour lists that the PEs of the process share
/// (TreePiece::savedReplayShare()).
struct SavedReplayChunk {
    TreePiece *tp;
    int iFirst, iLast;
    double t;    ///< wall time of the chunk in the current pass
    int bTaken;  ///< a PE has taken it in the current pass (atomic access)
};

/// @brief Information about TreePieces on an SMP node.
struct TreePieceDescriptor{
	TreePiece *treePiece;
        Tree::GenericTreeNode *root;

	TreePieceDescriptor(){}
	TreePieceDescriptor(TreePiece *tp_, GenericTreeNode *r){
		treePiece = tp_;
                root = r;
	}
};

/* IBM brain damage */
#undef hz
/// @brief Coefficients for the Fourier space part of the Ewald sum.
typedef struct ewaldTable {
  double hx,hy,hz;
  double hCfac,hSfac;
  int ihx,ihy,ihz;  ///< integer wave vector: hx = 2 pi/L ihx
} EWT;

#ifdef CUDA

struct UpdateParticlesStruct{
  CkCallback *cb;
  DataManager *dm;
  VariablePartData *buf;
  int size;
};


// store pointers to flattened buffers if !gpuFree 
struct PendingBuffers {
  CkVec<CudaMultipoleMoments> *moments;
  CkVec<CompactPartData> *particles;
  int chunk;
    /// Pointer to callback so it can be freed.
    CkCallback *cb;
};

#endif

/** The DataManager is used to store information that all TreePieces will need,
 but will not modify.  The first example is the list of splitter keys and the
 responsible chare for each interval.  This data is given to the DataManager by
 the Sorter.  The DataManager then instructs all the TreePieces on its node
 to evaluate the boundary keys.
 */
class DataManager : public CBase_DataManager {
	friend class TreePiece;
        friend class OctTreeBuildPhaseIWorker;
	friend class TreePieceReplica;
#ifdef PUSH_GRAVITY
	friend class PushGravityMgr;
#endif

	/// The array of TreePieces I hold data for.
	CProxy_TreePiece treePieces;

protected:

	/// The array of splitter keys for the sort.
	std::vector<SFC::Key> boundaryKeys;

	/// An array identifying which chare is responsible for each interval of keys.
	std::vector<int> responsibleIndex;

	/// Place of each TreePiece in responsibleIndex (its first entry), or
	/// responsibleIndex.size() for a TreePiece without a key interval.
	std::vector<int> placeOfPiece;
	void setPlaceOfPiece();
public:
	/// Place of TreePiece iPiece in responsibleIndex, or
	/// responsibleIndex.size() if it has no key interval.
	int placeOf(int iPiece) const {
	    return iPiece < (int)placeOfPiece.size() ? placeOfPiece[iPiece]
	        : (int)responsibleIndex.size();
	}
protected:

	/// An array with how many particles are held by each TreePiece when sorted.
	std::vector<int> particleCounts;

	/// (place, particles before the re-sort) of the local TreePieces
	/// whose domain received no particles in a re-sort into the old
	/// domains; guarded by __nodelock
	std::vector<int> emptiedPlaces;

	/// A list of roots of the TreePieces in this node
	// holds chare array indices of registered treepieces
	CkVec<TreePieceDescriptor> registeredTreePieces;

	/// @name Gravity particle fetches shared by the PEs of the process
	/// (bGravPartShare).  The gravity particle cache is per PE; the first
	/// PE to miss a remote bucket sends the request, later PEs wait for its
	/// reply, which is copied to their caches.  Entries belong to the
	/// merged tree and are cleared with it.
	//@{
	struct PartShareEntry {
	    /// Copy of the reply once it has arrived, owned here
	    CkCacheFillMsg<KeyType> *copy = nullptr;
	    /// PEs waiting for the reply
	    std::vector<int> waiters;
	};
	/// The entries are split by key into shards with a lock each, as all
	/// PEs of the process miss and receive remote buckets at the same time
	struct PartShareShard {
	    CmiNodeLock lock;
	    std::map<KeyType, PartShareEntry> map;
	    /// Map of the previous tree, freed by freeOldPartShare()
	    std::map<KeyType, PartShareEntry> old;
	};
	static const int nPartShareShards = 64;
	PartShareShard partShareShards[nPartShareShards];
	PartShareShard &partShareShard(KeyType key) {
	    uint64_t h = (uint64_t)key ^ (uint64_t)(key >> 32);
	    return partShareShards[(h * 0x9E3779B97F4A7C15ULL) >> 58];
	}
	//@}

	/// @name Smooth set-up barrier (TreePiece::smoothSetupBarrier)
	//@{
	CmiNodeLock lockSmoothSetup;
	/// Pieces of this process expected at the barrier; 0 between passes
	int nSmoothSetupExpected;
	/// Pieces of this process that have set up for the current pass
	std::vector<int> smoothSetupArrived;
	//@}

	/// @name ReSmooths over saved neighbour lists shared by the PEs of the
	/// process (TreePiece::reSmoothSaved)
	//@{
	CmiNodeLock lockSavedReplay;
	/// Pieces of this process expected in the pass; 0 between passes
	int nSavedReplayExpected;
	/// Pieces of this process that have started the current pass, with the
	/// ranks of their PEs
	std::vector<std::pair<int, TreePiece *> > savedReplayArrived;
	/// Their particles in chunks of about equal pair count, by rank, cut in
	/// the first pass over the lists and cleared with the lists
	/// (divBGhostFree())
	std::vector<SavedReplayChunk> savedReplayChunks;
	/// The chunks of rank r start at savedReplayFirst[r]
	std::vector<int> savedReplayFirst;
	/// The pieces of this process that saved lists, with the ranks of their
	/// PEs (cleared with the lists)
	std::vector<std::pair<int, TreePiece *> > savedReplayPieces;
	//@}

	/// @name Node-aggregated particle exchange (bNodeShuffle)
	//@{
	/// Lock for the counters below and for NodeShuffleBuf::nPending
	CmiNodeLock lockShuffle;
	/// Local TreePieces with particles to send, registered in
	/// TreePiece::unshuffleParticles
	std::vector<TreePiece *> shufflePieces;
	/// Outgoing buffer per destination node (NULL if nothing to send)
	std::vector<NodeShuffleBuf *> outShuffleBufs;
	/// Zero-copy sends whose completion callbacks are outstanding
	std::vector<NodeShuffleBuf *> sentShuffleBufs;
	/// Zero-copy receives posted but not yet delivered, by source node
	std::map<int, NodeShuffleBuf *> postedShuffleBufs;
	/// Local pieces that have not yet copied their bins into
	/// outShuffleMsgs
	int nShuffleFillPending;
	/// Node of every TreePiece, from the reduction that starts the exchange
	std::vector<int> nodeOfPiece;
	//@}

	/// @name One request per process for the moments of a remote node
	/// during the tree build (MERGE_REMOTE_REQUESTS)
	//@{
	/// A remote node's moments as its owner sent them, and the pieces
	/// on the other PEs of this process that need them too
	struct ProcMoments {
	    int requester;              ///< piece that sent the request
	    bool bFilled;               ///< the reply has arrived
	    Tree::NodeType type;
	    int firstParticle;
	    int numParticles;
	    int remIdx;
	    MultipoleMoments moments;
	    OrientedBox<double> box;
	    OrientedBox<double> boxBall;
	    unsigned int iParticleTypes;
	    int64_t nSPH;
	    std::vector<int> waiting;   ///< pieces to pass the reply on to
	};
	/// The table is split by key into shards with a lock each, as all
	/// PEs of the process merge their requests at the same time
	struct ProcMomentsShard {
	    CmiNodeLock lock;
	    std::map<Tree::NodeKey, ProcMoments> table;
	};
	static const int nProcMomentsShards = 64;
	ProcMomentsShard procMomentsShards[nProcMomentsShards];
	ProcMomentsShard &procMomentsShard(Tree::NodeKey key) {
	    uint64_t h = (uint64_t)key ^ (uint64_t)(key >> 32);
	    return procMomentsShards[(h * 0x9E3779B97F4A7C15ULL) >> 58];
	}
	/// Lock for the piece count below and for emptying the table
	CmiNodeLock lockProcMoments;
	/// Pieces of this process inside a tree build; the table is
	/// emptied when the last one finishes
	int nProcMomentsPieces;
	/// Moment requests for the pieces of this process: any PE of the
	/// process answers them once the piece's local tree is built
	struct MomentsServer {
	    TreePiece *tp;      ///< the piece, if it builds its tree here
	    bool bBuilt;        ///< its local tree is built
	    /// requests (key, sender) that arrived before that
	    std::vector<std::pair<Tree::NodeKey, int> > pending;
	};
	/// The pieces of this process in the current tree build, by piece
	/// index, split into shards with a lock each
	struct MomentsServerShard {
	    CmiNodeLock lock;
	    std::unordered_map<int, MomentsServer> pieces;
	};
	static const int nMomentsServerShards = 64;
	MomentsServerShard momentsServerShards[nMomentsServerShards];
	/// Process of every piece, from its last moment reply (-1: none
	/// yet); a piece that has moved since is found by forwarding
	std::unique_ptr<std::atomic<int>[]> ownerNode;
	int nOwnerNode;
	//@}
#ifdef CUDA
        /// @brief counter for the number of tree nodes that are
        /// replicated by TreePieces that share the same address space.
        int cumNumReplicatedNodes;
        /// Counter for TreePieces ready for serializeLocalTree()
        int treePiecesDone;
        int savedChunk;
        /// Counter for TreePieces which have completed their remote Prefetch.
        int treePiecesDonePrefetch;
public:
        /// Indicates that the local Tree data is on the GPU
        std::atomic<bool> bLocalDataTransferred;
        /// Indicates that the remote Tree data is on the GPU
        std::atomic<bool> bRemoteDataTransferred;
protected:
        /// Indicates that Ewald is done or is not needed.
        bool bEwaldDone;
        /// Counter for PEs that are ready to get their acclerations updated.
        int PEsWantParticlesBack;
        /// Keep track of which PEs have TreePieces
        std::set<int> registeredPEs;
        /// Reference count for Pieces that have finished updating
        /// their acclerations.
        int treePiecesParticlesUpdated;
        int savedNumTotalParticles;
        int savedNumActiveParticles;
        int savedNumTotalNodes;
        // keeps track of buckets of particles that were
        // received during the prefetch and which were subsequently
        // shipped off to the gpu - XXX
        // not including cached particles in postfrefetch entities shipped to gpu
        // since it is hard to count their number given just the pointer to the cache entry
        // * either do not concern yourself with cached particles
        // * or for each entry, get key, find bucket node in CM, DM or TPs and get number
        // for now, the former
        std::map<NodeKey, int> cachedPartsOnGpu;
        // local particles that have been copied to the gpu
        //std::map<NodeKey, int> localPartsOnGpu;

        // TreePiece counter for multi-threaded GPU host buffer copy
	int treePiecesBufferFilled;

	// Request for local GPU tree walk
	CudaRequest *lwReq;

        /// Callback pointers to pass to HAPI.
        CkCallback *localTransferCallback;
        CkCallback *localWalkCallback;
        CkCallback *ewaldCallback;

        PendingBuffers *currentChunkBuffers;
        // queue that stores all pending chunk transfers
        CkQ<PendingBuffers *> pendingChunkTransferQ;

        // last remote chunk's size in moments and particles
        int lastChunkMoments;
        int lastChunkParticles;
        /// host buffer to transfer remote moments to GPU
        CudaMultipoleMoments *bufRemoteMoments;
        /// host buffer to transfer remote particles to GPU
        CompactPartData *bufRemoteParts;

        /// Vector to accumulate localMoments for transfering to GPU
        CkVec<CudaMultipoleMoments> localMoments;
        /// host buffer to transfer local moments to GPU
        CudaMultipoleMoments *bufLocalMoments;
        /// host buffer to transfer local particles to GPU
        CompactPartData *bufLocalParts;
        /// host buffer with the indices in bufLocalParts of the active
        /// particles; NULL when all are active
        int *bufActiveList;

        EwtData *ewtGPU;
        EwaldReadOnlyData *cachedData;

	cudaStream_t stream; // For data transfers and local tree walk

#endif
	/// The root of the combined trees
	Tree::GenericTreeNode * root;
	/// Table for nodes created by the DataManager to combine trees.
	/// Kept track of here so we can delete them when done.
	CkVec<GenericTreeNode *> nodeTable;

	/// Number of chunks in which the tree was splitted during last combine operation
	int oldNumChunks;
	/// Nodes currently used as roots for remote computation
	Tree::NodeKey *chunkRoots;
        /// Lookup table for the chunkRoots
        Tree::NodeLookupType chunkRootTable;

public:
  CProxy_TreePiece getTreePieces() { return treePieces; }
  CkVec<TreePieceDescriptor> getRegisteredTreePieces() { return registeredTreePieces; }

	/* 
	 ** Cooling 
	 */
	COOL *Cool;
	/// Generation of the time Cool is set to (0: never set); see
	/// coolingSetTimeGen()
	std::atomic<int> iCoolTimeGen;
	CmiNodeLock lockCoolTime;
	void coolingSetTimeGen(int gen, double z, double dTime);
    /*
     * LW Feedback
     */
    LWDATA *LWData;
	/// @brief log of star formation events.
	///
	/// Star formation events are stored on the data manager since there
	/// is no need to migrate them with the TreePiece.
	StarLog *starLog;
    HMStarLog *hmStarLog;
	/// @brief Lock for accessing starlog from TreePieces
	CmiNodeLock lockStarLog;
	/// @brief Lock for accessing hmstarlog from TreePieces
    CmiNodeLock lockHMStarLog;
    /// @brief SNIa integrals shared by the TreePieces of this process,
    /// created on the first call.
    NSNIaMemo *nsniaMemo() {
        std::call_once(onceNSNIaMemo,
                       [this] { pNSNIaMemo.reset(new NSNIaMemo()); });
        return pNSNIaMemo.get();
    }
#ifdef CUDACOOL
    /// The GPU cooling batches of this process
    CoolGpu coolGpu;
#endif
private:
    std::unique_ptr<NSNIaMemo> pNSNIaMemo;
    std::once_flag onceNSNIaMemo;
public:

#ifdef CUDA
	// Pointers to particle and tree data on GPU
	CudaMultipoleMoments *d_localMoments;
        CudaMultipoleMoments *d_remoteMoments;
        CompactPartData *d_localParts;
	CompactPartData *d_remoteParts;
        VariablePartData *d_localVars;
        int *d_activeList;
        size_t sMoments;
        size_t sCompactParts;
        size_t sVarParts;

	/// @brief log of CUDA memory events.
	MemLog *memLog;
	/// @brief Lock for accessing memlog from CUDA wrappers
	CmiNodeLock lockMemLog;
	/// @brief Flag to enable GPU memory logging
	int bGpuMemLogger;
	
	/// @brief log of CPU (host) memory events.
	MemLog *cpuMemLog;
	/// @brief Lock for accessing CPU memlog
	CmiNodeLock lockCpuMemLog;
	/// @brief Flag to enable CPU memory logging
	int bCpuMemLogger;
	/// @brief Target capacity for host pool trim in GB
	double dHostPoolTargetCapacityGB;
	/// @brief Minimum capacity per bucket during trim in MB
	int nHostPoolMinCapacityPerBucketMB;
	/// @brief Flag to enable host pool debug output
	int bHostPoolDebug;

	/// Allow TreePiece::fillGPUBuffer to access node-wide buffers and data
	CudaMultipoleMoments* getLocalMoments() { return localMoments.getVec(); }
	CudaMultipoleMoments* getBufLocalMoments() { return bufLocalMoments; }
	CompactPartData* getBufLocalParts() { return bufLocalParts; }
	int* getBufActiveList() { return bufActiveList; }

	/// Gravity time of this process (its first piece starting to its
	/// last piece finishing) and its active particles, reported with
	/// the gravity reduction (gravityRecord())
	static const int nGravRecord = 5;
	std::atomic<int> nGravStarted{0};
	std::atomic<bool> bGravRecordTaken{false};
	std::atomic<int64_t> nGravActive{0};
	std::atomic<double> tGravEnd{0.0};
	double tGravStart = 0.0;
	int iGravRung = 0;
	int iGravPath = 0;
	/// Mean gravity time of this process per rung and path,
	/// [2*rung + path] (path 0: CPU, 1: GPU)
	std::vector<double> tGravMean;
	/// Path of the last call on each rung (-1: none)
	std::vector<int> iGravLastPath;
	void gravityStart(int iRung, int bUseCpu);
	void gravityPieceDone();
	void gravityRecord(double rec[nGravRecord]);
#endif

	DataManager(const CkArrayID& treePieceID);
	DataManager(CkMigrateMessage *);

        void startLocalWalk();
        void finishLocalWalk();
        void resumeRemoteChunk();
#ifdef CUDA
        void startEwaldGPU();
        void finishEwaldGPU();
        void createStream(const CkCallback& cb);
        void donePrefetch(int chunk); // serialize remote chunk wrapper
        void serializeLocalTree();

#ifdef GPU_LOCAL_TREE_WALK
        void transformLocalTreeRecursive(GenericTreeNode *node, CkVec<CudaMultipoleMoments>& localMoments);
#endif //GPU_LOCAL_TREE_WALK
        
        // actual serialization methods
        PendingBuffers *serializeRemoteChunk(GenericTreeNode *);
	void serializeLocal(GenericTreeNode *);
	void transferLocalToGPU(int nParts);
        void freeLocalTreeMemory();
        void freeRemoteChunkMemory(int chunk);
        void transferParticleVarsBack(bool bFromEwald);
        void updateParticles(UpdateParticlesStruct *data);
        void updateParticlesFreeMemory(UpdateParticlesStruct *data);
        void initiateNextChunkTransfer();
        DataManager(){}

#endif

private:
        void init();

public:

	~DataManager() {
	    for (unsigned int i = 0; i < nodeTable.length(); i++) {
      		delete nodeTable[i];
    		}
    	    nodeTable.clear();

#ifdef CUDA
	    cudaStreamDestroy(stream);
#endif

	    CoolFinalize(Cool);
        LymanWernerTableFinalize(LWData);
	    delete starLog;
        delete hmStarLog;
	    CmiDestroyLock(lockStarLog);
        CmiDestroyLock(lockHMStarLog);
#ifdef CUDA
        if(ewtGPU != nullptr) {
#ifdef PINNED_HOST_MEMORY
            const char* funcTag = "DataManager::finishEwaldGPU";
            hostFree(ewtGPU, funcTag);
            hostFree(cachedData, funcTag);
#else
            free(ewtGPU);
            free(cachedData);
#endif
        }

	    delete memLog;
	    CmiDestroyLock(lockMemLog);
#endif
	    }

	/// Called by ORB Sorter, save the list of which TreePiece is
	/// responsible for which interval.
	void acceptResponsibleIndex(const int* responsible, const int n,
				    const CkCallback& cb);
	/// Called by the Sorter, I save these final keys and the list
	/// of which TreePiece is responsible for which interval.
	/// This routine then calls TreePiece::unshuffleParticles to
	/// move the particles around.
	/// @param keys vector of boundary keys
	/// @param responsible vector of which piece is responsible
	/// for which interval
	/// @param bins number of particles in each interval.
	void acceptFinalKeys(const SFC::Key* keys, const int* responsible, uint64_t* bins, const int n, const CkCallback& cb);
	void noteEmptiedPlace(int place, int nBefore);
	void collectEmptiedDomains(const CkCallback& cb);
	void dropEmptyDomains(const int n, const int* places,
			      const CkCallback& cb);
	void pup(PUP::er& p);

#ifdef CUDA
        /*
        std::map<NodeKey, int> &getLocalPartsOnGpuTable(){
          return localPartsOnGpu;
        }
        */
        std::map<NodeKey, int> &getCachedPartsOnGpuTable(){
          return cachedPartsOnGpu;
        }
#endif
	// Functions used to create a tree inside the DataManager comprising
	// all the trees in the TreePieces in the local node
public:
	Tree::GenericTreeNode *buildProcessorTree(int n, Tree::GenericTreeNode **gtn,
						  CkVec<GenericTreeNode *> &table);
private:
	Tree::GenericTreeNode *buildProcessorTreeTop(int n,
	    Tree::GenericTreeNode **gtn, int nLevels,
	    std::vector<ProcTreeTask> &tasks,
	    std::vector<Tree::GenericTreeNode *> &top);
	Tree::GenericTreeNode *buildProcessorTreeShared(int n,
	    Tree::GenericTreeNode **gtn);
	int createLookupRoots(Tree::GenericTreeNode *node, Tree::NodeKey *keys);
public:

/// \brief Collect roots of treepieces on this node.
///
/// The roots are stored in registeredChares to be used by TreePiece
/// combineLocalTrees.
    void notifyPresence(Tree::GenericTreeNode *root, TreePiece *treePiece);
    bool smoothSetupArrive(int iPiece, std::vector<int> &ready);
    bool savedReplayArrive(TreePiece *tp,
                           std::vector<std::pair<int, TreePiece *> > &pieces);
    void *partShareRequest(KeyType key, bool &bSend);
    bool partShareArrived(CkCacheFillMsg<KeyType> *msg, std::vector<int> &waiters);
    void partShareClear();
    void freeOldPartShare();
    void procMomentsEnter();
    void procMomentsLeave();
    int procMomentsRequest(Tree::NodeKey key, int piece, ProcMoments &reply);
    void procMomentsArrived(Tree::NodeKey key, const ProcMoments &reply,
                            std::vector<int> &waiting);
    /// @brief Process of piece @a piece as its last moment reply gave
    /// it, or -1
    int nodeOfOwner(int piece) const {
        return piece < nOwnerNode
            ? ownerNode[piece].load(std::memory_order_relaxed) : -1;
    }
    void learnNodeOfOwner(int piece, int node) {
        if(piece < nOwnerNode)
            ownerNode[piece].store(node, std::memory_order_relaxed);
    }
    void momentsServerStart(int piece, TreePiece *tp);
    void momentsServerBuilt(int piece);
    void requestRemoteMomentsNode(int n, const Tree::NodeKey *keys,
                                  int piece, const int *senders);
    void ballQuery(int n, const char *data);
    void ballQueryDtNew(int n, const char *data);
    void ballQueryStats(const CkCallback& cb);
    void clearRegisteredPieces(const CkCallback& cb);
    void combineLocalTrees(CkReductionMsg *msg);
    void registerShuffle(TreePiece *tp);
    void startNodeShuffle(CkReductionMsg *msg);
    void nodeShuffleFillDone();
    void acceptNodeShuffle(int srcNode, int nBins, ShuffleBin *bins,
        int nLoads, double *loads, unsigned int *parts,
        int nPart, int nGas, int nStar,
        int iChunk, size_t offset, int nBytes, char *data,
        CkNcpyBufferPost *ncpyPost);
    void acceptNodeShuffle(int srcNode, int nBins, ShuffleBin *bins,
        int nLoads, double *loads, unsigned int *parts,
        int nPart, int nGas, int nStar,
        int iChunk, size_t offset, int nBytes, char *data);
    void nodeShuffleSent(CkDataMsg *msg);
    void deliverNodeShuffle(NodeShuffleBuf *buf);
    void releaseNodeShuffle(NodeShuffleBuf *buf);
    void getChunks(int &num, Tree::NodeKey *&roots);
    inline Tree::GenericTreeNode *chunkRootToNode(const Tree::NodeKey k) {
      NodeLookupType::iterator iter = chunkRootTable.find(k);
      if (iter != chunkRootTable.end()) return iter->second;
      else return NULL;
    }
    inline Tree::GenericTreeNode *getRoot() { return root; }

    /// table for the Ewald h-loop
    std::vector<EWT> ewt;
#ifdef HEXADECAPOLE
    MOMC momcRoot;		/* complete moments of root */
#endif
    /// Periodic size of box
    Vector3D<cosmoType> fPeriod;
    /// Limit of Ewald h-loop
    double dEwhCut;
    double fEwCut;
    int nReplicas;
    void EwaldInit();

    void initCooling(double dGmPerCcUnit, double dComovingGmPerCcUnit,
		     double dErgPerGmUnit, double dSecUnit, double dKpcUnit,
		     COOLPARAM inParam, const CkCallback& cb);
    void initStarLog(std::string _fileName, const CkCallback &cb);
    void initMemLog(std::string _fileName, int bGpuMemLoggerFlag, const CkCallback &cb);
    void initCpuMemLog(std::string _fileName, int bCpuMemLoggerFlag, const CkCallback &cb);
#ifdef CUDA
    void flushMemLog(const CkCallback& cb);
    void flushCpuMemLog(const CkCallback& cb);
    void trimHostPool(double targetCapacityGB, const CkCallback& cb);
    void refillHostPool(const CkCallback& cb);
#endif
    void initLWData(const CkCallback& cb);
    void initHMStarLog(std::string _fileName, const CkCallback &cb);
    void dmCoolTableRead(double *dTableData, int nData, const CkCallback& cb);
    void CoolingSetTime(int gen, // generation of this time
			double z, // redshift
			double dTime, // Time
			const CkCallback& cb);
    void SetStarCM(double dCenterOfMass[4], const CkCallback& cb);
    void memoryStats(const CkCallback& cb);
    void resetReadOnly(Parameters param, const CkCallback &cb);

    /// Ghost copies kept between ReSmooths over saved neighbour lists
    SmoothGhosts ghosts;
    /// Callback of the ghost exchange in progress
    CkCallback cbGhost;
#ifdef MHD
    void divBGhostSetup(const CkCallback& cb);
    void divBGhostFree(const CkCallback& cb);
    /// the static cleaning's statistics the mode-0 replays of this
    /// process's PEs gathered (divBCleanStats() layout), reset after
    void divBCleanStatsCollect(const CkCallback& cb);
    /// A ReSmooth over the saved lists of all this process's pieces in one
    /// entry (TreePiece::reSmoothSavedNode())
    void reSmoothSavedNode(CkPointer<SmoothParams> p, const CkCallback& cb);
    /// TreePiece::divBCleanStep() of all this process's pieces that saved
    /// lists in one entry
    void divBCleanStepNode(int activeRung, double dt, int iWhat,
                           const CkCallback& cb);
    void divBGhostRefresh(const CkCallback& cb);
    void divBGhostRecvRefresh(int iSrcNode, int nKeys, int64_t nPart,
                              uint64_t hash, int n, const double *v);
    void divBGhostReturn(const CkCallback& cb);
    void divBGhostRecvReturn(int iSrcNode, int nKeys, int64_t nPart,
                             uint64_t hash, int n, const double *v);
#endif

  public:
  static Tree::GenericTreeNode *pickNodeFromMergeList(int n, GenericTreeNode **gtn, int &nUnresolved, int &pickedIndex);
};

inline static void setBIconfig()
{
#if CHARM_VERSION > 60401 && CMK_BALANCED_INJECTION_API
    if (CkMyRank()==0) {
#define GNI_BI_DEFAULT    64
      uint16_t cur_bi = ck_get_GNI_BIConfig();
      if (cur_bi > GNI_BI_DEFAULT) {
        ck_set_GNI_BIConfig(GNI_BI_DEFAULT);
      }
    }
    if (CkMyPe() == 0)
      CkPrintf("Balanced injection is set to %d.\n", ck_get_GNI_BIConfig());
#endif
}

/** @brief Control recording of Charm++ projections logs
 *
 *  The constructors for this class are also used to set default
 *  node-wide communication parameters.
 */
class ProjectionsControl : public CBase_ProjectionsControl { 
  public: 
  ProjectionsControl() {
#ifdef CUDA
    // GPUs are assigned to nodes in a round-robin fashion. This allows the user to define
    // one virtual node per device and utilize multiple GPUs on a single node
    // Because devices are assigned per-PE, this is a convenient place to call setDevice
    // Note that this code has nothing to do with initializing projections
    int numGpus;
    cudaGetDeviceCount(&numGpus);
    cudaSetDevice(CmiMyNode() % numGpus);
#endif
    setBIconfig();
    LBTurnCommOff();
#ifndef LB_MANAGER_VERSION
    // Older Charm++ requires this to avoid excessive delays between successive LBs even
    // when using AtSync mode
    LBSetPeriod(0.0);
#endif
  } 
  ProjectionsControl(CkMigrateMessage *m) : CBase_ProjectionsControl(m) {
#ifdef CUDA
    // GPUs are assigned to nodes in a round-robin fashion. This allows the user to define
    // one virtual node per device and utilize multiple GPUs on a single node
    // Because devices are assigned per-PE, this is a convenient place to call setDevice
    // Note that this code has nothing to do with initializing projections
    int numGpus;
    cudaGetDeviceCount(&numGpus);
    cudaSetDevice(CmiMyNode() % numGpus);
#endif
    setBIconfig();
    LBTurnCommOff();
#ifndef LB_MANAGER_VERSION
    // Older Charm++ requires this to avoid excessive delays between successive LBs even
    // when using AtSync mode
    LBSetPeriod(0.0);
#endif
  } 
 
  void on(CkCallback cb) { 
    if(CkMyPe() == 0){ 
      CkPrintf("\n\n**** PROJECTIONS ON *****\n\n"); 
    } 
    traceBegin();  
    contribute(cb); 
  } 
 
  void off(CkCallback cb) { 
    if(CkMyPe() == 0){ 
      CkPrintf("\n\n**** PROJECTIONS OFF *****\n\n"); 
    } 
    traceEnd();  
    contribute(cb); 
  } 

  void pup(PUP::er &p){
    CBase_ProjectionsControl::pup(p);
  }
}; 

#endif //DATAMANAGER_H
