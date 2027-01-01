/** @file DataManager.h
 The DataManager holds data that TreePieces need access to, but not
 their own copy.
 @author Graeme Lufkin (gwl@u.washington.edu)
*/

#ifndef DATAMANAGER_H
#define DATAMANAGER_H

#include <vector>
#include <map>
#include <atomic>
#include <string>
#include "GenericTreeNode.h"
#include "NodeShuffle.h"
struct NodeShuffleBuf;
#include "ParallelGravity.decl.h"
#include "lymanwerner.h"

#ifdef CUDA
#include "memlog.h"
#include "MemoryPool.h"
#endif

#if CHARM_VERSION > 60401 && CMK_BALANCED_INJECTION_API
#include "ckBIconfig.h"
#endif

#ifdef COOLING_MOLECULARH
#define COOL_NV 5
#elif defined(COOLING_METAL)
#define COOL_NV 4
#else
#define COOL_NV 1
#endif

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

	/// The array of TreePieces I hold data for.
	CProxy_TreePiece treePieces;

protected:

	/// The array of splitter keys for the sort.
	std::vector<SFC::Key> boundaryKeys;

	/// An array identifying which chare is responsible for each interval of keys.
	std::vector<int> responsibleIndex;

	/// An array with how many particles are held by each TreePiece when sorted.
	std::vector<int> particleCounts;

	/// A list of roots of the TreePieces in this node
	// holds chare array indices of registered treepieces
	CkVec<TreePieceDescriptor> registeredTreePieces;

	/// @name Node-aggregated particle exchange (bNodeShuffle)
	//@{
	/// Lock for the counters below and for NodeShuffleBuf::nPending
	CmiNodeLock lockShuffle;
	/// Local TreePieces with particles to send, registered in
	/// TreePiece::unshuffleParticles
	std::vector<TreePiece *> shufflePieces;
	/// Outgoing buffers: one per destination node with data, more when
	/// it exceeds NODE_SHUFFLE_MAX_BYTES (indexed by ShuffleBin::iBuf)
	std::vector<NodeShuffleBuf *> outShuffleBufs;
	/// Zero-copy sends whose completion callbacks are outstanding
	std::vector<NodeShuffleBuf *> sentShuffleBufs;
	/// Zero-copy receives posted but not yet delivered, by tag
	/// (source node and split)
	std::map<int, NodeShuffleBuf *> postedShuffleBufs;
	/// Local pieces that have not yet copied their bins into
	/// outShuffleMsgs
	int nShuffleFillPending;
	/// Node of every TreePiece, from the reduction that starts the exchange
	std::vector<int> nodeOfPiece;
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

        EwtData *ewtGPU;
        EwaldReadOnlyData *cachedData;

#ifdef CUDACOOL
  // Used to determine whether cooling should be calculated on the GPU
  // Total number of active gas particles on this node
  int numActiveGasParts;
#endif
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

#ifdef CUDACOOL
	int Cool_nv; /// Number of variables for ODE solver
	COOL *d_Cool;
	RATES_T *d_Rates_T;
	UVSPECTRUM *d_Uvspectrum;
	float *d_MetalCoolln;
	float *d_MetalHeatln;
#endif // CUDACOOL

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

#ifdef CUDA
	// Pointers to particle and tree data on GPU
	CudaMultipoleMoments *d_localMoments;
        CudaMultipoleMoments *d_remoteMoments;
        CompactPartData *d_localParts;
	CompactPartData *d_remoteParts;
        VariablePartData *d_localVars;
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
        void setupuDot(const CkCallback& cb);
#ifdef CUDACOOL
        int getNumActiveGasParts() { return numActiveGasParts; }
#endif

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
        DataManager(){ }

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
#ifdef CUDACOOL
            const char* funcTag = "~DataManager";
	    gpuFree(d_Rates_T, nullptr, funcTag);
	    gpuFree(d_Uvspectrum, nullptr, funcTag);
	    gpuFree(d_MetalCoolln, nullptr, funcTag);
	    gpuFree(d_MetalHeatln, nullptr, funcTag);
	    gpuFree(d_Cool, nullptr, funcTag);
#endif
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
private:
	Tree::GenericTreeNode *buildProcessorTree(int n, Tree::GenericTreeNode **gtn);
	int createLookupRoots(Tree::GenericTreeNode *node, Tree::NodeKey *keys);
public:

/// \brief Collect roots of treepieces on this node.
///
/// The roots are stored in registeredChares to be used by TreePiece
/// combineLocalTrees.
    void notifyPresence(Tree::GenericTreeNode *root, TreePiece *treePiece);
    void clearRegisteredPieces(const CkCallback& cb);
    void combineLocalTrees(CkReductionMsg *msg);
    void registerShuffle(TreePiece *tp);
    void startNodeShuffle(CkReductionMsg *msg);
    void nodeShuffleFillDone();
    void acceptNodeShuffle(int srcNode, int iSplit, int nBins, ShuffleBin *bins,
        int nLoads, double *loads, unsigned int *parts,
        int nPart, int nGas, int nStar, int nBytes, char *data,
        CkNcpyBufferPost *ncpyPost);
    void acceptNodeShuffle(int srcNode, int iSplit, int nBins, ShuffleBin *bins,
        int nLoads, double *loads, unsigned int *parts,
        int nPart, int nGas, int nStar, int nBytes, char *data);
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
#ifdef CUDACOOL
    void coolDataToGPU(const CkCallback& cb);
#endif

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
    void CoolingSetTime(double z, // redshift
			double dTime, // Time
			const CkCallback& cb);
    void SetStarCM(double dCenterOfMass[4], const CkCallback& cb);
    void memoryStats(const CkCallback& cb);
    void resetReadOnly(Parameters param, const CkCallback &cb);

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
