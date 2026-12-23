#ifndef PE_LIST_H
#define PE_LIST_H

#ifdef CUDA
#include "ParallelGravity.h"

/// @brief PE-level group to coordinate gravity interaction list calculations
/// on the GPU
///
/// There is one instance of this class for each type of walk (particle/node,
/// local, remote, remote-resume). Walks are done at the TreePiece level and
/// the data from each walk is consolidated via the sendList function. Once
/// all of the walks have finished, the finishWalk routine moves the
/// interaction lists to the GPU and starts the computation.
///
/// When GPU_LOCAL_TREE_WALK is enabled, only the remote and remote-resume
/// walks are handled here.
class PEList : public CBase_PEList
{
    /// non-empty TreePieces that have completed their walk on this PE
    int nCompleted;
    /// Count of TreePieces with particles on this PE
    NonEmptyTreePieceCounter cTreePieces;

    vector<ILCell> iList;

    vector<int> bucketMarkers;
    int finalBucketMarker;
    vector<int> bucketStarts;
    vector<int> bucketSizes;

    vector<CompactPartData> missedParts;
    vector<CudaMultipoleMoments> missedNodes;

    ILCell* iListHost;
    CompactPartData* missedPartsHost;
    CudaMultipoleMoments* missedNodesHost;
    int *bucketMarkersHost;
    int *bucketStartsHost;
    int *bucketSizesHost;
    /// Capacities (bytes) of the pinned buffers above; they are kept between
    /// steps, since cudaMallocHost/cudaFreeHost per launch cost seconds per step
    size_t iListHostCap, missedPartsHostCap, missedNodesHostCap;
    size_t bucketMarkersHostCap, bucketStartsHostCap, bucketSizesHostCap;
    void initHostBuffers() {
        iListHost = nullptr; missedPartsHost = nullptr; missedNodesHost = nullptr;
        bucketMarkersHost = nullptr; bucketStartsHost = nullptr; bucketSizesHost = nullptr;
        iListHostCap = missedPartsHostCap = missedNodesHostCap = 0;
        bucketMarkersHostCap = bucketStartsHostCap = bucketSizesHostCap = 0;
    }

    CudaRequest *request;

    /// Type of request
    int bNode;
    int bRemote;
    int bResume;

    /// Flags whether the GPU kernel launch was delayed due to the data transfer
    int bKernelDelayed;

    cudaStream_t stream;
    CkCallback *finishCb;

    cudatype fperiod;

  public:
    PEList(int _bNode, int _bRemote, int _bResume) {
        bNode = _bNode;
        bRemote = _bRemote;
        bResume = _bResume;

        nCompleted = 0;
        bKernelDelayed = 0;

        finalBucketMarker = -1;
        request = nullptr;
        initHostBuffers();
        cudaStreamCreate(&stream);
    }
    PEList(CkMigrateMessage *m) : CBase_PEList(m) {
        nCompleted = 0;
	bKernelDelayed = 0;

	finalBucketMarker = -1;
	request = nullptr;
	initHostBuffers();
	cudaStreamCreate(&stream);
    }
    ~PEList();
    void pup(PUP::er &p) {
        CBase_PEList::pup(p);

        p|bNode;
        p|bRemote;
        p|bResume;
    }

    void finishWalk();
    void launchKernel();
    void finishWalkCb();
    void tryLaunchDelayedKernel();
    void sendList(TreePiece *treePiece, CudaRequest *data);
    void reset();
};

#endif
#endif
