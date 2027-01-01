#ifdef CUDACOOL
#include <cstring>
#include "PECool.h"
#include "HostCUDA.h"

/// Round up to keep each section of the pinned staging block aligned
static inline size_t stagingAlign(size_t n) {
    const size_t a = 64;
    return (n + a - 1) & ~(a - 1);
}

/// @brief Each TreePiece on this PE checks in once it completes updateuDot
///        Once all TreePieces are done, copy the particle cooling data to
///        the GPU and launch StiffStep
/// @param treePiece A reference to the treePiece that checked in
void PECool::finish(TreePiece *treePiece) {
    vtpLocal.push_back(treePiece);

    // On first call, find the total number of active pieces on this PE.
    // The charm++ location manager gives us this count in cTreePieces
    if(vtpLocal.size() == 1) {
        CkLocMgr *locMgr = treeProxy.ckLocMgr();
        locMgr->iterate(cTreePieces);
    }

    // check if we have everyone
    if(vtpLocal.size() < cTreePieces.count)
        return;

    // PE with no particles
    if (coolData.empty()) {
	finishIntegrateCb();
	return;
    }
    int numParts = coolData.size();
    int nv = stiff[0].nv;
    const char* funcTag = "PECool::finish";

    cudaChk(gpuPoolMalloc(&d_CoolData, numParts*sizeof(clDerivsData), stream, funcTag));
    cudaChk(gpuPoolMalloc(&d_Stiff, numParts*sizeof(STIFF), stream, funcTag));
    cudaChk(gpuPoolMalloc(&d_dtg, numParts*sizeof(double), stream, funcTag));

    cudaChk(gpuPoolMalloc(&d_y, numParts*nv*sizeof(double), stream, funcTag));
    cudaChk(gpuPoolMalloc(&d_ymin, numParts*nv*sizeof(double), stream, funcTag));
    cudaChk(gpuPoolMalloc(&d_y0, numParts*nv*sizeof(double), stream, funcTag));
    cudaChk(gpuPoolMalloc(&d_y1, numParts*nv*sizeof(double), stream, funcTag));
    cudaChk(gpuPoolMalloc(&d_q, numParts*nv*sizeof(double), stream, funcTag));
    cudaChk(gpuPoolMalloc(&d_d, numParts*nv*sizeof(double), stream, funcTag));
    cudaChk(gpuPoolMalloc(&d_rtau, numParts*nv*sizeof(double), stream, funcTag));
    cudaChk(gpuPoolMalloc(&d_ys, numParts*nv*sizeof(double), stream, funcTag));
    cudaChk(gpuPoolMalloc(&d_qs, numParts*nv*sizeof(double), stream, funcTag));
    cudaChk(gpuPoolMalloc(&d_rtaus, numParts*nv*sizeof(double), stream, funcTag));
    cudaChk(gpuPoolMalloc(&d_scrarray, numParts*nv*sizeof(double), stream, funcTag));

    // Deep copy each IntegratorContext
    for (int i = 0; i < numParts; i++) {
        coolData[i].IntegratorContext = &d_Stiff[i];
        coolData[i].cl = d_Cool;

        stiff[i].ymin = &d_ymin[i*nv];
        stiff[i].y0 = &d_y0[i*nv];
        stiff[i].y1 = &d_y1[i*nv];
        stiff[i].q = &d_q[i*nv];
        stiff[i].d = &d_d[i*nv];
        stiff[i].rtau = &d_rtau[i*nv];
        stiff[i].ys = &d_ys[i*nv];
        stiff[i].qs = &d_qs[i*nv];
        stiff[i].rtaus = &d_rtaus[i*nv];
        stiff[i].scrarray = &d_scrarray[i*nv];
	stiff[i].Data = &d_CoolData[i];
    }

    // Stage everything in one pinned host block so the copies are
    // truly asynchronous. With pageable memory, the device-to-host
    // copies block this PE until the kernel has finished.
    // Layout: coolData | stiff | yMin | yInt | dtg
    const size_t szCoolData = numParts*sizeof(clDerivsData);
    const size_t szStiff = numParts*sizeof(STIFF);
    const size_t szY = numParts*nv*sizeof(double);
    const size_t szDtg = numParts*sizeof(double);
    const size_t offStiff = stagingAlign(szCoolData);
    const size_t offYMin = offStiff + stagingAlign(szStiff);
    const size_t offYInt = offYMin + stagingAlign(szY);
    const size_t offDtg = offYInt + stagingAlign(szY);
    cudaChk(hostPoolMalloc(&h_staging, offDtg + szDtg, funcTag));

    h_coolData = reinterpret_cast<clDerivsData *>(h_staging);
    STIFF *h_stiff = reinterpret_cast<STIFF *>(h_staging + offStiff);
    double *h_yMin = reinterpret_cast<double *>(h_staging + offYMin);
    h_yInt = reinterpret_cast<double *>(h_staging + offYInt);
    double *h_dtg = reinterpret_cast<double *>(h_staging + offDtg);

    memcpy(h_coolData, coolData.data(), szCoolData);
    memcpy(h_stiff, stiff.data(), szStiff);
    memcpy(h_yMin, yMin.data(), szY);
    memcpy(h_yInt, yInt.data(), szY);
    memcpy(h_dtg, dtg.data(), szDtg);

    cudaChk(cudaMemcpyAsync(d_CoolData, h_coolData, szCoolData, cudaMemcpyHostToDevice, stream));
    cudaChk(cudaMemcpyAsync(d_Stiff, h_stiff, szStiff, cudaMemcpyHostToDevice, stream));
    cudaChk(cudaMemcpyAsync(d_ymin, h_yMin, szY, cudaMemcpyHostToDevice, stream));
    cudaChk(cudaMemcpyAsync(d_y, h_yInt, szY, cudaMemcpyHostToDevice, stream));
    cudaChk(cudaMemcpyAsync(d_dtg, h_dtg, szDtg, cudaMemcpyHostToDevice, stream));

    double t = 0.0;
    PeODESolver(d_Stiff, d_y, d_dtg, t, numParts, stream);

    // Results land in h_staging; finishuDot() reads them via
    // getCoolData() and getYInt() once the callback fires.
    cudaChk(cudaMemcpyAsync(h_yInt, d_y, szY, cudaMemcpyDeviceToHost, stream));
    cudaChk(cudaMemcpyAsync(h_coolData, d_CoolData, szCoolData, cudaMemcpyDeviceToHost, stream));

    finishCb = new CkCallback(CkIndex_PECool::finishIntegrateCb(), CkMyPe(), thisProxy);
    hapiAddCallback(stream, finishCb);
}

/// @brief Callback that triggers after the StiffStep kernel finishes. Calls finishuDot
///        every TreePiece on this PE
void PECool::finishIntegrateCb() {
    for (int i = 0; i < vtpLocal.size(); i++) {
       vtpLocal[i]->finishuDot();
    }
}

/// @brief Used by updateuDot to accumulate cooling data for individual particles
/// @param data A struct containing the data to eventually be shipped to the GPU
/// @return Current number of particles accumulated on this PE. Used to map TreePiece
///         arrays onto the PE arrays
int PECool::sendData(CoolRequest data) {
  d_Cool = data.d_Cool;

  coolData.push_back(*data.coolData);
  stiff.push_back(*(data.coolData->IntegratorContext));
  int nv = data.coolData->IntegratorContext->nv;
  for (int i = 0; i < nv; i++) {
    yMin.push_back(data.coolData->IntegratorContext->ymin[i]);
    yInt.push_back(data.y[i]);
  }

  dtg.push_back(data.dtg);

  return coolData.size()-1;
}

/// @brief Wipes the accumulated PE-level data for the next cooling calculation
void PECool::reset() {
    // This function is called by every TreePiece
    // Dont reset until the final TreePiece checks in
    treePiecesDone++;
    if (treePiecesDone == vtpLocal.size()) {
      treePiecesDone = 0;
      if (finishCb != nullptr) {
        delete finishCb;
        finishCb = nullptr;
      }
      if (!coolData.empty()) {
        const char* funcTag = "PECool::reset";
        cudaChk(gpuPoolFree(d_CoolData, stream, funcTag));
        cudaChk(gpuPoolFree(d_Stiff, stream, funcTag));
        cudaChk(gpuPoolFree(d_dtg, stream, funcTag));

        cudaChk(gpuPoolFree(d_y, stream, funcTag));
        cudaChk(gpuPoolFree(d_ymin, stream, funcTag));
        cudaChk(gpuPoolFree(d_y0, stream, funcTag));
        cudaChk(gpuPoolFree(d_y1, stream, funcTag));
        cudaChk(gpuPoolFree(d_q, stream, funcTag));
        cudaChk(gpuPoolFree(d_d, stream, funcTag));
        cudaChk(gpuPoolFree(d_rtau, stream, funcTag));
        cudaChk(gpuPoolFree(d_ys, stream, funcTag));
        cudaChk(gpuPoolFree(d_qs, stream, funcTag));
        cudaChk(gpuPoolFree(d_rtaus, stream, funcTag));
        cudaChk(gpuPoolFree(d_scrarray, stream, funcTag));

        cudaChk(hostPoolFree(h_staging, funcTag));
        h_staging = nullptr;
        h_coolData = nullptr;
        h_yInt = nullptr;
      }
      coolData.clear();
      stiff.clear();
      yMin.clear();
      yInt.clear();
      dtg.clear();

      cTreePieces.reset();
      vtpLocal.clear();
    }
}

#endif
