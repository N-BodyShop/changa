/// @file CoolGPU.cu
/// GPU cooling: the device code of the cooling module and its launch.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <algorithm>
#include "hapi.h"
#include "CoolGPU.h"
#include "MemoryPool.h"

#ifdef __CUDA_ARCH__
/*
 * The cooling module, compiled here only for the device; its host code is
 * built from the .c file as in every build.
 */
#if defined(COOLING_COSMO)
#include "cooling_cosmo.c"
#include "cooling_gpu_cosmo.h"
#else
#ifdef COOLING_MOLECULARH
#include "cooling_metal_H2.c"
#else
#include "cooling_metal.c"
#endif
#include "cooling_gpu.h"
#endif
#endif

#define COOLGPU_BLOCK 64            ///< threads per block
#define COOLGPU_THREADS_SM 256      ///< that a multiprocessor's registers hold
#ifdef COOLING_COSMO
#define COOLGPU_MAX_EVAL 1000       ///< evaluations before a particle goes to the host
#else
#define COOLGPU_MAX_EVAL 100
#endif
#define COOLGPU_MIN_LAUNCH 16384    ///< particles worth a launch before the PEs are idle

/// The cooling, with device tables: the same for every batch of a uDot
__constant__ COOL coolConst;

__global__ void __launch_bounds__(COOLGPU_BLOCK)
coolGpuKernel(CoolGpuPart *parts, int n, int *next, STIFF stiff)
{
#ifdef __CUDA_ARCH__
    coolLanes((COOL *)&coolConst, parts, n, next, stiff, COOLGPU_MAX_EVAL);
#endif
}

static void coolGpuChk(cudaError_t err, const char *call)
{
    if(err != cudaSuccess) {
        fprintf(stderr, "GPU cooling: %s failed: %s\n", call,
                cudaGetErrorString(err));
        abort();
        }
}
#define COOLGPU_CHK(call) coolGpuChk((call), #call)

CoolGpu::Slots CoolGpu::reserve(int nWant)
{
    const char *funcTag = "CoolGpu::reserve";
    std::lock_guard<std::mutex> guard(lock);
    Slots s = {-1, nullptr, 0};
    if(iFilling < 0) {
        for(int i = 0; i < nBatch && iFilling < 0; i++)
            if(batches[i].state == FREE)
                iFilling = i;
        if(iFilling < 0)
            return s;
        Batch &b = batches[iFilling];
        if(b.parts == nullptr) {
            COOLGPU_CHK(cudaStreamCreate(&b.stream));
            COOLGPU_CHK(hostMalloc(&b.parts, nPerBatch*sizeof(CoolGpuPart),
                                   funcTag));
            COOLGPU_CHK(gpuMalloc(&b.next, sizeof(int), b.stream, funcTag));
            }
        b.state = FILLING;
        b.n = b.nFilled = 0;
        b.pieces.clear();
        }
    Batch &b = batches[iFilling];
    s.iBatch = iFilling;
    s.parts = b.parts + b.n;
    s.n = std::min(nWant, nPerBatch - b.n);
    b.n += s.n;
    if(b.n == nPerBatch)
        iFilling = -1;
    return s;
}

void CoolGpu::filled(const Slots &s, int iPe, std::function<void()> &&done)
{
    std::lock_guard<std::mutex> guard(lock);
    Batch &b = batches[s.iBatch];
    b.nFilled += s.n;
    b.pieces.emplace_back(iPe, std::move(done));
}

/// The cooling cl on the device.  What the kernel reads of it changes only
/// between the uDots, when no batch runs; its, which the integrations on the
/// host set at any time, is left out.  Of the metal tables,
/// clRateMetalTable() reads two redshifts: only these are copied.
void CoolGpu::setCool(const COOL *cl, cudaStream_t stream)
{
    const char *funcTag = "CoolGpu::setCool";
    COOL c;
    memcpy(&c, cl, sizeof(COOL));
    c.its = 0;
    if(hCool != nullptr && memcmp(&c, &coolDev, sizeof(COOL)) == 0)
        return;
#ifdef COOLING_COSMO
    if(hCool == nullptr) {
        // The table of the rates stays the same
        const size_t nBytes = cl->nTable*sizeof(RATES_T);
        COOLGPU_CHK(hostMalloc(&hCool, sizeof(COOL), funcTag));
        COOLGPU_CHK(gpuMalloc(&dRates, nBytes, stream, funcTag));
        COOLGPU_CHK(cudaMemcpyAsync(dRates, cl->RT, nBytes,
                                    cudaMemcpyHostToDevice, stream));
        }
    memcpy(&coolDev, &c, sizeof(COOL));
    *hCool = c;
    hCool->RT = dRates;
#else
    const size_t nPlane = cl->bMetal ?
        (size_t)cl->nnHMetalTable*cl->nTMetalTable : 0;
    const size_t nRow = cl->bMetal ? cl->nnHMetalTable : 0;
    const size_t nPlanes = cl->bMetal ? cl->nzMetalTable : 0;
    // Pointers of the 2 x 2 planes: planes [nzMetalTable] and rows [2][nnH]
    // of the cooling and the heating table, then the data
    const size_t nPtr = 2*(nPlanes + 2*nRow);
    const size_t nBytes = nPtr*sizeof(void *) + 4*nPlane*sizeof(float);
    if(hCool == nullptr) {
        COOLGPU_CHK(hostMalloc(&hCool, sizeof(COOL), funcTag));
        if(cl->bMetal) {
            COOLGPU_CHK(hostMalloc(&hTables, nBytes, funcTag));
            COOLGPU_CHK(gpuMalloc(&dTables, nBytes, stream, funcTag));
            }
        }
    memcpy(&coolDev, &c, sizeof(COOL));
    *hCool = c;
    if(cl->bMetal) {
        // As in clRateMetalTable()
        double z = cl->z <= cl->MetalzMin ? cl->MetalzMin + 1e-5 : cl->z;
        if(cl->z > cl->MetalzMax || !cl->bUV) z = cl->MetalzMax;
        int iz = cl->nzMetalTable - 1 - (z - cl->MetalzMin)*cl->rDeltaz;
        iz = std::max(0, std::min(iz, cl->nzMetalTable - 2));
        void **hPtr = (void **)hTables, **dPtr = (void **)dTables;
        float *hData = (float *)(hPtr + nPtr), *dData = (float *)(dPtr + nPtr);
        float ***tables[2] = {cl->MetalCoolln, cl->MetalHeatln};
        if(iz != izDev) {
            for(int t = 0; t < 2; t++) {
                const size_t iPlanes = t*(nPlanes + 2*nRow);
                for(size_t i = 0; i < nPlanes; i++)
                    hPtr[iPlanes + i] = nullptr;
                for(int k = 0; k < 2; k++) {
                    const size_t iRows = iPlanes + nPlanes + k*nRow;
                    hPtr[iPlanes + iz + k] = dPtr + iRows;
                    for(size_t j = 0; j < nRow; j++) {
                        const size_t iData = (2*t + k)*nPlane + j*cl->nTMetalTable;
                        hPtr[iRows + j] = dData + iData;
                        memcpy(hData + iData, tables[t][iz + k][j],
                               cl->nTMetalTable*sizeof(float));
                        }
                    }
                }
            COOLGPU_CHK(cudaMemcpyAsync(dTables, hTables, nBytes,
                                        cudaMemcpyHostToDevice, stream));
            izDev = iz;
            }
        hCool->MetalCoolln = (float ***)dPtr;
        hCool->MetalHeatln = (float ***)(dPtr + nPlanes + 2*nRow);
        }
#endif
    COOLGPU_CHK(cudaMemcpyToSymbolAsync(coolConst, hCool, sizeof(COOL), 0,
                                        cudaMemcpyHostToDevice, stream));
    // The other batches run in other streams
    COOLGPU_CHK(cudaStreamSynchronize(stream));
}

void CoolGpu::launch(bool bIdle, const COOL *cl, const STIFF *stiff, int iPe,
                     const CkCallback &cb)
{
    static const int nThreads = []() {
        int iDev;
        cudaDeviceProp prop;
        COOLGPU_CHK(cudaGetDevice(&iDev));
        COOLGPU_CHK(cudaGetDeviceProperties(&prop, iDev));
        return prop.multiProcessorCount*COOLGPU_THREADS_SM;
        }();
    std::lock_guard<std::mutex> guard(lock);
    for(int i = 0; i < nBatch; i++) {
        Batch &b = batches[i];
        if(b.state != FILLING || b.nFilled < b.n)
            continue;
        if(b.n < nPerBatch
           && (nRunning > 0 || !(bIdle || b.n >= COOLGPU_MIN_LAUNCH)))
            continue;
        setCool(cl, b.stream);
        COOLGPU_CHK(cudaMemsetAsync(b.next, 0, sizeof(int), b.stream));
        const int nBlock = (std::min(nThreads, b.n) + COOLGPU_BLOCK - 1)/COOLGPU_BLOCK;
        coolGpuKernel<<<nBlock, COOLGPU_BLOCK, 0, b.stream>>>(b.parts, b.n, b.next,
                                                              *stiff);
        COOLGPU_CHK(cudaGetLastError());
        b.state = RUNNING;
        b.iPeLaunch = iPe;
        if(i == iFilling)
            iFilling = -1;
        nRunning++;
        hapiAddCallback(b.stream, cb);
        }
}

int CoolGpu::completed(int iPe, std::vector<int> &pes)
{
    std::lock_guard<std::mutex> guard(lock);
    for(int i = 0; i < nBatch; i++) {
        Batch &b = batches[i];
        if(b.state != RUNNING || b.iPeLaunch != iPe)
            continue;
        const cudaError_t err = cudaStreamQuery(b.stream);
        if(err == cudaErrorNotReady)
            continue;
        COOLGPU_CHK(err);
        nRunning--;
        pes.clear();
        for(auto &piece : b.pieces)
            pes.push_back(piece.first);
        std::sort(pes.begin(), pes.end());
        pes.erase(std::unique(pes.begin(), pes.end()), pes.end());
        b.nPes = pes.size();
        b.state = FINISHING;
        return i;
        }
    return -1;
}

void CoolGpu::finish(int iBatch, int iPe)
{
    Batch &b = batches[iBatch];
    for(auto &piece : b.pieces)
        if(piece.first == iPe)
            piece.second();
    std::lock_guard<std::mutex> guard(lock);
    if(--b.nPes == 0)
        b.state = FREE;
}
