#ifndef COOLGPU_H
#define COOLGPU_H

/// @file CoolGPU.h
/// GPU cooling (--enable-gpucooling, CUDACOOL): the cooling integration of
/// the gas of a process in batches on its GPU.  The host sets each particle
/// up and finishes it (TreePiece::updateuDotParticles(), CoolingMgr); the
/// device code is the cooling module's own, driven by cooling_gpu.h.

#ifdef CUDACOOL

#include <cuda_runtime.h>
#include <functional>
#include <mutex>
#include <utility>
#include <vector>
#include "cooling.h"

/// One particle's cooling: the arguments of CoolIntegrateEnergyCode().  The
/// GPU replaces cp and E by the results.  A particle that needs too many
/// steps for it stays as it was, with the sign of rho flipped, for the host.
struct CoolGpuPart {
    COOLPARTICLE cp;
    double E;
    double ExternalHeating;
    double rho;
    double ZMetal;
    double dt;
#ifdef COOLING_MOLECULARH
    double columnL;
#endif
};

/// @brief The GPU cooling of a process (DataManager): a few batches of fixed
/// size that all its PEs fill.  They are in pinned host memory and the GPU
/// works on them there, so the device holds no particles.
class CoolGpu {
 public:
    static const int nBatch = 8;            ///< batches, allocated when needed
    static const int nPerBatch = 65536;     ///< particles per batch
    /// Room for the particles of a piece in a batch
    struct Slots {
        int iBatch;                         ///< < 0: no room, all are busy
        CoolGpuPart *parts;
        int n;
    };
    /// Room for up to nWant particles, to be set up by the caller
    Slots reserve(int nWant);
    /// The slots s are set up; done finishes them, on the PE iPe
    void filled(const Slots &s, int iPe, std::function<void()> &&done);
    /// @brief Launches the batches that are ready: the full ones, and the
    /// one being filled when the GPU is free and bIdle or it has enough
    /// particles.
    /// @param cb called on this PE iPe when one is done: then completed()
    void launch(bool bIdle, const COOL *cl, const STIFF *stiff, int iPe,
                const CkCallback &cb);
    /// A batch that this PE has launched and that is done, or -1; the PEs
    /// that call finish() for it in pes
    int completed(int iPe, std::vector<int> &pes);
    /// This PE's pieces in the batch
    void finish(int iBatch, int iPe);
 private:
    enum State { FREE, FILLING, RUNNING, FINISHING };
    struct Batch {
        State state = FREE;
        CoolGpuPart *parts = nullptr;       ///< pinned
        int *next = nullptr;                ///< device: the next particle to take
        cudaStream_t stream;
        int n = 0, nFilled = 0;             ///< particles with a slot, set up
        int iPeLaunch;
        int nPes;                           ///< PEs that still have to finish
        std::vector<std::pair<int, std::function<void()>>> pieces;
    };
    void setCool(const COOL *cl, cudaStream_t stream);
    Batch batches[nBatch];
    int iFilling = -1;                      ///< the batch with room
    int nRunning = 0;
    std::mutex lock;
    COOL coolDev;                           ///< the cooling on the device
    COOL *hCool = nullptr;                  ///< pinned
#ifdef COOLING_COSMO
    RATES_T *dRates = nullptr;              ///< its table of the rates
#else
    int izDev = -1;                         ///< first redshift of its metal tables
    float *hTables = nullptr;
    float *dTables = nullptr;
#endif
};

#endif
#endif
