#ifndef OUTURB_HINCLUDED
#define OUTURB_HINCLUDED

/*
 * Drive turbulence as in Price & Federrath 2010 with Ornstein-Uhlenbeck
 * variables.  Ported from gasoline's outurb.c (adapted from code originally
 * written by Daniel Price); parameter names and defaults are the same.
 * The OU sequence uses ChaNGa's Rand instead of gasoline's GSL ranlxd1, so
 * generated modes differ; give both codes the same StForcingFile to drive
 * them identically.
 *
 * Main holds the OU sequence and sends the Fourier coefficients of the
 * driving field to the TreePieces, which evaluate it for their gas.
 */

#include <stdint.h>
#include <stdio.h>
#include <vector>
#include <sys/types.h>
#include "rand.h"
#include "pup_stl.h"
#include "param.h"
#include "cosmoType.h"
#include "Vector3D.h"

#define OUTURB_PATH_MAX 512

/// @brief Turbulence driving parameters
class OUTurbParam {
 public:
    double StDecay;      ///< decay time
    double StEnergy;     ///< OU energy-input parameter per mode
    double StDtFreq;     ///< frequency of updates to turb stirring field
    double StKmin;       ///< k range
    double StKmax;
    double StSolWeight;  ///< solenoidal weighting 0-1 (for projection of driver)
    double StAmplFac;    ///< multiplicative acceleration amplitude
    double StScaleHeight; ///< Gaussian fall off for forcing
    double StStartTime;  ///< starting time for OU sequence
    int StSpectForm;
    int StSeed;
    int StCorrectBulkMotion; ///< remove global gas velocity/acceleration mode
    int StCorrectMeanForce; ///< subtract the mass-weighted mean forcing accel
    int StSynchronousDriving; ///< 0=original driving, 1=stored samples (default)
    char StForcingFile[OUTURB_PATH_MAX]; ///< empty: generate; otherwise PHANTOM file
    /// Driving box: dxPeriod as given, also without periodic boundaries
    /// (as in gasoline)
    double dBoxSize;

    void AddParams(PRM prm);
    void pup(PUP::er &p);
    };

inline void OUTurbParam::pup(PUP::er &p) {
    p | StDecay;
    p | StEnergy;
    p | StDtFreq;
    p | StKmin;
    p | StKmax;
    p | StSolWeight;
    p | StAmplFac;
    p | StScaleHeight;
    p | StStartTime;
    p | StSpectForm;
    p | StSeed;
    p | StCorrectBulkMotion;
    p | StCorrectMeanForce;
    p | StSynchronousDriving;
    p(StForcingFile, OUTURB_PATH_MAX);
    p | dBoxSize;
    }

/// Override the parameters a PHANTOM forcing file fixes
void outurbReadFileParams(OUTurbParam &param);

/// @brief The driving field at one OU update: all a TreePiece needs to
/// evaluate the driving acceleration of its gas.
class OUTurbForcing {
 public:
    std::vector<double> vMode;  ///< wave vectors, 3 per mode
    std::vector<double> vAka;   ///< projected coefficients (real part), 3 per mode
    std::vector<double> vAkb;   ///< projected coefficients (imag part), 3 per mode
    std::vector<double> vAmpl;  ///< spectral amplitude per mode
    double dNorm = 0.0;         ///< 2*StAmplFac*StSolWeightNorm
    double dScaleHeight = 1e30; ///< Gaussian fall off for forcing

    Vector3D<double> accel(const Vector3D<cosmoType> &r) const;
    void pup(PUP::er &p) {
        p | vMode;
        p | vAka;
        p | vAkb;
        p | vAmpl;
        p | dNorm;
        p | dScaleHeight;
        }
    };

/// @brief Ornstein-Uhlenbeck driving sequence, held by Main.
class OUTurb {
    double StDecay;
    double StEnergy;
    double StDtFreq;
    double StKmin;
    double StKmax;
    double StSolWeight;
    int StSpectForm;

    /// Ornstein-Uhlenbeck variables, 6 per mode
    std::vector<double> vOUPhases;
    double StOUVar;
    Rand StRng;

    double dTimeOrigin; ///< time of OU update 0
    double dTimeLast;   ///< last force query, including queries between updates
    uint64_t StUpdateIndex;
    FILE *StFile;
    int StFileBigEndian;
    uint32_t StFileSteps;
    uint32_t StFileRecordBytes;

    void initOUSeq();
    void updateOUSeq();
    double grn();
    void calcPhases();
    void fileReadStep(uint64_t step);

 public:
    /// Driving field at the current OU update
    OUTurbForcing forcing;

    /// @param param Driving parameters, with outurbReadFileParams() applied
    /// @param dTime Current time; the sequence is replayed up to it
    /// @param bRestart A restart: the sequence must have a known origin
    OUTurb(const OUTurbParam &param, double dTime, int bRestart);
    ~OUTurb();
    OUTurb(const OUTurb &) = delete;
    OUTurb &operator=(const OUTurb &) = delete;

    /// Advance the sequence to dTime
    void setTime(double dTime);
    double timeOrigin() const { return dTimeOrigin; }
    };

/// Operations of TreePiece::outurbPass()
enum outurbOperation {
    OUTURB_OP_ADD_ACCEL = 0,
    OUTURB_OP_SUBTRACT_MEAN_ACCEL,
    OUTURB_OP_MEASURE_BULK,
    OUTURB_OP_SUBTRACT_BULK,
    OUTURB_OP_STORE_RAW,
    OUTURB_OP_CENTER_STORED,
    OUTURB_OP_ADD_STORED
    };

/// @brief Gas sums of one driving pass, reduced with sum_double
struct OUTurbSums {
    double dMass;
    double dMassAccel[3];
    double dMomentum[3];
    };

#endif
