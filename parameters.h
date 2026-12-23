#ifndef PARAMETERS_HINCLUDED
#define PARAMETERS_HINCLUDED

#include "cosmo.h"
#include "cooling.h"
#include "starform.h"
#include "feedback.h"
#include "sinks.h"
#include "collision.h"

#include "externalForce.h"
#ifdef OUTURBDRIVER
#include "outurb.h"
#endif

/** @brief Hold parameters of the run.
 */
typedef struct parameters {
    /*
    ** Parameters for ParallelGravity.
    */
    int bDoDensity;
    int bDoGravity;
    double dSoft;
    int bPhysicalSoft;		/* Use physical softening in comoving coords */
    int bSoftMaxMul;		/* dSoftMax is a multiplier, not an
				   absolute limit */
    double dSoftMax;
    int nSteps;
    int iStartStep;
    int iWallRunTime;
    double dDelta;
    int bEpsAccStep;
    int bEpsAccH;		/* gas acceleration step from h alone */
    int bGravStep;
    int bKepStep;
    double dEta;
    int nTruncateRung;
    int bSingleStep;            /* All particles use the smallest timestep */
    int iMaxRung;
#ifdef CUDA
    int nGpuMinParts;
#ifdef CUDACOOL
    int nGpuGasMinParts;
#endif
    int bGpuMemLogger;
    int bCpuMemLogger;
    double dHostPoolTargetCapacityGB;
    int nHostPoolMinCapacityPerBucketMB;
    int bHostPoolDebug;
#endif
    int bCannonical;
    int bKDK;
    int bDtAdjust;
    int bDtLimitInit;		/* rung limiter between neighbours at the start */
    int bPeriodic;
    int nReplicas;
    double fPeriod;
    Vector3D<double> vPeriod;
    int bEwald;
    double dEwCut;
    double dEwhCut;
    double dTheta;
    double dTheta2;
    double dSoftQuadFrac;
    double daSwitchTheta;
    int iOrder;
    int bConcurrentSph;
    double dFracNoDomainDecomp;
    double dFracNoTPReplication;
    int bNodeShuffle;
#ifdef PUSH_GRAVITY
    double dPushPerProcess;	/* not in checkpoints: set on restart */
    double dPushActives;	/* not in checkpoints: set on restart */
#endif
    int bCoolCkLoop;		/* not in checkpoints: set on restart */
    int bFuseSubsteps;		/* not in checkpoints: set on restart */
    int nMaxStaleKeys;		/* not in checkpoints: set on restart */
    int bFBCkLoop;		/* not in checkpoints: set on restart */
    int bShareSmoothWalk;	/* not in checkpoints: set on restart */
    int bCompactSph;		/* not in checkpoints: set on restart */
    int nBallQueryMax;		/* not in checkpoints: set on restart */
    CSM csm;			/* cosmo parameters */
    double dRedTo;
    double dGlassDamper;
#ifdef ISOR
    double dDiskHr;  /* ISOR EOS: cs = dDiskHr (R_cyl + 0.001)^-dDiskq */
    double dDiskq;
#endif
    /*
     * GrowMass parameters
     */
    int bDynGrowMass;
    int nGrowMass;
    double dGrowDeltaM;
    double dGrowStartT;
    double dGrowEndT;
    /*
     * Gas parameters
     * Units: set by dMsolUnit and dKpcUnit
     */
    int bDoGas;
    int bGeometric;
    int bBulkViscosity;
    int bGasAdiabatic;
    int bGasIsothermal;
    int bGasCooling;
    int nSmooth;
    int nSmoothMin;
    int nSmoothMax;
    int nInitCorrIter;
    double facQ;
    double dFacQf;
    double dFacQuplim;
    COOLPARAM CoolParam;
    double dMaxEnergy;
    double dhMinOverSoft;
    double dResolveJeans;
    double dMsolUnit;
    double dKpcUnit;
    double ddHonHLimit;
    double dGasConst;
    double dConstAlpha;
    double dConstBeta;
    double dConstAlphaMax;
#ifdef CORRPARTITION_AV
    int bVariableAlpha;   /* the AV and resistivity switch */
    double dAlphaMin;     /* AV alpha where the switch is off */
    double dQRateMin;     /* switch ramp in the rate of change of the partition */
    double dQRateMax;
    double dTauAlpha;     /* switch decay time h/(dTauAlpha vSig) */
    double dMagDiffLinMin;/* linear resistivity where the switch is off */
#endif
#ifdef PHYSVISC
    double dPhysViscEta;  /* physical shear viscosity (alpha with PHYSALPHA) */
    double dPhysViscXi;   /* physical bulk viscosity */
#endif
    double dMagDiffLin;
    int bMHDFluxCorrect;  /* periodic boxes: restore the net flux sum V B to its target after each global step */
    int iMHDFluxCorrectWeight; /* the correction dB_a = lambda w_a: w = |B_a| (0) or 1 (1, uniform) */
    double dMagDiffTurb;
    double dMagDiffShock;
    int iMagDiffSpeed;
    double dMHDPsidecFac;
    double dMHDCleanFac;
    int bDivBClean;
    double dDivBCleanTarget;
    int nDivBCleanIterMax;
    int iDivBCleanInterval;
    double dDivBCleanOverMax;
    int iDivBCleanCrit;
    double dDivBCleanCourant;
    double dDivBCleanSigma;
    double dDivBCleanLoadMax;
    int iDivBCleanSolver;
    double dDivBCleanChebKappa;
    double dDivBCleanChebBound;
    int bDivBCleanSaveNbr;
    double dConstGamma;
    double dMeanMolWeight;
    double dErgPerGmUnit;
    double dGmPerCcUnit;
    double dSecUnit;
    double dComovingGmPerCcUnit;
    double dThermalDiffusionCoeff;
    double dMetalDiffusionCoeff;
    int bConstantDiffusion;
    int bSphStep;
    int bFastGas;
    double dFracFastGas;
    int nMarkGatherMax;
    int iPressureGather;
    double dFracPressureGather;
    double dEtaCourant;
    double dEtaStiff;           ///< ISPH stiffness step: dt <= dEtaStiff/omega
    double dEtaDiffusion;
    double dEtauDot;
    int bStarForm;
    Stfm *stfm;
    int bFeedback;
    Fdbk *feedback;
    double dThermalCondCoeff;
    double dThermalCondSatCoeff;
    double dThermalCond2Coeff;
    double dThermalCond2SatCoeff;
    double dThermalCondCoeffCode;
    double dThermalCond2CoeffCode;
    double dEvapMinTemp;
#ifdef SUPERBUBBLE
    int bThermalCondLinearCodeUnits;
#endif
#ifdef HYPCOND
    double dThermalCondTau;
#endif
    double dEvapCoeff;
    double dEvapCoeffCode;
    int iRandomSeed;            /* Seed for random numbers */
    int bDoExternalForce;
    int bDoExternalGravity;
    ExternalForce externalForce;
#ifdef OUTURBDRIVER
    OUTurbParam outurb;
#endif
#ifdef COLLISION
    int bCollision;
    Collision collision;
#endif
    
    Sinks sinks;

    //SIDM
    int iSIDMSelect;
    double dSIDMSigma;
    double dSIDMVariable;
    
#ifdef FDM
    // Fuzzy dark matter quantum pressure (FDM.cpp)
    int bFDM;
    double dFDMMass_eV;     ///< boson mass in eV
    double dEtaFDM;         ///< timestep dt = dEtaFDM a^2 h^2 m/hbar
    int nSmoothFDM;         ///< FDM neighbour number, separate from the gas nSmooth (0 on input = nSmooth)
    double dFDMFacQf;       ///< gradient volume weight, as dFacQf
    int iFDMHMode;          ///< h: 0 KNN, 1 rho h^3 Newton, 2 Newton + Omega (gravity zeta with bFDMSoftH)
    int bFDMSoftH;          ///< dark softening = h, set after the density pass, before gravity (iFDMHMode >= 1)
    int bFDMDiss;           ///< Hopkins-type pair dissipation on the reconstructed velocity jump; energy into fdmE, which acts as the pressure (2/3) rho e
    double dFDMDissAlpha;   ///< bFDMDiss strength: face pressure alpha rho_bar c |w|/2
    double dFDMDissCap;     ///< bFDMDiss cap: face pressure <= dFDMDissCap x the quantum stress along the pair
    double dFDMHbarOverM;   ///< hbar/m in code units (derived)
#endif
    //
    // Output parameters
    //
    int bStandard;
    int bDoublePos;
    int bDoubleVel;
    int bOverwrite;
    int bParaRead;
    int bParaWrite;
    int nIOProcessor;
    char achInFile[256];
    char achOutName[256];
    int bStaticTest;
    int bBenchmark;
    int iBinaryOut;
    int iOutInterval;
    int iCheckInterval;
    int iLogInterval;
    int iOrbitOutInterval;
    int bDoIOrderOutput;
    int bDoSoftOutput;
    int bDohOutput;
    int bDoCSound;
    int bDoStellarLW;
    int cacheLineDepth;
    double dExtraStore;
    double dMaxBalance;
    double dFracLoadBalance;
    double dDumpFrameStep;
    double dDumpFrameTime;
    int iDirector;
    int bLiveViz;
    int bUseCkLoopPar;
    int iVerbosity;
    } Parameters;

inline void operator|(PUP::er &p, Parameters &param) {
    p|param.bDoDensity;
    p|param.bDoGravity;
    p|param.dSoft;
    p|param.bPhysicalSoft;
    p|param.bSoftMaxMul;
    p|param.dSoftMax;
    p|param.nSteps;
    p|param.iStartStep;
    p|param.iWallRunTime;
    p|param.dDelta;
    p|param.bEpsAccStep;
    p|param.bEpsAccH;
    p|param.bGravStep;
    p|param.bKepStep;
    p|param.dEta;
    p|param.nTruncateRung;
    p|param.bSingleStep;
#ifdef CUDA
    p|param.nGpuMinParts;
#ifdef CUDACOOL
    p|param.nGpuGasMinParts;
#endif
    p|param.bGpuMemLogger;
    p|param.bCpuMemLogger;
    p|param.dHostPoolTargetCapacityGB;
    p|param.nHostPoolMinCapacityPerBucketMB;
    p|param.bHostPoolDebug;
#endif
    p|param.iMaxRung;
    p|param.bCannonical;
    p|param.bKDK;
    p|param.bDtAdjust;
    p|param.bDtLimitInit;
    p|param.bPeriodic;
    p|param.nReplicas;
    p|param.fPeriod;
    p|param.vPeriod;
    p|param.bEwald;
    p|param.dEwCut;
    p|param.dEwhCut;
    p|param.dTheta;
    p|param.dTheta2;
    p|param.dSoftQuadFrac;
    p|param.daSwitchTheta;
    p|param.iOrder;
    p|param.bConcurrentSph;
    p|param.dFracNoDomainDecomp;
    p|param.dFracNoTPReplication;
    p|param.bNodeShuffle;
    if(p.isUnpacking())
 	csmInitialize(&param.csm);
    p|*param.csm;
    p|param.dGlassDamper;
#ifdef ISOR
    p|param.dDiskHr;
    p|param.dDiskq;
#endif
    p|param.dRedTo;
    p|param.bDynGrowMass;
    p|param.nGrowMass;
    p|param.dGrowDeltaM;
    p|param.dGrowStartT;
    p|param.dGrowEndT;
    p|param.bDoGas;
    p|param.bGeometric;
    p|param.bBulkViscosity;
    p|param.bGasAdiabatic;
    p|param.bGasIsothermal;
    p|param.bGasCooling;
    p|param.nSmooth;
    p|param.nSmoothMin;
    p|param.nSmoothMax;
    p|param.nInitCorrIter;
    p|param.facQ;
    p|param.dFacQf;
    p|param.dFacQuplim;
    p((char *)&param.CoolParam, sizeof(param.CoolParam));
    p|param.bFastGas;
    p|param.dFracFastGas;
    p|param.nMarkGatherMax;
    p|param.iPressureGather;
    p|param.dFracPressureGather;
    p|param.dMaxEnergy;
    p|param.dhMinOverSoft;
    p|param.dResolveJeans;
    p|param.dMsolUnit;
    p|param.dKpcUnit;
    p|param.ddHonHLimit;
    p|param.dGasConst;
    p|param.dConstAlpha;
    p|param.dConstBeta;
    p|param.dConstAlphaMax;
#ifdef CORRPARTITION_AV
    p|param.bVariableAlpha;
    p|param.dAlphaMin;
    p|param.dQRateMin;
    p|param.dQRateMax;
    p|param.dTauAlpha;
    p|param.dMagDiffLinMin;
#endif
#ifdef PHYSVISC
    p|param.dPhysViscEta;
    p|param.dPhysViscXi;
#endif
    p|param.dMagDiffLin;
    p|param.bMHDFluxCorrect;
    p|param.iMHDFluxCorrectWeight;
    p|param.dMagDiffTurb;
    p|param.dMagDiffShock;
    p|param.iMagDiffSpeed;
    p|param.dMHDPsidecFac;
    p|param.dMHDCleanFac;
    p|param.bDivBClean;
    p|param.dDivBCleanTarget;
    p|param.nDivBCleanIterMax;
    p|param.iDivBCleanInterval;
    p|param.dDivBCleanOverMax;
    p|param.iDivBCleanCrit;
    p|param.dDivBCleanCourant;
    p|param.dDivBCleanSigma;
    p|param.dDivBCleanLoadMax;
    p|param.iDivBCleanSolver;
    p|param.dDivBCleanChebKappa;
    p|param.dDivBCleanChebBound;
    p|param.bDivBCleanSaveNbr;
    p|param.dConstGamma;
    p|param.dMeanMolWeight;
    p|param.dErgPerGmUnit;
    p|param.dGmPerCcUnit;
    p|param.dSecUnit;
    p|param.dComovingGmPerCcUnit;
    p|param.dThermalDiffusionCoeff;
    p|param.dMetalDiffusionCoeff;
    p|param.bConstantDiffusion;
    p|param.bSphStep;
    p|param.dEtaCourant;
    p|param.dEtaStiff;
    p|param.dEtaDiffusion;
    p|param.dEtauDot;
    p|param.bStarForm;
    if(p.isUnpacking())
 	param.stfm = new Stfm();
    p|*param.stfm;
    p|param.bFeedback;
    if(p.isUnpacking())
        param.feedback = new Fdbk();
    p|*param.feedback;
    p|param.dThermalCondCoeff;
    p|param.dThermalCondSatCoeff;
    p|param.dThermalCond2Coeff;
    p|param.dThermalCond2SatCoeff;
    p|param.dThermalCondCoeffCode;
    p|param.dThermalCond2CoeffCode;
    p|param.dEvapMinTemp;
#ifdef SUPERBUBBLE
    p|param.bThermalCondLinearCodeUnits;
#endif
#ifdef HYPCOND
    p|param.dThermalCondTau;
#endif
    p|param.dEvapCoeff;
    p|param.dEvapCoeffCode;
    p|param.bDoExternalForce;
    p|param.bDoExternalGravity;
    p|param.externalForce;
#ifdef OUTURBDRIVER
    p|param.outurb;
#endif
#ifdef COLLISION
    p|param.bCollision;
    p|param.collision;
#endif
    p|param.iRandomSeed;
    p|param.sinks;
    p|param.dSIDMSigma;
    p|param.iSIDMSelect;
    p|param.dSIDMVariable;
#ifdef FDM
    p|param.bFDM;
    p|param.dFDMMass_eV;
    p|param.dEtaFDM;
    p|param.nSmoothFDM;
    p|param.dFDMFacQf;
    p|param.iFDMHMode;
    p|param.bFDMSoftH;
    p|param.bFDMDiss;
    p|param.dFDMDissAlpha;
    p|param.dFDMDissCap;
    p|param.dFDMHbarOverM;
#endif
    p|param.bStandard;
    p|param.bDoublePos;
    p|param.bDoubleVel;
    p|param.bOverwrite;
    p|param.bParaRead;
    p|param.bParaWrite;
    p|param.nIOProcessor;
    p(param.achInFile, 256);
    p(param.achOutName, 256);
    p|param.bStaticTest;
    p|param.bBenchmark;
    p|param.iBinaryOut;
    p|param.iOutInterval;
    p|param.iCheckInterval;
    p|param.iLogInterval;
    p|param.iOrbitOutInterval;
    p|param.bDoIOrderOutput;
    p|param.bDoSoftOutput;
    p|param.bDohOutput;
    p|param.bDoCSound;
    p|param.bDoStellarLW;
    p|param.cacheLineDepth;
    p|param.dExtraStore;
    p|param.dMaxBalance;
    p|param.dFracLoadBalance;
    p|param.dDumpFrameStep;
    p|param.dDumpFrameTime;
    p|param.iDirector;
    p|param.bLiveViz;
    p|param.bUseCkLoopPar;
    p|param.iVerbosity;
    }

#endif
