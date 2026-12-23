/** @file GravityParticle.h
 * Defines the fundamental particle data structures.
 */
#ifndef GRAVITYPARTICLE_H
#define GRAVITYPARTICLE_H

#include <charm.h>              /* for CkAssert */
#include "cooling.h"
#include "cosmoType.h"
#include "SFC.h"
#include <vector>

#if defined(DTADJUST) || defined(SUPERBUBBLE)
#define NEED_DT
#endif

/// @brief Object to bookkeep a Bucket Walk.
class BucketGravityRequest {
public:
		
	int finished;

	BucketGravityRequest(unsigned int bucketSize = 0) : finished(0) {
	}
	
};

/// @brief Information needed to calculate gravity
///
/// This is used in the CacheParticle class since it contains only the
/// information that an external procesor needs to calculate gravity.
///
class ExternalGravityParticle {
 public:

  cosmoType mass;
  cosmoType soft;
  Vector3D<cosmoType> position;

#ifdef __CHARMC__
  void pup(PUP::er &p) {
    p | position;
    p | mass;
    p | soft;
  }
#endif
};

/// @brief Extra data needed for SPH
class extraSPHData 
{
 private:
    // First the fields that the sweeps over all gas read every substep
    // (drift, pressure and sound speed, emergency adjust, bucket boxes), so
    // that those sweeps touch few cache lines of each particle.
    double _uPred;		/* Predicted internal energy */
#ifndef COOLING_NONE
    double _uDot;		/* Rate of change of u, for
				   predicting u */
#endif
#ifdef DTADJUST
    double _dtNew;		/* New timestep from gas pressure */
#endif
    double _fBallMax;		/* Radius for inverse neighbor finding */
    double _c;			/* Speed of Sound */
    double _PoverRho2;		/* Pressure/rho^2 */
    double _vSig;           /* Signal speed */
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
    double _fDivv_PdV; // Density evolution drhodt
#endif
#ifndef COOLING_NONE
    COOLPARTICLE _CoolParticle;	/* Abundances and any other cooling
				   internal variables */
#endif
#ifdef SUPERBUBBLE
    double _uHotDot; /* Hot phase rate of energy change */
    double _uHotPred; /* Hot phase predicted energy */
    double _massHot; /* Hot phase mass*/
    double _fThermalCond; /* Conduction rate */
#endif
    double _fMetals;		/* Metalicity */
#ifndef COLLISION
    Vector3D<cosmoType> _vPred;	/* Predicted velocities for velocity
				   dependent forces */
#endif
#ifdef MHD
    Vector3D<double> _BPred;	/* Predicted magnetic field */
    Vector3D<double> _BDot;	/* Change in magnetic field from induction, AR and cleaning */
    double _BCleanPred;	/* Predicted cleaning field */
    double _BCleanDot;	/* Change in cleaning field */
#ifdef MHD_ENERGYDEBUG
    double _eDebug;	/* debug: energy the divergence cleaning took from this particle */
    double _eDebugRate;	/* debug: psi damping power at the last force evaluation */
#endif
#endif
#ifdef DIFFUSION
    double _fMetalsDot;
    double _fMetalsPred;
    double _fMFracOxygenDot;
    double _fMFracIronDot;
    double _fMFracOxygenPred;
    double _fMFracIronPred;
#endif
    // The rest
    double _u;			/* Internal Energy */
#ifdef SPLITGAS
    int64_t _iSplitOrder;	/* Gas from which this particle split*/
#endif
    double _fMFracOxygen;	/* Oxygen mass fraction  */
    double _fMFracIron;		/* Iron mass fraction  */
    double _fESNrate;		/* SN energy rate  */
    double _fTimeCoolIsOffUntil;/* time cooling is turned back on */
    double _divv;		/* Diverence of the velocity */
    Vector3D<double> _curlv;	/* Curl of the velocity */
    double _mumax;		/* */
    double _PdV;                /*!< Total work done by gas */
    double _uDotPdV;            /*!< Change in energy from compression */
    double _uDotAV;             /*!< Change in Energy from AV */
    double _uDotDiff;           /*!< Change in Energy from diffusion */
#if defined(CULLENALPHA) || defined(CORRPARTITION)
    double _CullenAlpha;        /* Alpha from Cullen & Dehnen 2010 or from Wissing 2025 */
    double _TimeDivV;           /* Time at which dvds was last updated */
#endif
#ifdef CORRPARTITION_AV
    double _QPrev;              /* partition Q of the last pre-force pass as an active */
#endif
#ifdef CULLENALPHA
    double _dvds;
    double _dvdsOnSFull;        ///< dvds for use in the Cullen R calculation
    double _dvds_old;           ///< Save dvds(OnSFull) for R calculation
#endif
#ifdef MHD
    Vector3D<double> _B;	/* Magnetic field */
    Vector3D<double> _curlB;	/* Curl of the magnetic field / Current density */
    double _divB;	/* Divergence of magnetic field */
    double _BClean;	/* Cleaning field for the magnetic field */
    float _divBCleanPhi;  /* static cleaning: factor on the boost, this call (not pupped) */
    float _divBLoad;      /* static cleaning: coupling load received, this call (not pupped) */
#endif
#ifdef ISPH
    Vector3D<double> _IgrD;        /* Linear corretions of gradient - diagonal terms */
    Vector3D<double> _IgrOD;    /* Linear corretions of gradient - off-diagonal terms */
    Vector3D<double> _IgD;    /* Zero moment for normalizing boundary term  */
#endif
#if defined(PHYSVISC) || defined(RECONSTRUCTION)
    Vector3D<double> _dvdxD;        /* Gradient of velocity - diagonal terms */
    Vector3D<double> _dvdxOD;    /* Gradient of velocity - strain tensor terms - off-diagonal terms */
#ifdef RECONSTRUCTION
    Vector3D<double> _dudxD;        /* Gradient of internal energy */
#ifdef MHD
    Vector3D<double> _dBdxD;        /* Gradient of magnetic field - diagonal terms */
    Vector3D<double> _dBdxUOD;        /* Gradient of magnetic field - off-diagonal terms */
    Vector3D<double> _dBdxLOD;        /* Gradient of magnetic field - off-diagonal terms */
#endif
#endif
#endif
#ifdef OUTURBDRIVER
    Vector3D<double> _TurbAcc;    /* Corrected driving sample held over one base step */
#endif
#ifdef SPIN
    Vector3D<double> _Lerr;        /* Angular momentum error */
    Vector3D<double> _LerrPred;    /* Predicted Angular momentum error */
    Vector3D<double> _LerrDot;    /* Change in Angular momentum error */
#endif
#ifdef HYPCOND
    Vector3D<double> _QCond;       /* Conductive heat flux */
    Vector3D<double> _QCondPred;   /* Predicted heat flux */
    Vector3D<double> _QCondTarget; /* Q's -kappa grad u of the last pressure pass */
    double _fTauCond;              /* Relaxation time of the heat flux */
#endif
#ifdef CORRPARTITION
    double _fDensityQ;
    double _fDensityQterm;  ///< partition factor of the running pass, applied after it (not pupped)
    double _fDensity0;           // density snapshot for drift predictor
    double _divr;                  // div r for gradh correction (~3 for uniform)
    double _faceNorm;              // face operator size / uniform gas, N~
    double _fDivvCGradH; /* GradH correction term */
#ifdef CORRPARTITION_ENTROPY_CLEANING
    double _sErr, _sErrPred, _dsErr, _duErrDot, _uErrC;
#endif
#endif
#ifdef CHECKQUALITY
    double _Q0;        /* Partition of unity, sum (m/rho) W (gasoline PreForceTerms) */
    double _E1;        /* sum V dx.(C dx) dW, ideally 3 */
    double _E0;        /* Zeroth order error * h, x+y+z summed as in gasoline */
#endif
    double _dTimeFB;		/* Track feedback time */
#ifdef DIFFUSION
    double _diff;		/* Diffusion coefficient, based on Smagorinski  */
#endif
#ifdef SUPERBUBBLE
    COOLPARTICLE _CoolParticleHot;	
    int _cpHotInit; /* Do we need to initialize the Hot Coolparticle? */
    double _uHot; /* Hot phase energy */
#ifdef DENSITYU
    double _fDensityU; /* Energy-scaled density */
#endif
    double _fPromoteSum; /* Total evaporated mass */
    double _fPromoteSumuPred; /* Total evaporating energy */
    double _fPromoteuPredInit; /* Original energy pre-evaporation */
#endif
    
 public:
    inline double& u() {return _u;}
#ifdef SPLITGAS
    inline int64_t& iSplitOrder() {return _iSplitOrder;}
#endif
    inline double& fMetals() {return _fMetals;}
    inline double& fMFracOxygen() {return _fMFracOxygen;}
    inline double& fMFracIron() {return _fMFracIron;}
    inline double& fESNrate() {return _fESNrate;}
    inline double& fTimeCoolIsOffUntil() {return _fTimeCoolIsOffUntil;}
#ifndef COLLISION
    inline Vector3D<cosmoType>& vPred() {return _vPred;}
#endif
    inline double& uPred() {return _uPred;}
    inline double& divv() {return _divv;}
    inline Vector3D<double>& curlv() {return _curlv;}
    inline double& mumax() {return _mumax;}
    inline double& PdV() {return _PdV;}
    inline double& uDotPdV() {return _uDotPdV;}
    inline double& uDotAV() {return _uDotAV;}
    inline double& uDotDiff() {return _uDotDiff;}
    inline double& c() {return _c;}
    inline double& PoverRho2() {return _PoverRho2;}
    inline double& fBallMax() {return _fBallMax;}
    inline double& vSig() {return _vSig;}
#if defined(CULLENALPHA) || defined(CORRPARTITION)
    inline double CullenAlpha() const {return _CullenAlpha;}
    inline double& CullenAlpha() {return _CullenAlpha;}
    inline double& TimeDivV() {return _TimeDivV;}
#endif
#ifdef CORRPARTITION_AV
    inline double& QPrev() {return _QPrev;}
#endif
#ifdef CULLENALPHA
    inline double& dvds() {return _dvds;}
    inline double& dvdsOnSFull() {return _dvdsOnSFull;}
    inline double& dvds_old() {return _dvds_old;}
#endif
#ifdef MHD
    inline Vector3D<double>& B() {return _B;}
    inline Vector3D<double>& BPred() {return _BPred;}
    inline Vector3D<double>& BDot() {return _BDot;}
    inline Vector3D<double>& curlB() {return _curlB;}
    inline double& divB() {return _divB;}
#ifdef MHD_ENERGYDEBUG
    inline double& eDebug() {return _eDebug;}
    inline double& eDebugRate() {return _eDebugRate;}
#endif
    inline double& BClean() {return _BClean;}
    inline double& BCleanPred() {return _BCleanPred;}
    inline double& BCleanDot() {return _BCleanDot;}
    inline float& divBCleanPhi() {return _divBCleanPhi;}
    inline float& divBLoad() {return _divBLoad;}
#endif
#ifdef ISPH
    inline Vector3D<double>& IgrD() {return _IgrD;}
    inline Vector3D<double>& IgrOD() {return _IgrOD;}
    inline Vector3D<double>& IgD() {return _IgD;}
#endif
#if defined(PHYSVISC) || defined(RECONSTRUCTION)
    inline Vector3D<double>& dvdxD() {return _dvdxD;}
    inline Vector3D<double>& dvdxOD() {return _dvdxOD;}
#ifdef RECONSTRUCTION
    inline Vector3D<double>& dudxD() {return _dudxD;}
#ifdef MHD
    inline Vector3D<double>& dBdxD() {return _dBdxD;}
    inline Vector3D<double>& dBdxUOD() {return _dBdxUOD;}
    inline Vector3D<double>& dBdxLOD() {return _dBdxLOD;}
#endif
#endif
#endif
#ifdef OUTURBDRIVER
    inline Vector3D<double>& TurbAcc() {return _TurbAcc;}
#endif
#ifdef SPIN
    inline Vector3D<double>& Lerr() {return _Lerr;}
    inline Vector3D<double>& LerrPred() {return _LerrPred;}
    inline Vector3D<double>& LerrDot() {return _LerrDot;}
#endif
#ifdef HYPCOND
    inline Vector3D<double>& QCond() {return _QCond;}
    inline Vector3D<double>& QCondPred() {return _QCondPred;}
    inline Vector3D<double>& QCondTarget() {return _QCondTarget;}
    inline double& fTauCond() {return _fTauCond;}
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
    inline double& fDivv_PdV() {return _fDivv_PdV;}
#endif
#ifdef CORRPARTITION
    inline double& fDensityQ() {return _fDensityQ;}
    inline double& fDensityQterm() {return _fDensityQterm;}
    inline double& fDensity0() {return _fDensity0;}
    inline double& divr() {return _divr;}
    inline double& faceNorm() {return _faceNorm;}
    inline double& fDivvCGradH() {return _fDivvCGradH;}
#ifdef CORRPARTITION_ENTROPY_CLEANING
    inline double& sErr() {return _sErr;}
    inline double& sErrPred() {return _sErrPred;}
    inline double& dsErr() {return _dsErr;}
    inline double& duErrDot() {return _duErrDot;}
    inline double& uErrC() {return _uErrC;}
#endif
#endif
#ifdef CHECKQUALITY
    inline double& Q0() {return _Q0;}
    inline double& E1() {return _E1;}
    inline double& E0() {return _E0;}
#endif
#ifdef DTADJUST
    inline double& dtNew() {return _dtNew;}
#endif
    inline double& dTimeFB() {return _dTimeFB;}
#ifndef COOLING_NONE
    inline double& uDot() {return _uDot;}
    inline COOLPARTICLE& CoolParticle() {return _CoolParticle;}
#endif
#ifdef DIFFUSION
    inline double& diff() {return _diff;}
    inline double& fMetalsDot() {return _fMetalsDot;}
    inline double& fMetalsPred() {return _fMetalsPred;}
    inline double& fMFracOxygenDot() {return _fMFracOxygenDot;}
    inline double& fMFracOxygenPred() {return _fMFracOxygenPred;}
    inline double& fMFracIronDot() {return _fMFracIronDot;}
    inline double& fMFracIronPred() {return _fMFracIronPred;}
#endif
#ifdef SUPERBUBBLE
    inline COOLPARTICLE& CoolParticleHot() {return _CoolParticleHot;}
    inline int& cpHotInit() {return _cpHotInit;}
    inline double& uHot() {return _uHot;}
    inline double& uHotPred() {return _uHotPred;}
    inline double& uHotDot() {return _uHotDot;}
    inline double& massHot() {return _massHot;}
#ifdef DENSITYU
    inline double& fDensityU() {return _fDensityU;}
#endif
    inline double& fThermalCond() {return _fThermalCond;}
    inline double& fPromoteSum() {return _fPromoteSum;}
    inline double& fPromoteSumuPred() {return _fPromoteSumuPred;}
    inline double& fPromoteuPredInit() {return _fPromoteuPredInit;}
#endif
#ifdef __CHARMC__
    void pup(PUP::er &p) {
	p | _u;
#ifdef SPLITGAS
	p | _iSplitOrder;
#endif
	p | _fMetals;
	p | _fMFracIron;
	p | _fMFracOxygen;
	p | _fESNrate;
	p | _fTimeCoolIsOffUntil;
#ifndef COLLISION
	p | _vPred;
#endif
	p | _uPred;
	p | _divv;
	p | _curlv;
	p | _mumax;
        p | _PdV;
        p | _uDotPdV;
        p | _uDotAV;
        p | _uDotDiff;
	p |  _c;
	p | _PoverRho2;
	p | _fBallMax;
    	p |  _vSig;
#if defined(CULLENALPHA) || defined(CORRPARTITION)
        p | _CullenAlpha;
        p | _TimeDivV;
 #endif
#ifdef CORRPARTITION_AV
        p | _QPrev;
#endif
#ifdef CULLENALPHA
        p | _dvds;
        p | _dvdsOnSFull;
        p | _dvds_old;
#endif
#ifdef MHD
   	p | _B;
   	p | _BPred;
   	p | _BDot;
    	p | _curlB;
    	p | _divB;
#ifdef MHD_ENERGYDEBUG
    	p | _eDebug;
    	p | _eDebugRate;
#endif
    	p | _BClean;
    	p | _BCleanPred;
    	p | _BCleanDot;
#endif
#ifdef ISPH
        p | _IgrD;
        p | _IgrOD;
	p | _IgD;
#endif
#if defined(PHYSVISC) || defined(RECONSTRUCTION)
        p | _dvdxD;
        p | _dvdxOD;
#ifdef RECONSTRUCTION
        p | _dudxD;
#ifdef MHD
        p | _dBdxD;
        p | _dBdxUOD;
	p | _dBdxLOD;
#endif
#endif
#endif
#ifdef OUTURBDRIVER
        p | _TurbAcc;
#endif
#ifdef SPIN
        p | _Lerr;
        p | _LerrPred;
	p | _LerrDot;
#endif
#ifdef HYPCOND
        p | _QCond;
        p | _QCondPred;
        p | _QCondTarget;
        p | _fTauCond;
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
        p | _fDivv_PdV;
#endif
#ifdef CORRPARTITION
        p | _fDensityQ;
        p | _fDensity0;
        p | _divr;
	p | _fDivvCGradH;
        p | _faceNorm;
#ifdef CORRPARTITION_ENTROPY_CLEANING
        p | _sErr; p | _sErrPred; p | _dsErr;
        p | _duErrDot; p | _uErrC;
#endif
#endif
#ifdef CHECKQUALITY
	p | _Q0;
    p | _E1;
    p | _E0;
#endif
#ifdef DTADJUST
        p | _dtNew;
#endif
	p | _dTimeFB;
#ifndef COOLING_NONE
	p | _uDot;
	p((char *) &_CoolParticle, sizeof(_CoolParticle)); /* PUPs as bytes */
#endif
#ifdef DIFFUSION
	p| _diff;
	p| _fMetalsDot;
	p| _fMetalsPred;
	p| _fMFracOxygenDot;
	p| _fMFracOxygenPred;
	p| _fMFracIronDot;
	p| _fMFracIronPred;
#endif
#ifdef SUPERBUBBLE
	p((char *) &_CoolParticleHot, sizeof(_CoolParticleHot)); /* PUPs as bytes */
   	p| _cpHotInit;
    	p| _uHot;
    	p| _uHotDot;
    	p| _uHotPred;
    	p| _massHot;
#ifdef DENSITYU
    	p| _fDensityU;
#endif
    	p| _fThermalCond;
    	p| _fPromoteSum;
    	p| _fPromoteSumuPred;
    	p| _fPromoteuPredInit;
#endif
	}
#endif
    };

/// @brief Extra data needed for Stars
class extraStarData 
{
 private:
    double _fMetals;		/* Metalicity */
    double _fTimeForm;		/* Formation time */
    double _fMassForm;		/* Formation mass */
    double _fESNrate;		/* SN energy rate  */
    double _fNSN;               /* number of SN exploding */
    double _fMSN;               /* mass of feedback ejecta */
    double _fMFracOxygen;	/* Oxygen mass fraction  */
    double _fMFracIron;		/* Iron mass fraction  */
    double _fSNMetals;          /* Ejected metals from feedback */
    double _fMOxygenOut;        /* Ejected oxygen */
    double _fMIronOut;          /* Ejected iron */
    int64_t _iGasOrder;		/* Gas from which this star formed */
#ifdef STOCH12
    double _rgfHMStars[12];     /* High mass stars (if using stochastic IMF) */
    double _fLowNorm;       /* Normalization for low-mass imf */
#elif STOCH24
    double _rgfHMStars[24];     /* High mass stars (if using stochastic IMF) */
    double _fLowNorm;       /* Normalization for low-mass imf */
#endif
    int64_t _iEaterOrder;	/* iOrder for merging black holes */
    double _dMDot;		/* Accretion rate of black holes */
    double _dDeltaM;		/* Actual Mass Accreted on black holes */
#ifdef COOLING_MOLECULARH
    double _dStarLymanWerner;	/* Lyman Werner radiation emmited from star particles */
#ifdef SHIELDSF 
    double _fShieldForm; /* Fraction of gas particle unshielded at time of formation*/
#endif
#endif /*COOLING_MOLECULARH*/
 public:
    inline double& fMetals() {return _fMetals;}
    inline double& fTimeForm() {return _fTimeForm;}
    inline double& fMassForm() {return _fMassForm;}
    inline double& fESNrate() {return _fESNrate;}
    inline double& fNSN() {return _fNSN;}
    inline double& fMSN() {return _fMSN;}
    inline double& fMFracOxygen() {return _fMFracOxygen;}
    inline double& fMFracIron() {return _fMFracIron;}
    inline double& fMIronOut() {return _fMIronOut;}
    inline double& fMOxygenOut() {return _fMOxygenOut;}
    inline double& fSNMetals() {return _fSNMetals;}
    inline int64_t& iGasOrder() {return _iGasOrder;}
#ifdef STOCH12
    inline double& rgfHMStars(int i) {
        CkAssert(i<12);
        return _rgfHMStars[i];
    }
    inline double* rgfHMStars() {return _rgfHMStars;}
    inline double& fLowNorm() {return _fLowNorm;}
#elif STOCH24
    inline double& rgfHMStars(int i) {
        CkAssert(i<24);
        return _rgfHMStars[i];
    }
    inline double* rgfHMStars() {return _rgfHMStars;}
    inline double& fLowNorm() {return _fLowNorm;}
#else
    inline double& rgfHMStars(int i) {CkAbort("Call rgfHMStars but stochasticity not built in"); return _fMetals;}
    inline double* rgfHMStars() {CkAbort("Call rgfHMStars but stochasticity not built in"); return NULL;}
    inline double& fLowNorm() {CkAbort("Call fLowNorm but stochasticity not built in"); return _fMetals;}
#endif
    inline int64_t& iEaterOrder() {return _iEaterOrder;}
    inline double& dMDot() {return _dMDot;}
    inline double& dDeltaM() {return _dDeltaM;}
#ifdef COOLING_MOLECULARH
    inline double dStarLymanWerner() const {return _dStarLymanWerner;}
    inline double& dStarLymanWerner() {return _dStarLymanWerner;}
#ifdef SHIELDSF
    inline double& fShieldForm() {return _fShieldForm;}
#endif
#endif /*COOLING_MOLECULARH*/
    void pup(PUP::er &p) {
	p | _fMetals;
	p | _fTimeForm;
	p | _fMassForm;
	p | _fESNrate;
	p | _fNSN;    
	p | _fMSN;    
	p | _fMFracOxygen;
	p | _fMFracIron;
	p | _fSNMetals;
	p | _fMOxygenOut;
	p | _fMIronOut;
	p | _iGasOrder;
#ifdef STOCH12
    p | _fLowNorm;
    PUParray(p,_rgfHMStars,12);
#elif STOCH24
    p | _fLowNorm;
    PUParray(p,_rgfHMStars,24);
#endif
	p | _iEaterOrder;
	p | _dMDot;
	p | _dDeltaM;
#ifdef COOLING_MOLECULARH
	p | _dStarLymanWerner;
#ifdef SHIELDSF
	p | _fShieldForm;
#endif
#endif /*COOLINg_MOLECULARH*/
	}
    };

class GravityParticle;
int TYPETest(const GravityParticle *a, unsigned int b);

class ExternalSmoothParticle;

/// @brief Fundamental type for a particle
///
/// This class contains everything that a "dark matter" particle needs.
/// Other classes of particles require this plus an "extra data" class.

class GravityParticle : public ExternalGravityParticle {
#ifdef COLLISION
private:
	// Necessary for gas drag forces on solid bodies
	Vector3D<cosmoType> _vPred;
#endif

public:
        Vector3D<cosmoType> velocity;
        // Next to position and velocity: the fields that the sweeps over all
        // particles every substep read (drift, bucket boxes, emergency adjust,
        // gas pressure), so that they touch few cache lines of each particle.
        int rung;  ///< the current rung (greater means faster)
        unsigned int iType;	///< Bitmask to hold particle type information
	void *extraData;	/* SPH or Star particle data */
        cosmoType fBall;           ///< Neighbor search radius for smoothing
        cosmoType fDensity;
#ifdef NEED_DT
        cosmoType dt;
#endif
	Vector3D<cosmoType> treeAcceleration;
#ifdef COLLISION
	cosmoType dtCol;
	int64_t iOrderCol;
	Vector3D<cosmoType> w;
	cosmoType dtKep;
	// For consistency with non-collision version
	inline Vector3D<cosmoType>& vPred() {return _vPred;}
#endif
	cosmoType potential;
        cosmoType dtGrav;       ///< timestep from gravity; N.B., this
                                ///  is actually stored as (1/time^2)
                                ///  since the gravity calculation
                                ///  naturally gives us (G M/R^3).
#ifdef SIDMINTERACT
        int iNSIDMInteractions; // SIDM number of interactions
#endif
#ifdef FDM
        // Fuzzy dark matter quantum pressure (FDM.cpp), comoving units:
        Vector3D<double> fdmGrad; ///< grad ln rho
        double fdmQ;              ///< quantum potential Q
#ifdef FDM_DEBUG
        Vector3D<double> fdmAcc;  ///< FDM acceleration (-grad Q + dissipation, before the kick's a factors), only for .aqp
#endif
        double fdmOmega;          ///< 1 + (h/3rho) d rho/dh with grad-h (iFDMHMode 2), else 1
        double fdmE;              ///< bFDMDiss: dissipated energy per mass e (physical, as gas u)
        double fdmEDot;           ///< de/dt
        Vector3D<double> fdmDvD;  ///< bFDMDiss: velocity strain, diagonal
        Vector3D<double> fdmDvOD; ///< velocity strain, off-diagonal (xy,yz,xz)
        double fdmZeta;           ///< bFDMSoftH + iFDMHMode 2: psi = (dW/d eps)/m, then zeta = psi h/(3 rho Omega)
#endif
#ifdef CHANGESOFT
	cosmoType fSoft0;
#endif
        cosmoType interMass;

        SFC::Key key;
        int64_t iOrder;	///< Input order of particles; unique particle ID

#if COSMO_STATS > 1
	double intcellmass;
	double intpartmass;
	double extcellmass;
	double extpartmass;
#endif

        GravityParticle(SFC::Key k) : ExternalGravityParticle() {
            key = k;
            }
        GravityParticle() : ExternalGravityParticle() {
            }

	/// @brief Used to sort the particles into tree order.
	inline bool operator<(const GravityParticle& p) const {
		return key < p.key;
	}

#ifdef __CHARMC__
	void pup(PUP::er &p) {
          ExternalGravityParticle::pup(p);
          p | key;
          p | velocity;
          p | treeAcceleration;
#ifdef COLLISION
          p | dtCol;
          p | iOrderCol;
          p | _vPred;
          p | dtKep;
          p | w;
#endif
          p | potential;
          p | dtGrav;
          p | fDensity;
          p | fBall;
          p | iOrder;
          p | rung;
          p | iType;
#ifdef SIDMINTERACT
          p | iNSIDMInteractions; // SIDM
#endif
#ifdef FDM
          p | fdmGrad;
          p | fdmQ;
#ifdef FDM_DEBUG
          p | fdmAcc;
#endif
          p | fdmOmega;
          p | fdmE;
          p | fdmEDot;
          p | fdmDvD;
          p | fdmDvOD;
          p | fdmZeta;
#endif
#ifdef CHANGESOFT
	  p | fSoft0;
#endif
#ifdef NEED_DT
	  p | dt;
#endif
        }
#endif

// Debugging macros for the extra data fields.
// To enable, define GP_DEBUG_EXTRAS

#define GP_DEBUG_EXTRAS

#ifdef GP_DEBUG_EXTRAS
/// Debugging macro to be sure you are accessing gas properties from a
/// gas particle.
#define IMAGAS CkAssert(isGas())
/// Debugging macro to be sure you are accessing star properties from a
/// star particle.
#define IMASTAR CkAssert(isStar())
#else
#define IMAGAS
#define IMASTAR
#endif

	// Access SPH quantities
	/// @brief Get quantities needed for SPH smooths.
	ExternalSmoothParticle getExternalSmoothParticle();
	inline double& u() { IMAGAS; return (((extraSPHData*)extraData)->u());}
#ifdef SPLITGAS
	inline int64_t& iSplitOrder() { IMAGAS; return (((extraSPHData*)extraData)->iSplitOrder());}
#endif
	inline double& fMetals() { IMAGAS; return (((extraSPHData*)extraData)->fMetals());}
	inline double& fMFracOxygen() {IMAGAS; return (((extraSPHData*)extraData)->fMFracOxygen());}
	inline double& fMFracIron() {IMAGAS; return (((extraSPHData*)extraData)->fMFracIron());}
	inline double& fESNrate() {IMAGAS; return (((extraSPHData*)extraData)->fESNrate());}
	inline double& fTimeCoolIsOffUntil() {IMAGAS; return (((extraSPHData*)extraData)->fTimeCoolIsOffUntil());}
#ifndef COLLISION
	inline Vector3D<cosmoType>& vPred() { IMAGAS; return (((extraSPHData*)extraData)->vPred());}
#endif
	inline double& uPred() {IMAGAS;  return (((extraSPHData*)extraData)->uPred());}
	inline double& divv() { IMAGAS; return (((extraSPHData*)extraData)->divv());}
	inline Vector3D<double>& curlv() { IMAGAS; return (((extraSPHData*)extraData)->curlv());}
	inline double& mumax() { IMAGAS; return (((extraSPHData*)extraData)->mumax());}
        inline double& PdV() { IMAGAS; return (((extraSPHData*)extraData)->PdV());}
        inline double& uDotPdV() { IMAGAS; return (((extraSPHData*)extraData)->uDotPdV());}
        inline double& uDotAV() { IMAGAS; return (((extraSPHData*)extraData)->uDotAV());}
        inline double& uDotDiff() { IMAGAS; return (((extraSPHData*)extraData)->uDotDiff());}
	inline double& c() { IMAGAS; return (((extraSPHData*)extraData)->c());}
	inline double& PoverRho2() { IMAGAS; return (((extraSPHData*)extraData)->PoverRho2());}
	inline double& fBallMax() { IMAGAS; return (((extraSPHData*)extraData)->fBallMax());}
    	inline double& vSig() { IMAGAS; return (((extraSPHData*)extraData)->vSig());}
#if defined(CULLENALPHA) || defined(CORRPARTITION)
        inline double CullenAlpha() const {IMAGAS; return (((extraSPHData*)extraData)->CullenAlpha());}
        inline double& CullenAlpha() {IMAGAS; return (((extraSPHData*)extraData)->CullenAlpha());}
        inline double& TimeDivV() {IMAGAS; return (((extraSPHData*)extraData)->TimeDivV());}
 #endif
#ifdef CORRPARTITION_AV
        inline double& QPrev() {IMAGAS; return (((extraSPHData*)extraData)->QPrev());}
#endif
#ifdef CULLENALPHA
        inline double& dvds() {IMAGAS; return (((extraSPHData*)extraData)->dvds());}
        inline double& dvdsOnSFull() {IMAGAS; return (((extraSPHData*)extraData)->dvdsOnSFull());}
        inline double& dvds_old() {IMAGAS; return (((extraSPHData*)extraData)->dvds_old());}
#endif
#ifdef MHD
   	inline Vector3D<double>& B() { IMAGAS; return (((extraSPHData*)extraData)->B());}
    	inline Vector3D<double>& BPred() { IMAGAS; return (((extraSPHData*)extraData)->BPred());}
    	inline Vector3D<double>& BDot() { IMAGAS; return (((extraSPHData*)extraData)->BDot());}
    	inline Vector3D<double>& curlB() { IMAGAS; return (((extraSPHData*)extraData)->curlB());}
    	inline double& divB() {IMAGAS; return (((extraSPHData*)extraData)->divB());}
#ifdef MHD_ENERGYDEBUG
    	inline double& eDebug() {IMAGAS; return (((extraSPHData*)extraData)->eDebug());}
    	inline double& eDebugRate() {IMAGAS; return (((extraSPHData*)extraData)->eDebugRate());}
#endif
    	inline double& BClean() {IMAGAS; return (((extraSPHData*)extraData)->BClean());}
    	inline double& BCleanPred() {IMAGAS; return (((extraSPHData*)extraData)->BCleanPred());}
    	inline double& BCleanDot() {IMAGAS; return (((extraSPHData*)extraData)->BCleanDot());}
#endif
#ifdef ISPH
#ifdef MHD
	inline float& divBCleanPhi() { IMAGAS; return (((extraSPHData*)extraData)->divBCleanPhi());}
	inline float& divBLoad() { IMAGAS; return (((extraSPHData*)extraData)->divBLoad());}
#endif
	inline Vector3D<double>& IgrD() { IMAGAS; return (((extraSPHData*)extraData)->IgrD());}
        inline Vector3D<double>& IgrOD() { IMAGAS; return (((extraSPHData*)extraData)->IgrOD());}
	inline Vector3D<double>& IgD() { IMAGAS; return (((extraSPHData*)extraData)->IgD());}
#endif
#if defined(PHYSVISC) || defined(RECONSTRUCTION)
        inline Vector3D<double>& dvdxD() { IMAGAS; return (((extraSPHData*)extraData)->dvdxD());}
        inline Vector3D<double>& dvdxOD() { IMAGAS; return (((extraSPHData*)extraData)->dvdxOD());}
#ifdef RECONSTRUCTION
        inline Vector3D<double>& dudxD() { IMAGAS; return (((extraSPHData*)extraData)->dudxD());}
#ifdef MHD
        inline Vector3D<double>& dBdxD() { IMAGAS; return (((extraSPHData*)extraData)->dBdxD());}
        inline Vector3D<double>& dBdxUOD() { IMAGAS; return (((extraSPHData*)extraData)->dBdxUOD());}
	inline Vector3D<double>& dBdxLOD() { IMAGAS; return (((extraSPHData*)extraData)->dBdxLOD());}
#endif
#endif
#endif
#ifdef OUTURBDRIVER
        inline Vector3D<double>& TurbAcc() { IMAGAS; return (((extraSPHData*)extraData)->TurbAcc());}
#endif
#ifdef SPIN
        inline Vector3D<double>& Lerr() { IMAGAS; return (((extraSPHData*)extraData)->Lerr());}
        inline Vector3D<double>& LerrPred() { IMAGAS; return (((extraSPHData*)extraData)->LerrPred());}
        inline Vector3D<double>& LerrDot() { IMAGAS; return (((extraSPHData*)extraData)->LerrDot());}
#endif
#ifdef HYPCOND
        inline Vector3D<double>& QCond() { IMAGAS; return (((extraSPHData*)extraData)->QCond());}
        inline Vector3D<double>& QCondPred() { IMAGAS; return (((extraSPHData*)extraData)->QCondPred());}
        inline Vector3D<double>& QCondTarget() { IMAGAS; return (((extraSPHData*)extraData)->QCondTarget());}
        inline double& fTauCond() { IMAGAS; return (((extraSPHData*)extraData)->fTauCond());}
        /// The part of the conductivity that conducts directly between
        /// pairs, up to rho c h/2 (a: scale factor); Q carries the rest
        inline double fThermalCondDir(double a) {
            return std::min(fThermalCond(), 0.5*fDensity*c()*0.5*fBall/a);
        }
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
        inline double& fDivv_PdV() {IMAGAS; return (((extraSPHData*)extraData)->fDivv_PdV());}
#endif
#ifdef CORRPARTITION
        inline double& fDensityQ() {IMAGAS; return (((extraSPHData*)extraData)->fDensityQ());}
        inline double& fDensityQterm() {IMAGAS; return (((extraSPHData*)extraData)->fDensityQterm());}
        inline double& fDensity0() {IMAGAS; return (((extraSPHData*)extraData)->fDensity0());}
        inline double& divr() {IMAGAS; return (((extraSPHData*)extraData)->divr());}
        inline double& faceNorm() {IMAGAS; return (((extraSPHData*)extraData)->faceNorm());}
	inline double& fDivvCGradH() {IMAGAS; return (((extraSPHData*)extraData)->fDivvCGradH());}
#ifdef CORRPARTITION_ENTROPY_CLEANING
        inline double& sErr() {IMAGAS; return (((extraSPHData*)extraData)->sErr());}
        inline double& sErrPred() {IMAGAS; return (((extraSPHData*)extraData)->sErrPred());}
        inline double& dsErr() {IMAGAS; return (((extraSPHData*)extraData)->dsErr());}
        inline double& duErrDot() {IMAGAS; return (((extraSPHData*)extraData)->duErrDot());}
        inline double& uErrC() {IMAGAS; return (((extraSPHData*)extraData)->uErrC());}
#endif
#endif
#ifdef CHECKQUALITY
        inline double& Q0() {IMAGAS; return (((extraSPHData*)extraData)->Q0());}
        inline double& E1() {IMAGAS; return (((extraSPHData*)extraData)->E1());}
        inline double& E0() {IMAGAS; return (((extraSPHData*)extraData)->E0());}
#endif
#ifdef DTADJUST
	inline double& dtNew() { IMAGAS; return (((extraSPHData*)extraData)->dtNew());}
#endif
	inline double& dTimeFB() { IMAGAS; return (((extraSPHData*)extraData)->dTimeFB());}
#ifndef COOLING_NONE
	inline double& uDot() { IMAGAS; return (((extraSPHData*)extraData)->uDot());}
	inline COOLPARTICLE& CoolParticle() { IMAGAS; return (((extraSPHData*)extraData)->CoolParticle());}
#endif
#ifdef DIFFUSION
	inline double& diff() { IMAGAS; return (((extraSPHData*)extraData)->diff());}
	inline double& fMetalsDot() { IMAGAS; return (((extraSPHData*)extraData)->fMetalsDot());}
	inline double& fMetalsPred() { IMAGAS; return (((extraSPHData*)extraData)->fMetalsPred());}
	inline double& fMFracOxygenDot() { IMAGAS; return (((extraSPHData*)extraData)->fMFracOxygenDot());}
	inline double& fMFracIronDot() { IMAGAS; return (((extraSPHData*)extraData)->fMFracIronDot());}
	inline double& fMFracOxygenPred() { IMAGAS; return (((extraSPHData*)extraData)->fMFracOxygenPred());}
	inline double& fMFracIronPred() { IMAGAS; return (((extraSPHData*)extraData)->fMFracIronPred());}
#endif
#ifdef SUPERBUBBLE
	inline COOLPARTICLE& CoolParticleHot() { IMAGAS; return (((extraSPHData*)extraData)->CoolParticleHot());}
	inline int& cpHotInit() { IMAGAS; return (((extraSPHData*)extraData)->cpHotInit());}
	inline double& uHot() { IMAGAS; return (((extraSPHData*)extraData)->uHot());}
	inline double& uHotPred() { IMAGAS; return (((extraSPHData*)extraData)->uHotPred());}
	inline double& uHotDot() { IMAGAS; return (((extraSPHData*)extraData)->uHotDot());}
	inline double& massHot() { IMAGAS; return (((extraSPHData*)extraData)->massHot());}
#ifdef DENSITYU
	inline double& fDensityU() { IMAGAS; return (((extraSPHData*)extraData)->fDensityU());}
#endif
	inline double& fThermalCond() { IMAGAS; return (((extraSPHData*)extraData)->fThermalCond());}
	inline double& fPromoteSum() { IMAGAS; return (((extraSPHData*)extraData)->fPromoteSum());}
	inline double& fPromoteSumuPred() { IMAGAS; return (((extraSPHData*)extraData)->fPromoteSumuPred());}
	inline double& fPromoteuPredInit() { IMAGAS; return (((extraSPHData*)extraData)->fPromoteuPredInit());}
#endif
	// Access Star Quantities
	// XXX Beware overlaps with SPH; we could fix this by aligning
	// all common variables up at the start of the extraData structure.
	inline double& fStarMetals() { IMASTAR; return (((extraStarData*)extraData)->fMetals());}
	inline double& fStarMFracOxygen() {IMASTAR; return (((extraStarData*)extraData)->fMFracOxygen());}
	inline double& fStarMFracIron() {IMASTAR; return (((extraStarData*)extraData)->fMFracIron());}
	inline double& fTimeForm() { IMASTAR; return (((extraStarData*)extraData)->fTimeForm());}
	inline double& fMassForm() { IMASTAR; return (((extraStarData*)extraData)->fMassForm());}
	inline double& fStarESNrate() {IMASTAR; return (((extraStarData*)extraData)->fESNrate());}
	inline double& fNSN() {IMASTAR; return (((extraStarData*)extraData)->fNSN());}
	inline double& fMSN() {IMASTAR; return (((extraStarData*)extraData)->fMSN());}
	inline double& fMIronOut() {IMASTAR; return (((extraStarData*)extraData)->fMIronOut());}
	inline double& fMOxygenOut() {IMASTAR; return (((extraStarData*)extraData)->fMOxygenOut());}
	inline double& fSNMetals() {IMASTAR; return (((extraStarData*)extraData)->fSNMetals());}
	inline int64_t& iGasOrder() { IMASTAR; return (((extraStarData*)extraData)->iGasOrder());}
    
    /* The following three are not wrapped in a compiler macro because
     * they call a function that is.*/
    inline double& rgfHMStars(int i) { IMASTAR; return (((extraStarData*)extraData)->rgfHMStars(i));}
    inline double* rgfHMStars() { IMASTAR; return (((extraStarData*)extraData)->rgfHMStars());}
    inline double& fLowNorm() {IMASTAR; return (((extraStarData*)extraData)->fLowNorm());}

	inline int64_t& iEaterOrder() { IMASTAR; return (((extraStarData*)extraData)->iEaterOrder());}
	inline double& dDeltaM() { IMASTAR; return (((extraStarData*)extraData)->dDeltaM());}
	inline double& dMDot() { IMASTAR; return (((extraStarData*)extraData)->dMDot());}
#ifdef COOLING_MOLECULARH
        inline double dStarLymanWerner() const { IMASTAR; return (((extraStarData*)extraData)->dStarLymanWerner());}
        inline double& dStarLymanWerner() { IMASTAR; return (((extraStarData*)extraData)->dStarLymanWerner());}
#ifdef SHIELDSF
        inline double& fShieldForm() { IMASTAR; return (((extraStarData*)extraData)->fShieldForm());}
#endif
#endif /*COOLING_MOLECULARH*/

// See above debugging macros
#undef IMAGAS
#undef IMASTAR

/* Particle Type Masks */

#define TYPE_GAS               (1<<0)
#define TYPE_DARK              (1<<1)
#define TYPE_STAR              (1<<2)

#define TYPE_DELETED           (1<<3)

#define TYPE_PHOTOGENIC        (1<<4)
#define TYPE_NbrOfACTIVE       (1<<5)
#define TYPE_SMOOTHACTIVE      (1<<6)

#define TYPE_SINK              (1<<7)
#define TYPE_SINKING           (1<<8)
#define TYPE_NEWSINKING        (1<<9)
#define TYPE_PROMOTED          (1<<10)
#define TYPE_FEEDBACK          (1<<11)
/// TYPE_FEEDBACK gas hotter than dEvapMinTemp: the particles that can
/// promote cold neighbours (TreePiece::markHotFeedback()).
#define TYPE_HOTFEEDBACK       (1<<12)
/// A ball gather found fewer than SmoothParams::nSmoothMinBall neighbours:
/// the particle waits for a kNN pass over its nearest neighbours
/// (Main::ballSmoothMin()).
#define TYPE_SMOOTHSHORT       (1<<13)
/// Gas marked after the pre-force pass, inside an active's ball that its
/// nSmoothMin fallback grew: it still needs its pre-force gradients
/// (Main::markGrownBalls(), CORR_NO_DENSITY_PASS).
#define TYPE_NEWNBR            (1<<14)
#define TYPE_MAXTYPE           (1<<15)

	inline bool isDark() const { return TYPETest(this, TYPE_DARK);}
	inline bool isGas() const { return TYPETest(this, TYPE_GAS);}
	inline bool isStar() const { return TYPETest(this, TYPE_STAR);}

        GravityParticle &operator=(const ExternalGravityParticle &p){
          mass = p.mass;
          soft = p.soft;
          position = p.position;
	  return *this;
        }
};

/// @brief Test for a type flag.
inline int TYPETest(const GravityParticle *a, unsigned int b) {
    return a->iType & b;
    }
/// @brief Set a type flag.
inline int TYPESet(GravityParticle *a, unsigned int b) {
    return a->iType |= b;
    }
/// @brief Set a type flag of a particle that other threads may flag at
/// the same time (other ranks' particles used in place).
inline void TYPESetAtomic(GravityParticle *a, unsigned int b) {
    __atomic_fetch_or(&a->iType, b, __ATOMIC_RELAXED);
    }
/// @brief Unset a type flag.
inline int TYPEReset(GravityParticle *a, unsigned int b) {
    return a->iType &= (~b);
    }
inline int TYPEClear(GravityParticle *a) {
    return a->iType = 0;
    }

/// @brief unmark particle as deleted
inline void unDeleteParticle(GravityParticle *p)
{
    CkAssert(TYPETest(p, TYPE_DELETED)); 

    TYPEReset(p, TYPE_DELETED); 
    }

/// @brief mark particle as deleted
inline void deleteParticle(GravityParticle *p)
{
    TYPESet(p, TYPE_DELETED); 
    }

/// @brief Create star particle from gas particle
/// Note that new memory is allocated for the extradata.
inline GravityParticle StarFromGasParticle(GravityParticle *p) 
{
    GravityParticle starp = *p;
    TYPESet(&starp, TYPE_STAR);
    starp.extraData = new extraStarData;
    starp.fStarMetals() = p->fMetals();
    starp.fStarMFracOxygen() = p->fMFracOxygen();
    starp.fStarMFracIron() = p->fMFracIron();
    return starp;
    }

/// @brief Class for cross processor data needed for smooth operations
class ExternalSmoothParticle {
 public:

  cosmoType mass;
  double fBall;
  double fDensity;
  Vector3D<cosmoType> position;
  Vector3D<double> velocity;
  int64_t iOrder;
  unsigned int iType;	// Bitmask to hold particle type information
  int rung;
#ifdef DTADJUST
  double dt;
  double dtNew;
#endif
#ifdef COLLISION  
  double soft;
  double dtCol;
  int64_t iOrderCol;
#endif
  Vector3D<cosmoType> vPred;
  Vector3D<cosmoType> treeAcceleration;
#ifdef FDM
  Vector3D<double> fdmGrad;
#ifdef FDM_DEBUG
  Vector3D<double> fdmAcc;
#endif
  double fdmEDot;
  Vector3D<double> fdmDvD;
  Vector3D<double> fdmDvOD;
  double fdmZeta;
#endif
  double mumax;
  double PdV;
  double uDotPdV;
  double uDotAV;
  double uDotDiff;
  double c;
  double PoverRho2;
  double fBallMax;
  double vSig;
#if defined(CULLENALPHA) || defined(CORRPARTITION)
  double CullenAlpha;
  double TimeDivV;
 #endif
#ifdef CULLENALPHA
  double dvds;
  double dvds_old;
#endif
#ifdef MHD
  Vector3D<double> B;
  Vector3D<double> BPred;
  Vector3D<double> BDot;
  Vector3D<double> curlB;
  double divB;
  double BClean;
  double BCleanPred;
  double BCleanDot;
#endif
#ifdef ISPH
  Vector3D<double> IgrD;
  Vector3D<double> IgrOD;
  Vector3D<double> IgD;
#endif
#if defined(PHYSVISC) || defined(RECONSTRUCTION)
  Vector3D<double> dvdxD;
  Vector3D<double> dvdxOD;
#ifdef RECONSTRUCTION
  Vector3D<double> dudxD;
#ifdef MHD
  Vector3D<double> dBdxD;
  Vector3D<double> dBdxUOD;
  Vector3D<double> dBdxLOD;
#endif
#endif
#endif
#ifdef SPIN
  Vector3D<double> Lerr;
  Vector3D<double> LerrPred;
  Vector3D<double> LerrDot;
#endif
#ifdef HYPCOND
  Vector3D<double> QCondPred;
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
  double fDivv_PdV;
#endif
#ifdef CORRPARTITION
  double fDensityQ;
  double fDensity0;
  double divr;
  double faceNorm;
  double fDivvCGradH;
#ifdef CORRPARTITION_ENTROPY_CLEANING
  double sErr, sErrPred, dsErr, duErrDot, uErrC;
#endif
#endif
#ifdef CHECKQUALITY
  double Q0;
  double E1;
  double E0;
#endif
  double u;
  double uPred;
  double uDot;
  double fESNrate;
  double fMetals;
  double fMFracOxygen;
  double fMFracIron;
  double fTimeCoolIsOffUntil;
  Vector3D<double> curlv;	/* Curl of the velocity */
#ifdef DIFFUSION
  double diff;
  double fMetalsDot;
  double fMFracOxygenDot;
  double fMFracIronDot;
#endif
#ifdef SUPERBUBBLE
  COOLPARTICLE CoolParticle;	
  double uHot;
  double uHotDot;
  double uHotPred;
  double massHot;
#ifdef DENSITYU
  double fDensityU;
#endif
  double fThermalCond;
  double fPromoteSum;
  double fPromoteSumuPred;
  double fPromoteuPredInit;
#endif
  double fNSN;
  int64_t iEaterOrder;
  double dTimeFB;
  int iBucketOff;               /* Used by the Cache */

  ExternalSmoothParticle() {}

  ExternalSmoothParticle(GravityParticle *p) 
      {
	  mass = p->mass;
	  fBall = p->fBall;
	  fDensity = p->fDensity;
	  position = p->position;
	  velocity = p->velocity;
	  iOrder = p->iOrder;
	  iType = p->iType;
	  rung = p->rung;
	  treeAcceleration = p->treeAcceleration;
#ifdef COLLISION  
      soft = p->soft;
      dtCol = p->dtCol;
      iOrderCol = p->iOrderCol;
#endif
#ifdef FDM
          fdmGrad = p->fdmGrad;
#ifdef FDM_DEBUG
          fdmAcc = p->fdmAcc;
#endif
          fdmEDot = p->fdmEDot;
          fdmDvD = p->fdmDvD;
          fdmDvOD = p->fdmDvOD;
          fdmZeta = p->fdmZeta;
#endif
	  if(TYPETest(p, TYPE_GAS)) {
	      vPred = p->vPred();
	      mumax = p->mumax();
              PdV = p->PdV();
              uDotPdV = p->uDotPdV();
              uDotAV = p->uDotAV();
              uDotDiff = p->uDotDiff();
	      c = p->c();
	      PoverRho2 = p->PoverRho2();
	      fBallMax = p->fBallMax();
	      vSig = p->vSig();
#if defined(CULLENALPHA) || defined(CORRPARTITION)
	      CullenAlpha = p->CullenAlpha();
              TimeDivV = p->TimeDivV();
#endif
#ifdef CULLENALPHA
              dvds = p->dvds();
	      dvds_old = p->dvds_old();
#endif
#ifdef MHD
    B = p->B();
    BPred = p->BPred();
    BClean = p->BClean();
    BCleanPred = p->BCleanPred();
              BDot = p->BDot();
              curlB = p->curlB();
              divB = p->divB();
              BCleanDot = p->BCleanDot();
#endif
#ifdef ISPH
              IgrD = p->IgrD();
              IgrOD = p->IgrOD();
	      IgD = p->IgD();
#endif
#if defined(PHYSVISC) || defined(RECONSTRUCTION)
              dvdxD = p->dvdxD();
              dvdxOD = p->dvdxOD();
#ifdef RECONSTRUCTION
              dudxD = p->dudxD();
#ifdef MHD
              dBdxD = p->dBdxD();
              dBdxUOD = p->dBdxUOD();
	      dBdxLOD = p->dBdxLOD();
#endif
#endif
#endif
#ifdef SPIN
    Lerr = p->Lerr();
    LerrPred = p->LerrPred();
    LerrDot = p->LerrDot();
#endif
#ifdef HYPCOND
    QCondPred = p->QCondPred();
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
              fDivv_PdV = p->fDivv_PdV();
#endif
#ifdef CORRPARTITION
              fDensityQ = p->fDensityQ();
              fDensity0 = p->fDensity0();
              divr = p->divr();
              faceNorm = p->faceNorm();
	      fDivvCGradH = p->fDivvCGradH();
#ifdef CORRPARTITION_ENTROPY_CLEANING
              sErr = p->sErr();
              sErrPred = p->sErrPred();
              dsErr = p->dsErr();
              duErrDot = p->duErrDot();
              uErrC = p->uErrC();
#endif
#endif
#ifdef CHECKQUALITY
              E1 = p->E1();
              Q0 = p->Q0();
              E0 = p->E0();
#endif
	      curlv = p->curlv();
	      u = p->u();
#ifndef COOLING_NONE
	      uDot = p->uDot();
#endif
	      uPred = p->uPred();
	      fMetals = p->fMetals();
	      fESNrate = p->fESNrate();
	      fMFracOxygen = p->fMFracOxygen();
	      fMFracIron = p->fMFracIron();
	      fTimeCoolIsOffUntil = p->fTimeCoolIsOffUntil();
#ifdef DIFFUSION
	      diff = p->diff();
	      fMetalsDot = p->fMetalsDot();
	      fMFracOxygenDot = p->fMFracOxygenDot();
	      fMFracIronDot = p->fMFracIronDot();
#endif	      
#ifdef SUPERBUBBLE
          CoolParticle = p->CoolParticle();
          uHot = p->uHot();
          uHotPred = p->uHotPred();
          uHotDot = p->uHotDot();
          massHot = p->massHot();
#ifdef DENSITYU
          fDensityU = p->fDensityU();
#endif
          fThermalCond = p->fThermalCond();
          fPromoteSum = p->fPromoteSum();
          fPromoteSumuPred = p->fPromoteSumuPred();
          fPromoteuPredInit = p->fPromoteuPredInit();
#endif
#ifdef DTADJUST
          dt = p->dt;
          dtNew = p->dtNew();
#endif
	      dTimeFB = p->dTimeFB();
	      }
	  if(TYPETest(p, TYPE_STAR)) {
	      fNSN = p->fNSN();
	      iEaterOrder = p->iEaterOrder();
	      }
	  }
  
  /// @brief Fill in a full gravity particle from this object.
  inline void getParticle(GravityParticle *tmp) const { 
      tmp->mass = mass;
      tmp->fBall = fBall;
      tmp->fDensity = fDensity;
      tmp->position = position;
      tmp->velocity = velocity;
      tmp->iOrder = iOrder;
      tmp->iType = iType;
      tmp->rung = rung;
      tmp->treeAcceleration = treeAcceleration;
#ifdef COLLISION
      tmp->soft = soft;
      tmp->dtCol = dtCol;
      tmp->iOrderCol = iOrderCol;
#endif
#ifdef FDM
      tmp->fdmGrad = fdmGrad;
#ifdef FDM_DEBUG
      tmp->fdmAcc = fdmAcc;
#endif
      tmp->fdmEDot = fdmEDot;
      tmp->fdmDvD = fdmDvD;
      tmp->fdmDvOD = fdmDvOD;
      tmp->fdmZeta = fdmZeta;
#endif
      if(TYPETest(tmp, TYPE_GAS)) {
	  tmp->vPred() = vPred;
	  tmp->mumax() = mumax;
          tmp->PdV() = PdV;
          tmp->uDotPdV() = uDotPdV;
          tmp->uDotAV() = uDotAV;
          tmp->uDotDiff() = uDotDiff;
	  tmp->c() = c;
	  tmp->PoverRho2() = PoverRho2;
	  tmp->fBallMax() = fBallMax;
      	  tmp->vSig() = vSig;
 #if defined(CULLENALPHA) || defined(CORRPARTITION)
	  tmp->CullenAlpha() = CullenAlpha;
          tmp->TimeDivV() = TimeDivV;
#endif
 #ifdef CULLENALPHA
          tmp->dvds() = dvds;
          tmp->dvds_old() = dvds_old;
#endif
#ifdef MHD
      	  tmp->B() = B;
      	  tmp->BPred() = BPred;
      	  tmp->BDot() = BDot;
      	  tmp->curlB() = curlB;
      	  tmp->divB() = divB;
      	  tmp->BClean() = BClean;
      	  tmp->BCleanPred() = BCleanPred;
      	  tmp->BCleanDot() = BCleanDot;
#endif
#ifdef ISPH
          tmp->IgrD() = IgrD;
          tmp->IgrOD() = IgrOD;
	  tmp->IgD() = IgD;
#endif
#if defined(PHYSVISC) || defined(RECONSTRUCTION)
          tmp->dvdxD() = dvdxD;
          tmp->dvdxOD() = dvdxOD;
#ifdef RECONSTRUCTION
          tmp->dudxD() = dudxD;
#ifdef MHD
          tmp->dBdxD() = dBdxD;
          tmp->dBdxUOD() = dBdxUOD;
	  tmp->dBdxLOD() = dBdxLOD;
#endif
#endif
#endif
#ifdef SPIN
          tmp->Lerr() = Lerr;
          tmp->LerrPred() = LerrPred;
	tmp->LerrDot() = LerrDot;
#endif
#ifdef HYPCOND
          tmp->QCondPred() = QCondPred;
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
          tmp->fDivv_PdV() = fDivv_PdV;
#endif
#ifdef CORRPARTITION
          tmp->fDensityQ() = fDensityQ;
          tmp->fDensity0() = fDensity0;
          tmp->divr() = divr;
          tmp->faceNorm() = faceNorm;
	  tmp->fDivvCGradH() = fDivvCGradH;
#ifdef CORRPARTITION_ENTROPY_CLEANING
          tmp->sErr() = sErr;
          tmp->sErrPred() = sErrPred;
          tmp->dsErr() = dsErr;
          tmp->duErrDot() = duErrDot;
          tmp->uErrC() = uErrC;
#endif
#endif
#ifdef CHECKQUALITY
              tmp->E1() = E1;
              tmp->Q0() = Q0;
              tmp->E0() = E0;
#endif
	  tmp->curlv() = curlv;
	  tmp->u() = u;
#ifndef COOLING_NONE
	  tmp->uDot() = uDot;
#endif
	  tmp->uPred() = uPred;
	  tmp->fMetals() = fMetals;
	  tmp->fESNrate() = fESNrate;
	  tmp->fMFracOxygen() = fMFracOxygen;
	  tmp->fMFracIron() = fMFracIron;
	  tmp->fTimeCoolIsOffUntil() = fTimeCoolIsOffUntil;
#ifdef DIFFUSION
	  tmp->diff() = diff;
	  tmp->fMetalsDot() = fMetalsDot;
	  tmp->fMFracOxygenDot() = fMFracOxygenDot;
	  tmp->fMFracIronDot() = fMFracIronDot;
#endif
#ifdef SUPERBUBBLE
      tmp->CoolParticle() = CoolParticle;
      tmp->uHot() = uHot;
      tmp->uHotPred() = uHotPred;
      tmp->uHotDot() = uHotDot;
      tmp->massHot() = massHot;
#ifdef DENSITYU
      tmp->fDensityU() = fDensityU;
#endif
      tmp->fThermalCond() = fThermalCond;
      tmp->fPromoteSum() = fPromoteSum;
      tmp->fPromoteSumuPred() = fPromoteSumuPred;
      tmp->fPromoteuPredInit() = fPromoteuPredInit;
#endif
#ifdef DTADJUST
      tmp->dt = dt;
      tmp->dtNew() = dtNew;
#endif
	  tmp->dTimeFB() = dTimeFB;
	  }
      if(TYPETest(tmp, TYPE_STAR)) {
	  tmp->fNSN() = fNSN;
	  tmp->iEaterOrder() = iEaterOrder;
	  }
      }
	  
#ifdef __CHARMC__
  void pup(PUP::er &p) {
    p | position;
    p | velocity;
    p | vPred;
    p | mass;
    p | fBall;
    p | fDensity;
    p | iOrder;
    p | iType;
    p | rung;
#ifdef DTADJUST
    p | dt;
    p | dtNew;
#endif
    p | treeAcceleration;
#ifdef FDM
    p | fdmGrad;
#ifdef FDM_DEBUG
    p | fdmAcc;
#endif
    p | fdmEDot;
    p | fdmDvD;
    p | fdmDvOD;
    p | fdmZeta;
#endif
    p | mumax;
    p | PdV;
    p | uDotPdV;
    p | uDotAV;
    p | uDotDiff;
    p | c;
    p | PoverRho2;
    p | fBallMax;
    p | vSig;
 #if defined(CULLENALPHA) || defined(CORRPARTITION)
    p | CullenAlpha;
    p | TimeDivV;
#endif
#ifdef CULLENALPHA
    p | dvds;
    p | dvds_old;
#endif
#ifdef MHD
    p | B;
    p | BPred;
    p | BDot;
    p | curlB;
    p | divB;
    p | BClean;
    p | BCleanPred;
    p | BCleanDot;
#endif
#ifdef ISPH
    p | IgrD;
    p | IgrOD;
    p | IgD;
#endif
#if defined(PHYSVISC) || defined(RECONSTRUCTION)
    p | dvdxD;
    p | dvdxOD;
#ifdef RECONSTRUCTION
    p | dudxD;
#ifdef MHD
    p | dBdxD;
    p | dBdxUOD;
    p | dBdxLOD;
#endif
#endif
#endif
#ifdef SPIN
    p | Lerr;
    p | LerrPred;
    p | LerrDot;
#endif
#ifdef HYPCOND
    p | QCondPred;
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
    p | fDivv_PdV;
#endif
#ifdef CORRPARTITION
    p | fDensityQ;
    p | fDensity0;
    p | fDivvCGradH;
    p | divr;
    p | faceNorm;
#ifdef CORRPARTITION_ENTROPY_CLEANING
    p | sErr; p | sErrPred; p | dsErr;
    p | duErrDot; p | uErrC;
#endif
#endif
#ifdef CHECKQUALITY
    p | Q0;
    p | E1;
    p | E0;
#endif
    p | u;
    p | uPred;
    p | uDot;
    p | curlv;
    p | fMetals;
    p | fESNrate;
    p | fMFracOxygen;
    p | fMFracIron;
    p | fTimeCoolIsOffUntil;
#ifdef DIFFUSION
    p | diff;
    p | fMetalsDot;
    p | fMFracOxygenDot;
    p | fMFracIronDot;
#endif
#ifdef SUPERBUBBLE
	p((char *) &CoolParticle, sizeof(CoolParticle)); /* PUPs as bytes */
    p | uHot;
    p | uHotPred;
    p | uHotDot;
    p | massHot;
#ifdef DENSITYU
    p | fDensityU;
#endif
    p | fThermalCond;
    p | fPromoteSum;
    p | fPromoteSumuPred;
    p | fPromoteuPredInit;
#endif
    p | fNSN;
    p | iEaterOrder;
    p | dTimeFB;
    p | iBucketOff;
#ifdef COLLISION
    p | soft;
    p | dtCol;
    p | iOrderCol;
#endif
  }
#endif
};

inline ExternalSmoothParticle GravityParticle::getExternalSmoothParticle()
{ return ExternalSmoothParticle(this); }

inline int TYPETest(ExternalSmoothParticle *a, unsigned int b) {
    return a->iType & b;
    }

#endif
