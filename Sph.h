/* Classes to describe smooth functions needed for SPH */
#ifndef __SPH_H
#define __SPH_H

#ifdef DIFFUSION

#if defined(FEEDBACKDIFFLIMIT) && !defined(DIFFUSIONHARMONIC)
#define DIFFUSIONHARMONIC
#endif

#endif

/// x^e for the density powers rho^sigma, rho^(1 - sigma), rho^(2 - sigma) of
/// the volume weights (paper eq. 12).  The sigma values in use (0, 0.25, 0.5,
/// 0.75, 1) give exponents that need only sqrt and products; any other
/// exponent falls back to pow().
inline double powFacQ(double x, double e)
{
    if (e == 0.0) return 1.0;
    if (e == 1.0) return x;
    if (e == 2.0) return x*x;
    if (e == 0.5) return sqrt(x);
    if (e == 1.5) return x*sqrt(x);
    if (e == 0.25) return sqrt(sqrt(x));
    if (e == 0.75) return sqrt(x*sqrt(x));
    if (e == 1.25) return x*sqrt(sqrt(x));
    return pow(x, e);
}

#ifdef CORRPARTITION
/// @brief Star formation or feedback changed the mass of gas particle p from
/// mOld to p->mass in place: keep its partition volume m/rho, so its
/// densities scale with the mass.  A particle left with no mass is deleted
/// and keeps its densities.
inline void corrPartitionKeepVolume(GravityParticle *p, double mOld)
{
    if (!(mOld > 0.0) || !(p->mass > 0.0)) return;
    double r = p->mass/mOld;
    p->fDensity *= r;
    p->fDensity0() *= r;
#if defined(SUPERBUBBLE) && defined(DENSITYU)
    p->fDensityU() *= r;
#endif
}

/// Accumulator for CORRPARTITION surface correction. Usage:
///   CorrPartition cpa;                                  // init
///   CorrPartitionLanes<T>::accum(...); addTo(cpa)       // per neighbour
///   cpa.setQterm(p, nSmooth, nSmoothMin, sigma);        // post-loop
/// setQterm() keeps p's factor in p->fDensityQterm(); the pass applies it in
/// postTreeParticle() (applyQterm()), after all walks, so every particle reads
/// its neighbours' start-of-pass fDensityQ whatever the order.
/// Qterm is stored for CORRPARTITION_AVf use after setQterm().
struct CorrPartition {
    double Q0, Q0c, Q1x, Q1y, Q1z, Q0b;
    double Qterm;

    CorrPartition() : Q0(0), Q0c(0), Q1x(0), Q1y(0), Q1z(0), Q0b(0), Qterm(1) {}

    /// The factor is under-relaxed (Q rate 0.25) for every sigma: a full step
    /// can flip a particle between two balls (one without and one with a
    /// dense shell of neighbours) on alternate updates.
    /// sigma is the volume weight of Q0.  At sigma 0 Q0 is the density
    /// estimate over p's density and is used as it is, as in gasoline: no
    /// surface target and no switch to the capped sum Q0c.
    inline void setQterm(GravityParticle *p, int nSmooth, int nSmoothMin,
                         double sigma) {
        if (sigma != 0.0) {
            if (Q0b > 1.0) Q0b = 1.0/Q0b;
            double boundterm = (Q0b > 0.0 ? sqrt((Q1x*Q1x + Q1y*Q1y + Q1z*Q1z)/3.0)/(Q0b*Q0b) : 0.0);
            const double  boundterm0 = 0.015;
            double k_surf = -log(0.6)/(0.3944 - boundterm0);
            double Q_tgt = exp(-(max(0.0, boundterm - boundterm0)*k_surf));
            Q0 = 1.0 - Q_tgt + Q0;
            if (Q0 > 1.0 && Q0 > Q0c && boundterm > boundterm0) Q0 = Q0c;
        }
	//if (Q0 > 1.0 && Q0 > Q0c) Q0=Q0c;
        const double Qrate = 0.25;
        Qterm = pow(Q0, Qrate);
        p->fDensityQterm() = (nSmooth > nSmoothMin || Q0 < 1.0) ? Qterm : 1.0;
    }
};

/// At the start of a pass: no factor yet (a pass may return before setQterm()).
inline void initQterm(GravityParticle *p) {
    if (TYPETest(p, TYPE_GAS)) p->fDensityQterm() = 1.0;
}
/// After the pass: apply the factor that setQterm() kept.
inline void applyQterm(GravityParticle *p) {
    if (TYPETest(p, TYPE_GAS)) p->fDensityQ() *= p->fDensityQterm();
}
#endif

/// @brief Parameters and functions for the first SPH smooth: density
/// and velocity derivatives.
class DenDvDxSmoothParams : public SmoothParams
{
 protected:
    double a, H; // Cosmological parameters
    int bActiveOnly;
    int bConstantDiffusion;
    double dTime; 
    double dAlphaMax;           ///< Maximum SPH alpha
    double sigma;               ///< volume weight of the partition sum (eq. 12, 32)
    double sigmaF;              ///< volume weight of the gradients (eq. 23)
    double sigmaLim;            ///< volume weight of the partition's cap
    int nSmoothMin;             ///< minimum neighbor count threshold
    int bStarting;              ///< We are starting (or restarting)
                                ///  the simulation
    int bHaveAlpha;             ///< Alpha has been read in.

    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
			   pqSmoothNode *nList);
    virtual int isSmoothActive(GravityParticle *p);
    virtual int bActiveGasOnly() { return iType == TYPE_GAS; }
    /// On actives only, a bucket below the active rung without flagged
    /// particles has nothing to set up (initTreeParticle() clears the flag).
    virtual int bBucketIdle(int iMaxRung, unsigned int iTypes) {
        return bActiveOnly && iMaxRung < activeRung
            && !(iTypes & TYPE_NbrOfACTIVE);
        }
    /// The neighbours get only a flag (set atomically) and, with
    /// CORRPARTITION_ENTROPY_CLEANING, an atomic add to uErrC, so other ranks'
    /// particles can be used in place, as shared walks need.  The partition
    /// correction reads only the start-of-pass fDensityQ.
    virtual int bLocalInPlace() { return bShareWalk; }
    virtual int bShareFcnSmooth() { return bShareWalk; }
    /// The set-up clears the flag that the walks set in place
    virtual int bSetupBarrier() { return bLocalInPlace(); }
    virtual void initTreeParticle(GravityParticle *p);
    virtual void postTreeParticle(GravityParticle *p); 
    virtual int bPostTreeNoop();
    virtual void initSmoothParticle(GravityParticle *p);
    virtual void initSmoothCache(GravityParticle *p);
    virtual void combSmoothCache(GravityParticle *p1,
				 ExternalSmoothParticle *p2);
 public:
    DenDvDxSmoothParams() {}
    /// @param _iType Type of particle to operate on
    /// @param am Active rung
    /// @param csm Cosmology information
    /// @param _dTime Current time
    /// @param _bActiveOnly Only operate on active particles.
    /// @param _bConstantDiffusion Fixed diffusion constant
    /// @param _bStarting Simulation is starting
    /// @param _bHaveAlpha No need to calculate alpha
    /// @param _dAlphaMax Maximum SPH alpha
    /// @param _sigma Volume weight sigma of the partition sum (eq. 12)
    /// @param _sigmaF Volume weight sigma_f of the gradients (eq. 23)
    /// @param _sigmaLim Volume weight of the partition's cap
    DenDvDxSmoothParams(int _iType, int am, CSM csm, double _dTime,
			int _bActiveOnly, int _bConstantDiffusion,
                        int _bStarting, int _bHaveAlpha, double _dAlphaMax,
                        double _sigma, double _sigmaF, double _sigmaLim = 0.0, int _nSmoothMin = 32) {
	iType = _iType;
	activeRung = am;
	bActiveOnly = _bActiveOnly;
	bConstantDiffusion = _bConstantDiffusion;
        bStarting = _bStarting;
        bHaveAlpha = _bHaveAlpha;
	dAlphaMax = _dAlphaMax;
	sigma = _sigma;
	sigmaF = _sigmaF;
	sigmaLim = _sigmaLim;
	nSmoothMin = _nSmoothMin;
        dTime = _dTime;
	if(csm->bComove) {
	    H = csmTime2Hub(csm,dTime);
	    a = csmTime2Exp(csm,dTime);
	    }
	else {
	    H = 0.0;
	    a = 1.0;
	    }
    }
    /// Store the kNN kernel density (CORRPARTITION: the first pass of a
    /// start from a file, as gasoline's start-up density gather)
    int bKernelDensity = 0;
    PUPable_decl(DenDvDxSmoothParams);
    DenDvDxSmoothParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);//Call base class
        p|dTime;
	p|a;
	p|H;
	p|bActiveOnly;
	p|bConstantDiffusion;
	p|bStarting;
	p|bHaveAlpha;
	p|dAlphaMax;
	p|sigma;
	p|sigmaF;
	p|sigmaLim;
	p|nSmoothMin;
	p|bKernelDensity;
	}
    };

/// @brief Get density and velocity derivatives of "Neighbor of
/// Active" particles
///
/// Like the above class, but only does non active particles marked
/// "Neighbor of Active" for the "fast gas" option.
/// Also, marking of neighbors is not complete.  This is used in the
/// "FastGas" step.  It uses the same fcnSmooth() as DenDvDxSmoothParams.

class DenDvDxNeighborSmParams : public DenDvDxSmoothParams
{
    virtual int isSmoothActive(GravityParticle *p);
    virtual int bSetupBarrier() { return 0; }  // the set-up writes only p's own factor
    /// Its centres are flagged and inactive: fcnSmooth() flags no neighbour
    /// and p is flagged already
    virtual int bNbrFlagActive() { return 1; }
    virtual void initTreeParticle(GravityParticle *p) {}
    virtual void postTreeParticle(GravityParticle *p);
    virtual void initSmoothParticle(GravityParticle *p);
    virtual void initSmoothCache(GravityParticle *p) {}
    virtual void combSmoothCache(GravityParticle *p1,
				 ExternalSmoothParticle *p2) {}
 public:
    DenDvDxNeighborSmParams() {}
    /// @param _iType Type of particle to operate on
    /// @param am Active rung
    /// @param csm Cosmology information
    /// @param dTime Current time
    /// @param bConstantDiffusion Fixed diffusion constant
    /// @param dAlphaMax Maximum SPH alpha
    /// This calls the DenDvDx constructor, and we assume bActiveOnly,
    /// bStarting, and bHaveAlpha are not set.
    DenDvDxNeighborSmParams(int _iType, int am, CSM csm, double dTime,
			    int bConstDiffusion, double dAlphaMax, double sigma,
                            double sigmaF, double sigmaLim = 0.0, int nSmoothMin = 32)
      : DenDvDxSmoothParams(_iType, am, csm, dTime, 0, bConstDiffusion,
                            0, 0, dAlphaMax, sigma, sigmaF, sigmaLim, nSmoothMin) {}
    PUPable_decl(DenDvDxNeighborSmParams);
    DenDvDxNeighborSmParams(CkMigrateMessage *m) : DenDvDxSmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        DenDvDxSmoothParams::pup(p);//Call base class
	}
    };

/// @brief Parameters for "Mark Smooth", used to find inverse nearest
/// neighbors.

class MarkSmoothParams : public SmoothParams
{
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
			   pqSmoothNode *nList) {}
    virtual int isSmoothActive(GravityParticle *p);
    virtual int bActiveGasOnly() { return iType == TYPE_GAS; }
    virtual int bBucketIdle(int iMaxRung, unsigned int iTypes) {
        return iMaxRung < activeRung;
        }
    /// The neighbours get only a flag (set atomically), so other ranks'
    /// particles can be used in place, as shared walks need.
    virtual int bLocalInPlace() { return bShareWalk; }
    virtual void initTreeParticle(GravityParticle *p) {}
    virtual void postTreeParticle(GravityParticle *p) {}
    virtual int bPostTreeNoop() { return 1; }
    virtual void initSmoothParticle(GravityParticle *p) {}
    virtual void initSmoothCache(GravityParticle *p) {}
    virtual void combSmoothCache(GravityParticle *p1,
				 ExternalSmoothParticle *p2);
    /// Also the gas inside an active's ball (fBall), as a density pass
    /// over the actives marks it
    int bGather;
    virtual double markGatherBall(GravityParticle *p) {
        return bGather ? p->fBall : 0.0;
        }
 public:
    MarkSmoothParams() : bGather(0) {}
    /// @param _iType Type of particle to operate on
    /// @param am Active rung
    /// @param _bGather Also mark the gas inside the actives' balls
    MarkSmoothParams(int _iType, int am, int _bGather = 0) {
	iType = _iType;
	activeRung = am;
	bGather = _bGather;
	}
    PUPable_decl(MarkSmoothParams);
    MarkSmoothParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);//Call base class
        p|bGather;
	}
    };

#ifdef DTADJUST
/// @brief Rung limiter between SPH neighbours (steps within a factor 4)
/// when the initial rungs are set; see Main::limitInitialRungs().
class DtLimitSmoothParams : public SmoothParams
{
    double dDelta;      ///< big step, for DtToRung()
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
			   pqSmoothNode *nList);
    virtual int isSmoothActive(GravityParticle *p);
    virtual int bRaisesRungs() { return 1; }
    virtual void initTreeParticle(GravityParticle *p) {}
    virtual void postTreeParticle(GravityParticle *p);
    virtual void initSmoothParticle(GravityParticle *p);
    virtual void initSmoothCache(GravityParticle *p);
    virtual void combSmoothCache(GravityParticle *p1,
				 ExternalSmoothParticle *p2);
 public:
    DtLimitSmoothParams() {}
    /// @param _iType Type of particle to operate on
    /// @param am Active rung
    /// @param _dDelta Big step
    DtLimitSmoothParams(int _iType, int am, double _dDelta) {
	iType = _iType;
	activeRung = am;
	dDelta = _dDelta;
	bUseBallMax = 0;
	}
    PUPable_decl(DtLimitSmoothParams);
    DtLimitSmoothParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);//Call base class
	p|dDelta;
	}
    };
#endif

/// @brief Second pass in SPH: calculate pressure forces.
/// Pressure pass schemes (param.iPressureGather).
/// Scatter: every neighbour of an active (TYPE_NbrOfACTIVE) adds its faces
/// (with its own h and matrix) to itself and to its neighbours.
/// Gather: only the actives run; each computes its own faces and the faces of
/// the marked neighbours whose ball holds it, over the neighbours within
/// either ball, adds the force terms to itself and writes dtNew to its
/// inactive neighbours (mumax of inactive particles is not read).  Both sum
/// the same faces.  Shared gather: the gather of a piece's actives runs after
/// its walk, shared among the PEs of the process.
enum PressureGather {
    PRESSURE_SCATTER = 0,
    PRESSURE_GATHER = 1,
    PRESSURE_GATHER_SHARED = 2
};

/// ISPH stiffness time step (dEtaStiff); see maxEigCS in SphUtils.h
#if defined(ISPH) && defined(DTADJUST)
#define ISPH_STIFF_DT
#endif

/// The SPH neighbour loops (density, pre-force gradients, pressure faces)
/// run on SIMD lanes, several neighbours of a particle at once.
#ifdef MASSDIFF
#error "MASSDIFF is not implemented in the SPH pressure faces"
#endif

struct PressFaceCentre;  // SphUtils.h
template <class T> struct PressFaceQ;
template <class T> struct PressTermsP;
template <class T> struct PressTermsQ;


class PressureSmoothParams : public SmoothParams
{
    double dTime;
    double a, H; // Cosmological parameters
    double alpha, beta; // SPH viscosity parameters
    double dThermalDiffusionCoeff;
    double dMetalDiffusionCoeff;
    double dtFacCourant; // Courant timestep factor
    double dEtaStiff;    // ISPH stiffness step: dt <= dEtaStiff/omega (0 = off)
    double dtFacDiffusion; // Diffusion timestep factor
    double fch;          // cleaning wave speed factor
    double psidecfac;    // parabolic cleaning damping factor
    double dMagDiffLin;  // artificial resistivity: linear channel
    double dMagDiffTurb; // artificial resistivity: subgrid turbulent channel
    double dMagDiffShock;// artificial resistivity: shock channel
    int iMagDiffSpeed;   // linear channel signal speed: 0 magnetosonic, 1 Alfven
#ifdef PHYSVISC
    double dPhysViscEta; // physical shear viscosity (alpha with PHYSALPHA)
    double dPhysViscXi;  // physical bulk viscosity
#endif
    double sigma;        // volume weight of the partition sum (eq. 12, 32)
    double sigmaF;       // volume weight of the forces (eq. 23)
    double sigmaLim;     // volume weight of the partition's cap
    int nSmoothMin;
    int iGather;        ///< PressureGather scheme of this pass

    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
			   pqSmoothNode *nList);
    void fcnSmoothGather(GravityParticle *p, int nSmooth, pqSmoothNode *nList);
    void pressureCentre(GravityParticle *p, PressFaceCentre &c);
    void pressureOwnTerms(GravityParticle *p, const PressFaceCentre &c);
    template <class T>
    void pressureFaceV(const PressFaceCentre &c, const PressFaceQ<T> &q,
                       PressTermsP<T> &tp, PressTermsQ<T> &tq, T &dt, T &absmu);
    template <bool bGather>
    void pressureOwnFaces(PressFaceCentre &c, int nSmooth, pqSmoothNode *nnList,
                          double r2Max);
    virtual int isSmoothActive(GravityParticle *p);
    virtual int bSymmetricWalk() { return iGather != PRESSURE_SCATTER; }
    virtual int bDeferSmooth() { return iGather == PRESSURE_GATHER_SHARED; }
    /// The shared gather writes the neighbours only atomically (dtNew)
    virtual int bLocalInPlace() {
        return bShareWalk && iGather == PRESSURE_GATHER_SHARED;
        }
    virtual int bBallQueryDtNew() { return iGather != PRESSURE_SCATTER; }
#ifdef SPH_PASS_RECORDS
    /// The gathers write nothing but dtNew to a neighbour
    virtual int iWritebackRecord() {
        if (!bPassRecords) return SR_FULL;
#ifdef DTADJUST
        return iGather == PRESSURE_SCATTER ? SR_PRESSURE : SR_DTNEW;
#else
        return SR_PRESSURE;
#endif
        }
    virtual int iFillRecord() { return bPassRecords ? SR_PRESSURE : SR_FULL; }
#endif
    virtual int bActiveGasOnly() { return iType == TYPE_GAS; }
    virtual int bBucketIdle(int iMaxRung, unsigned int iTypes) {
        return iGather != PRESSURE_SCATTER && iMaxRung < activeRung;
        }
    virtual int bNbrFlagActive() { return 1; }
    virtual void initTreeParticle(GravityParticle *p) {}
    virtual void postTreeParticle(GravityParticle *p);
    virtual int bPostTreeNoop();
    virtual int bPostTreeFlagged() { return 1; }
    virtual void initSmoothParticle(GravityParticle *p);
    virtual void initSmoothCache(GravityParticle *p);
    virtual void combSmoothCache(GravityParticle *p1,
				 ExternalSmoothParticle *p2);
 public:
    /// Gather: faces centred on every gas neighbour whose ball holds the
    /// active, not only on the marked ones (the halo was not marked)
    int bFrozenHalo;
#ifdef CORRPARTITION_AV
    /// The switch S of the pre-force pass on the AV (alpha from dAlphaMin)
    /// and the linear resistivity (from dMagDiffLinMin)
    int bVariableAlpha;
    double dAlphaMin, dMagDiffLinMin;
#endif
#ifdef HYPCOND
    /// Relaxation time of the heat flux in units of kappa/(rho c^2)
    double dThermalCondTau;
#endif
    PressureSmoothParams() {}
    /// @param _iType Type of particles to smooth
    /// @param am Active rung
    /// @param csm Cosmological parameters
    /// @param dTime Current time
    /// @param _alpha Artificial viscosity parameter
    /// @param _beta Artificial viscosity parameter
    PressureSmoothParams(int _iType, int am, CSM csm, double _dTime,
			 double _alpha, double _beta,
                         double _dThermalDiff, double _dMetalDiff,
                         double dEtaCourant, double _dEtaStiff, double dEtaDiffusion,
                         double _fch, double _psidecfac, double _dMagDiffLin,
                         double _dMagDiffTurb, double _dMagDiffShock,
                         int _iMagDiffSpeed,
#ifdef PHYSVISC
                         double _dPhysViscEta, double _dPhysViscXi,
#endif
                         double _sigma, double _sigmaF,
                         double _sigmaLim = 0.0, int _nSmoothMin = 32,
                         int _iGather = PRESSURE_SCATTER) {
	iType = _iType;
	activeRung = am;
        dTime = _dTime;
	if(csm->bComove) {
	    H = csmTime2Hub(csm,dTime);
	    a = csmTime2Exp(csm,dTime);
	    }
	else {
	    H = 0.0;
	    a = 1.0;
	    }
	alpha = _alpha;
	beta = _beta;
	dThermalDiffusionCoeff = _dThermalDiff;
	dMetalDiffusionCoeff = _dMetalDiff;
	dtFacCourant = dEtaCourant*a*2.0/1.6;
	dEtaStiff = _dEtaStiff;
	dtFacDiffusion = 2.0*dEtaDiffusion;
	fch = _fch;
	psidecfac = _psidecfac;
	dMagDiffLin = _dMagDiffLin;
	dMagDiffTurb = _dMagDiffTurb;
	dMagDiffShock = _dMagDiffShock;
	iMagDiffSpeed = _iMagDiffSpeed;
#ifdef PHYSVISC
	dPhysViscEta = _dPhysViscEta;
	dPhysViscXi = _dPhysViscXi;
#endif
	sigma = _sigma;
	sigmaF = _sigmaF;
	sigmaLim = _sigmaLim;
	nSmoothMin = _nSmoothMin;
	iGather = _iGather;
	bFrozenHalo = 0;
#ifdef CORRPARTITION_AV
	bVariableAlpha = 0;
	dAlphaMin = dMagDiffLinMin = 0.0;
#endif
#ifdef HYPCOND
	dThermalCondTau = 1.0;
#endif
    }
    PUPable_decl(PressureSmoothParams);
    PressureSmoothParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);//Call base class
        p|dTime;
	p|a;
	p|H;
	p|alpha;
	p|beta;
	p|dThermalDiffusionCoeff;
	p|dMetalDiffusionCoeff;
	p|dtFacCourant;
	p|dEtaStiff;
	p|dtFacDiffusion;
	p|fch;
	p|psidecfac;
	p|dMagDiffLin;
	p|dMagDiffTurb;
	p|dMagDiffShock;
	p|iMagDiffSpeed;
#ifdef PHYSVISC
	p|dPhysViscEta;
	p|dPhysViscXi;
#endif
	p|sigma;
	p|sigmaF;
	p|sigmaLim;
	p|nSmoothMin;
	p|iGather;
	p|bFrozenHalo;
#ifdef CORRPARTITION_AV
	p|bVariableAlpha;
	p|dAlphaMin;
	p|dMagDiffLinMin;
#endif
#ifdef HYPCOND
	p|dThermalCondTau;
#endif
	}
    };

///
/// @brief SmoothParams class for distributing deleted gas to neighboring
/// particles.
///
class DistDeletedGasSmoothParams : public SmoothParams
{
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
			   pqSmoothNode *nList);
    virtual int isSmoothActive(GravityParticle *p);
    virtual void initSmoothParticle(GravityParticle *p) {};
    virtual void initTreeParticle(GravityParticle *p) {}
    virtual void postTreeParticle(GravityParticle *p) {}
    virtual void initSmoothCache(GravityParticle *p);
    virtual void combSmoothCache(GravityParticle *p1,
				 ExternalSmoothParticle *p2);
 public:
    DistDeletedGasSmoothParams() {}
    /// @param _iType Type of particles to smooth
    /// @param am Active rung
    DistDeletedGasSmoothParams(int _iType, int am) {
	iType = _iType;
	activeRung = am;
	bUseBallMax = 0;
	}
    PUPable_decl(DistDeletedGasSmoothParams);
    DistDeletedGasSmoothParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);//Call base class
	}
    };

///
/// @brief SmoothParams class for correcting the entropy error caused
/// by the miss-match between traditional density estimate
/// and alternative gradient estimate.
///
class PreForceGradientsParams : public SmoothParams
{
    double sigma;     ///< volume weight of the partition sum (eq. 12, 32)
    double sigmaF;    ///< volume weight of the gradients (eq. 23)
    double sigmaLim;  ///< volume weight of the partition's cap
    int nSmoothMin;
    double dTime;
    double a, H; // Cosmological parameters
    int bDefer;  ///< fcnSmooth after the walk, shared (as the shared gather)
    int bConstantDiffusion;  ///< diff() = 1 where this pass sets it
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
               pqSmoothNode *nList);
    virtual int isSmoothActive(GravityParticle *p);
    virtual void initSmoothParticle(GravityParticle *p);
    virtual void initTreeParticle(GravityParticle *p) {};
    /// With bAllGas every gas particle is a centre and the inactive ones
    /// with an active in their ball get flagged.
    virtual int bNbrFlagActive() { return !bAllGas; }
    virtual void postTreeParticle(GravityParticle *p);
    virtual int bPostTreeNoop();
#ifndef CORRPARTITION_ENTROPY_CLEANING
    virtual int bPostTreeFlagged() { return !bAllGas; }
#endif
    virtual void initSmoothCache(GravityParticle *p);
    virtual void combSmoothCache(GravityParticle *p1,
                 ExternalSmoothParticle *p2);
#ifndef CORRPARTITION_ENTROPY_CLEANING
    /// With the one-sided kernel each centre sums over its own kernel only:
    /// fcnSmooth() writes only p and reads nothing the pass writes.
    virtual int bScatter() { return 0; }
    virtual int bDeferSmooth() { return bDefer; }
#endif
#ifdef SPH_PASS_RECORDS
    virtual int iFillRecord() { return bPassRecords ? SR_PREFORCE : SR_FULL; }
#endif
 public:
    /// Centres: all gas (CORR_NO_DENSITY_PASS with many actives, no marking
    /// before this pass), else the flagged gas.
    int bAllGas;
#ifdef CORRPARTITION_AV
    /// The AV and resistivity switch of the actives, set from
    /// the rate of change of the partition Q (the parameters of that name)
    int bVariableAlpha;
    double dQRateMin, dQRateMax, dTauAlpha;
#endif
    PreForceGradientsParams() {}
    /// @param _iType Type of particles to smooth
    /// @param am Active rung
    /// @param _bDefer run fcnSmooth after the walk, shared among the PEs of
    /// the process (only where it writes p alone)
    PreForceGradientsParams(int _iType, int am, CSM csm,double _dTime, double _sigma, double _sigmaF,
                            int _bDefer, double _sigmaLim = 0.0, int _nSmoothMin = 32,
                            int _bConstantDiffusion = 0) {
    iType = _iType;
    bDefer = _bDefer;
    bConstantDiffusion = _bConstantDiffusion;
    bAllGas = 0;
#ifdef CORRPARTITION_AV
    bVariableAlpha = 0;
    dQRateMin = dQRateMax = dTauAlpha = 0.0;
#endif
    activeRung = am;
    bUseBallMax = 0;
    sigma = _sigma;
    sigmaF = _sigmaF;
    sigmaLim = _sigmaLim;
    nSmoothMin = _nSmoothMin;
    dTime = _dTime;
    if(csm->bComove) {
                H = csmTime2Hub(csm,dTime);
                a = csmTime2Exp(csm,dTime);
    }
    else {
                H = 0.0;
                a = 1.0;
    }
    }
    PUPable_decl(PreForceGradientsParams);
    PreForceGradientsParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);//Call base class
        p|sigma;
        p|sigmaF;
        p|sigmaLim;
        p|nSmoothMin;
	p|H;
	p|a;
	p|dTime;
	p|bDefer;
	p|bConstantDiffusion;
	p|bAllGas;
#ifdef CORRPARTITION_AV
	p|bVariableAlpha;
	p|dQRateMin;
	p|dQRateMax;
	p|dTauAlpha;
#endif
    }
};

///
/// @brief SmoothParams class for the static (frozen-particle) divergence
/// cleaning: evolves only B and psi through the cleaning equations, with the
/// particles held fixed.  Port of gasoline's DivBClean (smoothfcn.c).
///
class DivBCleanSmoothParams : public SmoothParams
{
    double a;             // expansion factor
    double sigmaF;        // volume weight of the gradients (eq. 23)
    double dCleanCourant; // Courant factor of the cleaning sub-step
    double dCleanDtMin;   // global minimum cleaning sub-step
    double dCleanOverMax; // cap on the per-particle overcleaning factor
    double dCleanSigma;   // parabolic psi damping coefficient
    int iMode;            // 0: div B, psi source and damping; 1: B from grad psi;
                          // 2: coupling loads; 3: boost factors from the loads
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
               pqSmoothNode *nList);
    virtual int isSmoothActive(GravityParticle *p);
    virtual void initSmoothParticle(GravityParticle *p);
    virtual void initTreeParticle(GravityParticle *p) {}
    virtual void postTreeParticle(GravityParticle *p) {}
    virtual int bPostTreeNoop() { return 1; }
    virtual void initSmoothCache(GravityParticle *p);
    virtual void combSmoothCache(GravityParticle *p1,
                 ExternalSmoothParticle *p2);
    /// the one-sided kernel adds nothing to q in modes 0 and 3, and only
    /// BDot, atomically, in modes 1 and 2
    virtual int bScatter() { return iMode == 1 || iMode == 2; }
#ifdef MHD
    /// pass B's combine reads only BDot, BCleanDot and divB
    virtual int iWritebackRecord() { return bScatter() ? SR_CLEAN : SR_FULL; }
    /// the cleaning reads only these fields of a neighbour (MHD builds)
    virtual int iFillRecord() { return SR_CLEAN; }
#endif
    virtual int bLocalInPlace() { return 1; }
    virtual int bInitInPlace() { return 1; }
    virtual bool fcnSmoothSavedRange(TreePiece *tp, const SavedNbrLists &s,
                                     int iFirst, int iLast);
 public:
    double dLoadMax = 0.0;  ///< mode 3: largest load allowed
    /// mode 0 also gathers the statistics of each particle it completes
    /// (DataManager::divBCleanStatsCollect())
    int bStats = 0;
    /// > 0: mode 1 first advances each particle's psi by this sub-step
    /// (the psi step of TreePiece::divBCleanStep())
    double dPsiStep = 0.0;
    /// mode 1, Chebyshev solver: if >= 0, pass B first sets the search
    /// direction in psi's place, d = s + dDirBeta d (s the psi source)
    double dDirBeta = -1.0;
    DivBCleanSmoothParams() {}
    /// @param _iType Type of particles to smooth
    /// @param am Active rung
    /// @param csm Cosmological parameters
    /// @param dTime Current time
    /// @param dDivBCleanCourant Courant coefficient of the cleaning sub-step
    /// @param _dCleanDtMin Global minimum cleaning sub-step
    /// @param _dCleanOverMax Cap on the overcleaning factor
    /// @param _dCleanSigma Parabolic damping coefficient
    /// @param _iMode 0: div B and psi source, 1: B from grad psi
    DivBCleanSmoothParams(int _iType, int am, CSM csm, double dTime,
                          double _sigmaF, double dDivBCleanCourant,
                          double _dCleanDtMin, double _dCleanOverMax,
                          double _dCleanSigma, int _iMode) {
    iType = _iType;
    activeRung = am;
    bUseBallMax = 0;
    a = csmTime2Exp(csm,dTime);
    sigmaF = _sigmaF;
    dCleanCourant = dDivBCleanCourant*a*2.0/1.6;
    dCleanDtMin = _dCleanDtMin;
    dCleanOverMax = _dCleanOverMax;
    dCleanSigma = _dCleanSigma;
    iMode = _iMode;
    }
    PUPable_decl(DivBCleanSmoothParams);
    DivBCleanSmoothParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);//Call base class
        p|a;
        p|sigmaF;
        p|dCleanCourant;
        p|dCleanDtMin;
        p|dCleanOverMax;
        p|dCleanSigma;
        p|iMode;
        p|dLoadMax;
        p|bStats;
        p|dPsiStep;
        p|dDirBeta;
    }
};


#ifdef SUPERBUBBLE
///
/// @brief SmoothParams class for the sub-grid evaporation,
/// promoting cold neighbours to hot.
///
/// This method selects which particles cold particles are 
/// to be evaporated.
///
class PromoteToHotGasSmoothParams : public SmoothParams
{
    double dEvapCoeff;
    double dEvapMinTemp;
    double dErgPerGmUnit;
    double dGmPerCcUnit;
    double dDeltaStarForm;
    double dTime;
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
			   pqSmoothNode *nList);
    virtual int isSmoothActive(GravityParticle *p);
    virtual void initSmoothParticle(GravityParticle *p) ;
    virtual void initTreeParticle(GravityParticle *p) ;
    virtual void postTreeParticle(GravityParticle *p) {}
    virtual void initSmoothCache(GravityParticle *p);
    virtual void combSmoothCache(GravityParticle *p1,
				 ExternalSmoothParticle *p2) ;
    virtual int iCountTypeAfter() { return TYPE_PROMOTED; }
 public:
    PromoteToHotGasSmoothParams() {}
    /// @param _iType Type of particles to smooth
    /// @param am Active rung
    /// @param _dEvapCoeff evaporation/conduction rate coefficient 
    /// @param _dEvapMinTemp lowest temperature to allow evaporation
    /// @param _dErgPerGmUnit specific energy in code units
    /// @param _dGmPerCcUnit density in code units
    /// @param _dDeltaStarForm starformation timestep
    /// @param _dTime Current time
    PromoteToHotGasSmoothParams(int _iType, int am, double _dEvapCoeff, double _dEvapMinTemp,
            double _dErgPerGmUnit, double _dGmPerCcUnit, double _dDeltaStarForm, double _dTime) {
        iType = _iType;
        activeRung = am;
        bUseBallMax = 0;
        dEvapCoeff = _dEvapCoeff;
        dEvapMinTemp = _dEvapMinTemp;
        dErgPerGmUnit = _dErgPerGmUnit;
        dGmPerCcUnit = _dGmPerCcUnit;
        dDeltaStarForm = _dDeltaStarForm;
        dTime = _dTime;
	}
    PUPable_decl(PromoteToHotGasSmoothParams);
    PromoteToHotGasSmoothParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);//Call base class
        p|dEvapCoeff;
        p|dEvapMinTemp;
        p|dErgPerGmUnit;
        p|dGmPerCcUnit;
        p|dDeltaStarForm;
        p|dTime;
	}
};
///
/// @brief SmoothParams class for the sub-grid evaporation,
/// promoting cold neighbours to hot.
///
/// This method takes cold particles marked to be promoted,
/// and averages their internal energy with the hot promoter.
///
class ShareWithHotGasSmoothParams : public SmoothParams
{
    double dEvapMinTemp;
    double dErgPerGmUnit;
    double dGmPerCcUnit;
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
			   pqSmoothNode *nList);
    virtual int isSmoothActive(GravityParticle *p);
    virtual void initSmoothParticle(GravityParticle *p) {}
    virtual void initTreeParticle(GravityParticle *p) {}
    virtual void postTreeParticle(GravityParticle *p) {}
    virtual void initSmoothCache(GravityParticle *p);
    virtual void combSmoothCache(GravityParticle *p1,
				 ExternalSmoothParticle *p2) ;
 public:
    ShareWithHotGasSmoothParams() {}
    /// @param _iType Type of particles to smooth
    /// @param am Active rung
    /// @param _dEvapMinTemp lowest temperature to allow evaporation
    /// @param _dErgPerGmUnit specific energy in code units
    /// @param _dGmPerCcUnit density in code units
    ShareWithHotGasSmoothParams(int _iType, int am, double _dEvapMinTemp,
            double _dErgPerGmUnit, double _dGmPerCcUnit ){
        iType = _iType;
        activeRung = am;
        bUseBallMax = 0;
        dEvapMinTemp = _dEvapMinTemp;
        dErgPerGmUnit = _dErgPerGmUnit;
        dGmPerCcUnit = _dGmPerCcUnit;
	}
    PUPable_decl(ShareWithHotGasSmoothParams);
    ShareWithHotGasSmoothParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);//Call base class
        p|dEvapMinTemp;
        p|dErgPerGmUnit;
        p|dGmPerCcUnit;
	}
};
#endif
#endif
