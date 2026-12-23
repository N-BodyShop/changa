/// @file FDM.h
/// Fuzzy dark matter: the quantum pressure of the Madelung equations on dark
/// particles. Q = -(hbar^2/4m^2)(lap ln rho + |grad ln rho|^2/2), a = -grad Q
/// = -(1/rho) div P_Q with P_Q = -(hbar^2/4m^2) rho grad grad ln rho.
/// Estimator: linear-corrected (ISPH-like) gradients of ln rho (F2), then of
/// grad ln rho (in the force pass), giving Q and P_Q; the force is the
/// pair-wise divergence of P_Q with C grad W (momentum and angular momentum
/// conserving, not variational).
/// dFDMFacQf sets the neighbour volumes V_j = m_j/(rho_i^f rho_j^(1-f)),
/// f = 1 - dFDMFacQf (0.5 is AX-GADGET's Theta = sqrt(rho)).
/// iFDMHMode sets h: 0 = nSmooth nearest (KNN); 1 = rho h^3 = 3 nSmooth m/(32 pi)
/// by Newton, as CORRPARTITION's updatefBall; 2 = as 1, plus Omega = 1 +
/// (h/3rho) d rho/dh for the gravity zeta term.
/// bFDMSoftH sets the dark softening to h after the density pass and before
/// gravity (Main::fdmDensitySoftH; needs iFDMHMode 1 or 2). With iFDMHMode 2
/// the gravity grad-h (zeta) term makes gravity the exact gradient of W
/// (summed in the F2 pass, applied in the force pass); dark-dark pairs only.
/// bFDMDiss adds a Hopkins (2019)-type dissipation to the force pass:
/// a face pressure on approaching pairs (strength dFDMDissAlpha, at most
/// dFDMDissCap x the quantum stress), acting on the velocity jump from a
/// slope-limited linear reconstruction; the removed kinetic energy goes into
/// e (fdmE, .fdme), which acts as the pressure (2/3) rho e.
/// All quantities are comoving, except e, which is physical as the gas u; the
/// kick gets -grad Q / a.
#ifndef FDM_HINCLUDED
#define FDM_HINCLUDED
#ifdef FDM

/// F1: gather density of dark particles with h_i. iHMode 0: KNN (startSmooth
/// sets fBall). iHMode 1, 2 (ReSmooth): fBall is a search ball; Newton solves
/// rho h^3 = dTarget m inside it and sets fBall = 2h (fdmHPrep); iHMode 2
/// also sets fdmOmega.
class FDMDensitySmoothParams : public SmoothParams
{
    int iHMode;         ///< 0 KNN, 1 rho h^3 Newton, 2 Newton + grad-h
    double dTarget;     ///< 3 nSmooth/(32 pi)
    double dFac;        ///< search ball / last 2h
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
                           pqSmoothNode *nList);
    void fcnSmoothNewton(GravityParticle *p, int nSmooth, pqSmoothNode *nList);
    virtual int isSmoothActive(GravityParticle *p);
    virtual void initSmoothParticle(GravityParticle *p);
    virtual void initTreeParticle(GravityParticle *p) {}
    virtual void postTreeParticle(GravityParticle *p) {}
    virtual void initSmoothCache(GravityParticle *p) {}
    virtual void combSmoothCache(GravityParticle *p1,
                                 ExternalSmoothParticle *p2) {}
 public:
    virtual int bScatter() { return 0; }
    FDMDensitySmoothParams() {}
    FDMDensitySmoothParams(int _iType, int am, int _iHMode, int nSmooth,
                           double _dFac) {
        iType = _iType;
        activeRung = am;
        iHMode = _iHMode;
        dTarget = 3.0*nSmooth/(32.0*M_PI);
        dFac = _dFac;
        }
    PUPable_decl(FDMDensitySmoothParams);
    FDMDensitySmoothParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);
        p|iHMode;
        p|dTarget;
        p|dFac;
        }
    };

/// F2: the corrected grad ln rho (the force pass does the rest).
/// bZeta (bDoGravity + bFDMSoftH + iFDMHMode 2) also sums the gravity grad-h term of eps = h.
/// With ChaNGa's pair softening W = -(1/2) sum_ij m_i m_j phi(r_ij; eps_i +
/// eps_j) (spline, G = 1) and eps_i = h_i(rho_i), psi_i = (dW/d eps_i)/m_i
/// = (1/2) sum_j m_j dih^2 D(u), dih = 2/(eps_i + eps_j), u = r dih, D =
/// d(u g)/du of the spline potential dih g(u), over r < eps_i + eps_j; psi
/// goes to fdmZeta. The force pass turns it into zeta_i = psi_i h_i/(3 rho_i
/// Omega_i) (dh/dr from rho h^3 = const) and adds a_l = sum_j m_j [zeta_l
/// grad W_lj(h_l) + zeta_j grad W_lj(h_j)]. A pair reaches r < h_p + h_q <=
/// 2 max(h), so p adds q's half when q's gather (r < 2 h_q) misses p: the pass
/// then scatters. Other ranks' particles are used in place with atomic adds
/// (as the divB pass), so fdmZeta is zeroed before the pass (fdmSoftH) and
/// read only after it (force pass).
class FDMGradSmoothParams : public SmoothParams
{
    double dFacQf;          ///< f = 1 - dFDMFacQf
    int bVelGrad;           ///< also the corrected velocity strain (bFDMDiss)
    int bZeta;              ///< also psi of the gravity zeta term
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
                           pqSmoothNode *nList);
    virtual int isSmoothActive(GravityParticle *p);
    virtual void initSmoothParticle(GravityParticle *p) {}
    virtual void initTreeParticle(GravityParticle *p) {}
    virtual void postTreeParticle(GravityParticle *p) {}
    virtual void initSmoothCache(GravityParticle *p) { p->fdmZeta = 0.0; }
    virtual void combSmoothCache(GravityParticle *p1,
                                 ExternalSmoothParticle *p2)
        { atomicAdd(p1->fdmZeta, p2->fdmZeta); }
 public:
    virtual int bScatter() { return bZeta; }
    virtual int bLocalInPlace() { return 1; }
    FDMGradSmoothParams() {}
    FDMGradSmoothParams(int _iType, int am, double _dFacQf, int _bVelGrad,
                        int _bZeta) {
        iType = _iType;
        activeRung = am;
        dFacQf = _dFacQf;
        bVelGrad = _bVelGrad;
        bZeta = _bZeta;
        }
    PUPable_decl(FDMGradSmoothParams);
    FDMGradSmoothParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);
        p|dFacQf;
        p|bVelGrad;
        p|bZeta;
        }
    };

/// Force pass: the corrected gradient of grad ln rho, giving Q and P_Q (P_Q
/// is only needed by the particle itself, so it is not stored), then
/// the pair-wise -grad Q (each particle applies its own term to itself and
/// its neighbours, so it scatters). As in the SPH pressure pass, the
/// accelerations go straight into treeAcceleration of the active particles
/// (gravity zeroed it when it started; inactive ones keep the force of their
/// last kick): -grad Q and the dissipation with 1/a, the pressure of e with
/// a, the gravity zeta term (bZeta) without. bDiss adds the dissipation and
/// the pressure of e, and accumulates fdmEDot. FDM_DEBUG also sums the FDM
/// acceleration (before these factors) into fdmAcc of every dark particle,
/// for the .aqp output.
class FDMForceSmoothParams : public SmoothParams
{
    double dFacQf;
    double a;               ///< expansion factor
    double H;               ///< Hubble parameter (0 if not comoving)
    double dHbar2Over4M2;   ///< (hbar/m)^2/4: Q, P_Q and the dissipation cap
    int bDiss;
    double dDissAlpha;      ///< face pressure strength (1 = Rusanov)
    double dDissCap;        ///< cap, multiple of the quantum stress
    double dHbarOverM;
    int bZeta;              ///< bDoGravity + bFDMSoftH + iFDMHMode 2: gravity zeta term
    virtual void fcnSmooth(GravityParticle *p, int nSmooth,
                           pqSmoothNode *nList);
    virtual int isSmoothActive(GravityParticle *p);
    virtual void initSmoothParticle(GravityParticle *p);
    virtual void initTreeParticle(GravityParticle *p);
    virtual void postTreeParticle(GravityParticle *p) {}
    virtual void initSmoothCache(GravityParticle *p);
    virtual void combSmoothCache(GravityParticle *p1,
                                 ExternalSmoothParticle *p2);
 public:
    virtual int bScatter() { return 1; }
    FDMForceSmoothParams() {}
    FDMForceSmoothParams(int _iType, int am,
                         double _dFacQf, double _a, double _H,
                         double _dHbar2Over4M2,
                         int _bDiss, double _dDissAlpha, double _dDissCap,
                         double _dHbarOverM, int _bZeta = 0) {
        iType = _iType;
        activeRung = am;
        dFacQf = _dFacQf;
        a = _a;
        H = _H;
        dHbar2Over4M2 = _dHbar2Over4M2;
        bDiss = _bDiss;
        dDissAlpha = _dDissAlpha;
        dDissCap = _dDissCap;
        dHbarOverM = _dHbarOverM;
        bZeta = _bZeta;
        }
    PUPable_decl(FDMForceSmoothParams);
    FDMForceSmoothParams(CkMigrateMessage *m) : SmoothParams(m) {}
    virtual void pup(PUP::er &p) {
        SmoothParams::pup(p);
        p|dFacQf;
        p|a;
        p|H;
        p|dHbar2Over4M2;
        p|bDiss;
        p|dDissAlpha;
        p|dDissCap;
        p|dHbarOverM;
        p|bZeta;
        }
    };

/// @brief Output the FDM density (gather, h_i) of dark particles.
class FDMRhoOutputParams : public OutputParams
{
    virtual double dValue(GravityParticle *p)
        { return TYPETest(p, TYPE_DARK) ? (double) p->fDensity : 0.0; }
    virtual Vector3D<double> vValue(GravityParticle *p)
        { CkAssert(0); return 0.0; }
    virtual void setDValue(GravityParticle *p, double val) { CkAssert(0); }
    virtual int64_t iValue(GravityParticle *p) { CkAssert(0); return 0; }
    virtual void setIValue(GravityParticle *p, int64_t iValue) { CkAssert(0); }
 public:
    FDMRhoOutputParams() {}
    FDMRhoOutputParams(std::string _fileName, int _iBinaryOut, double _dTime) {
        bFloat = 1; bVector = 0; fileName = _fileName;
        iBinaryOut = _iBinaryOut;
        sTipsyExt = "fdmrho"; sNChilExt = "fdmrho";
        dTime = _dTime;
        iType = TYPE_GAS | TYPE_DARK | TYPE_STAR; }
    PUPable_decl(FDMRhoOutputParams);
    FDMRhoOutputParams(CkMigrateMessage *m) {}
    virtual void pup(PUP::er &p) { OutputParams::pup(p); }
    };

/// @brief Output the quantum potential Q of dark particles.
class FDMQOutputParams : public OutputParams
{
    virtual double dValue(GravityParticle *p)
        { return TYPETest(p, TYPE_DARK) ? p->fdmQ : 0.0; }
    virtual Vector3D<double> vValue(GravityParticle *p)
        { CkAssert(0); return 0.0; }
    virtual void setDValue(GravityParticle *p, double val) { CkAssert(0); }
    virtual int64_t iValue(GravityParticle *p) { CkAssert(0); return 0; }
    virtual void setIValue(GravityParticle *p, int64_t iValue) { CkAssert(0); }
 public:
    FDMQOutputParams() {}
    FDMQOutputParams(std::string _fileName, int _iBinaryOut, double _dTime) {
        bFloat = 1; bVector = 0; fileName = _fileName;
        iBinaryOut = _iBinaryOut;
        sTipsyExt = "fdmq"; sNChilExt = "fdmq";
        dTime = _dTime;
        iType = TYPE_GAS | TYPE_DARK | TYPE_STAR; }
    PUPable_decl(FDMQOutputParams);
    FDMQOutputParams(CkMigrateMessage *m) {}
    virtual void pup(PUP::er &p) { OutputParams::pup(p); }
    };

#ifdef FDM_DEBUG
/// @brief FDM_DEBUG (test output): the FDM acceleration of dark particles,
/// -grad Q plus the dissipation with bFDMDiss (comoving, before the kick's
/// factors 1/a and a).
class FDMAccOutputParams : public OutputParams
{
    virtual double dValue(GravityParticle *p) { CkAssert(0); return 0.0; }
    virtual Vector3D<double> vValue(GravityParticle *p)
        { return TYPETest(p, TYPE_DARK) ? p->fdmAcc : Vector3D<double>(0.0); }
    virtual void setDValue(GravityParticle *p, double val) { CkAssert(0); }
    virtual int64_t iValue(GravityParticle *p) { CkAssert(0); return 0; }
    virtual void setIValue(GravityParticle *p, int64_t iValue) { CkAssert(0); }
 public:
    FDMAccOutputParams() {}
    FDMAccOutputParams(std::string _fileName, int _iBinaryOut, double _dTime) {
        bFloat = 1; bVector = 1; fileName = _fileName;
        iBinaryOut = _iBinaryOut;
        sTipsyExt = "aqp"; sNChilExt = "aqp";
        dTime = _dTime;
        iType = TYPE_GAS | TYPE_DARK | TYPE_STAR; }
    PUPable_decl(FDMAccOutputParams);
    FDMAccOutputParams(CkMigrateMessage *m) {}
    virtual void pup(PUP::er &p) { OutputParams::pup(p); }
    };
#endif

/// @brief Output g = grad ln rho of dark particles (comoving). The quantum
/// energy is E_Q = sum_i m_i (hbar^2/8m^2) |g_i|^2.
class FDMGradOutputParams : public OutputParams
{
    virtual double dValue(GravityParticle *p) { CkAssert(0); return 0.0; }
    virtual Vector3D<double> vValue(GravityParticle *p)
        { return TYPETest(p, TYPE_DARK) ? p->fdmGrad : Vector3D<double>(0.0); }
    virtual void setDValue(GravityParticle *p, double val) { CkAssert(0); }
    virtual int64_t iValue(GravityParticle *p) { CkAssert(0); return 0; }
    virtual void setIValue(GravityParticle *p, int64_t iValue) { CkAssert(0); }
 public:
    FDMGradOutputParams() {}
    FDMGradOutputParams(std::string _fileName, int _iBinaryOut, double _dTime) {
        bFloat = 1; bVector = 1; fileName = _fileName;
        iBinaryOut = _iBinaryOut;
        sTipsyExt = "fdmgrad"; sNChilExt = "fdmgrad";
        dTime = _dTime;
        iType = TYPE_GAS | TYPE_DARK | TYPE_STAR; }
    PUPable_decl(FDMGradOutputParams);
    FDMGradOutputParams(CkMigrateMessage *m) {}
    virtual void pup(PUP::er &p) { OutputParams::pup(p); }
    };

/// @brief Output the dissipated energy per mass e (bFDMDiss) of dark particles.
class FDMEOutputParams : public OutputParams
{
    virtual double dValue(GravityParticle *p)
        { return TYPETest(p, TYPE_DARK) ? p->fdmE : 0.0; }
    virtual Vector3D<double> vValue(GravityParticle *p)
        { CkAssert(0); return 0.0; }
    virtual void setDValue(GravityParticle *p, double val) { CkAssert(0); }
    virtual int64_t iValue(GravityParticle *p) { CkAssert(0); return 0; }
    virtual void setIValue(GravityParticle *p, int64_t iValue) { CkAssert(0); }
 public:
    FDMEOutputParams() {}
    FDMEOutputParams(std::string _fileName, int _iBinaryOut, double _dTime) {
        bFloat = 1; bVector = 0; fileName = _fileName;
        iBinaryOut = _iBinaryOut;
        sTipsyExt = "fdme"; sNChilExt = "fdme";
        dTime = _dTime;
        iType = TYPE_GAS | TYPE_DARK | TYPE_STAR; }
    PUPable_decl(FDMEOutputParams);
    FDMEOutputParams(CkMigrateMessage *m) {}
    virtual void pup(PUP::er &p) { OutputParams::pup(p); }
    };

#endif /* FDM */
#endif /* FDM_HINCLUDED */
