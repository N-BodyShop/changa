/// @file FDM.cpp
/// Fuzzy dark matter quantum pressure on dark particles (see FDM.h).
///
/// Conventions: i is the smoothed particle, j its neighbour,
/// dx = r_i - r_j (pqSmoothNode), h_i = fBall/2 (support 2h_i),
/// W = KERNEL/(pi h^3), grad_i W = DKERNEL dx/(pi h^5),
/// grad_i grad_i W = (DKERNEL I + DDKERNEL dx dx/h^2)/(pi h^5).
/// Neighbour volume V_j = m_j/(rho_i^f rho_j^(1-f)), f = 1 - dFDMFacQf.
/// Symmetric tensors are stored (xx,yy,zz,xy,yz,xz).
#include <math.h>
#include "ParallelGravity.h"
#include "smooth.h"
#include "Sph.h"
#include "SphUtils.h"
#include "FDM.h"
#include "SlopeLimiter.h"

#ifdef FDM

///
/// @brief Quantum pressure on all dark particles. Active ones get -grad Q/a
/// added to treeAcceleration. Every pass smooths every dark particle, so the
/// neighbours of the actives are always current.
///
void Main::doFDM(int activeRung, int bDensityDone)
{
    double startTime = CkWallTimer();
    double a = csmTime2Exp(param.csm, dTime);
    double H = param.csm->bComove ? csmTime2Hub(param.csm, dTime) : 0.0;
    double dHbar2Over4M2 = 0.25*param.dFDMHbarOverM*param.dFDMHbarOverM;
    double dFacQf = 1.0 - param.dFDMFacQf;

    ckout << "FDM quantum pressure ...";
    double tPass[3] = {0.0, 0.0, 0.0};  // density/h, grad (+ zeta), force
    double tLast = startTime;
    auto lap = [&](int i) {
        double t = CkWallTimer();
        tPass[i] += t - tLast;
        tLast = t;
        };
    if(!bDensityDone)
        fdmDensity(activeRung);
    lap(0);
    const int bZeta = param.bDoGravity && param.bFDMSoftH && param.iFDMHMode == 2;
    FDMGradSmoothParams pGrad(TYPE_DARK, activeRung, dFacQf, param.bFDMDiss,
                              bZeta);
    treeProxy.startReSmooth(prepareSmoothParams(&pGrad, param.nSmoothFDM),
                            CkCallbackResumeThread());
    lap(1);
    FDMForceSmoothParams pForce(TYPE_DARK, activeRung,
                                dFacQf, a, H, dHbar2Over4M2,
                                param.bFDMDiss, param.dFDMDissAlpha,
                                param.dFDMDissCap, param.dFDMHbarOverM, bZeta);
    treeProxy.startReSmooth(prepareSmoothParams(&pForce, param.nSmoothFDM),
                            CkCallbackResumeThread());
    lap(2);
    ckout << " took " << (CkWallTimer() - startTime) << " seconds (density "
          << tPass[0] << ", grad " << tPass[1] << ", force " << tPass[2]
          << ")." << endl;
}

/// The density pass of doFDM: KNN or Newton for h.
void Main::fdmDensity(int activeRung)
{
    FDMDensitySmoothParams pKNN(TYPE_DARK, activeRung, 0, param.nSmoothFDM, 1.0);
    if(param.iFDMHMode == 0)
        treeProxy.startSmooth(prepareSmoothParams(&pKNN, param.nSmoothFDM), 1, param.nSmoothFDM,
                              0.0, CkCallbackResumeThread());
    else {
        // rho h^3 = 3 nSmoothFDM m/(32 pi) by Newton inside a search ball of
        // dFac x the last h; particles whose h outgrows it are redone with a
        // wider ball. The first call takes the last h from KNN.
        const double dFac = 1.2;
        FDMDensitySmoothParams pDen(TYPE_DARK, activeRung, param.iFDMHMode,
                                    param.nSmoothFDM, dFac);
        double n[2];
        auto prep = [&](int bAll) {
            CkReductionMsg *msg;
            treeProxy.fdmHPrep(bAll, dFac, CkCallbackResumeThread((void*&)msg));
            n[0] = ((double *)msg->getData())[0];
            n[1] = ((double *)msg->getData())[1];
            CkFreeMsg(msg);
            };
        prep(1);
        if(n[1] > 0.0) {
            treeProxy.startSmooth(prepareSmoothParams(&pKNN, param.nSmoothFDM), 1,
                                  param.nSmoothFDM, 0.0, CkCallbackResumeThread());
            prep(1);
            }
        int nPass = 0;
        for(; n[0] > 0.0; ++nPass) {
            if(nPass == 20)
                CkAbort("FDM: rho h^3 Newton did not converge in 20 passes\n");
            treeProxy.startReSmooth(prepareSmoothParams(&pDen, param.nSmoothFDM),
                                    CkCallbackResumeThread());
            prep(0);
            }
        if(verbosity > 1)
            ckout << " " << nPass << " Newton h pass(es)";
        }
}

/// bFDMSoftH: the density pass runs before gravity, the dark softening is
/// set to h = fBall/2 and the tree is rebuilt, so that the cell softenings
/// (moments.soft, used by openSoftening) follow. doFDM then skips the
/// density pass. Every dark particle is smoothed, so eps = h for all.
void Main::fdmDensitySoftH(int activeRung)
{
    double startTime = CkWallTimer();
    ckout << "FDM density, eps = h ...";
    fdmDensity(activeRung);
    treeProxy.fdmSoftH(CkCallbackResumeThread());
    treeProxy.finishNodeCache(CkCallbackResumeThread());
    ckout << " took " << (CkWallTimer() - startTime) << " seconds." << endl;
    buildTree(activeRung);
}

/// bFDMSoftH: dark softening = h = fBall/2 from the density pass, also the
/// output eps (fSoft0 with CHANGESOFT).
void TreePiece::fdmSoftH(const CkCallback& cb)
{
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i];
        if(!TYPETest(p, TYPE_DARK))
            continue;
        p->fdmZeta = 0.0;           // the grad pass adds to it, also in place
        if(p->fBall > 0.0) {
            p->soft = 0.5*p->fBall;
#ifdef CHANGESOFT
            p->fSoft0 = p->soft;    // the eps the outputs write
#endif
            }
        }
    contribute(cb);
}

namespace {

/// 1/(pi h^5), the normalisation of grad W and grad grad W.
inline double fdmNorm1(double ih2) { return M_1_PI*ih2*ih2*sqrt(ih2); }

/// V_j = m_j/(rho_i^f rho_j^(1-f)), given rho_i^f.
inline double fdmVolume(GravityParticle *q, double powif, double f)
{
    return q->mass/(powif*powFacQ(q->fDensity, 1.0 - f));
}

/// Linear correction C = M^-1 with M = sum V_j (r_j - r_i) (x) grad W, which
/// is symmetric for a radial kernel: M = -sum V_j rs1 dx dx. A singular or
/// ill-conditioned M (Frobenius condition number above FDM_COND_MAX; 3 for an
/// isotropic neighbour set) falls back to C = I (plain SPH), the gas ISPH's
/// condition-number test (invertISPHMatrix) without its boundary term.
const double FDM_COND_MAX = 6.0;

struct FDMCorr {
    Vector3D<double> D, OD, iD, iOD;
    FDMCorr() : D(0.0), OD(0.0), iD(1.0), iOD(0.0) {}
    void add(double V, double rs1, const Vector3D<double> &dx) {
        double w = -V*rs1;
        D.x += w*dx.x*dx.x; D.y += w*dx.y*dx.y; D.z += w*dx.z*dx.z;
        OD.x += w*dx.x*dx.y; OD.y += w*dx.y*dx.z; OD.z += w*dx.x*dx.z;
        }
    void invert() {
        double frobCond;
        InvertSymMatrix3x3(D, OD, iD, iOD, frobCond);
        if(frobCond < 0.0 || frobCond > FDM_COND_MAX) { iD = 1.0; iOD = 0.0; }
        }
    Vector3D<double> apply(const Vector3D<double> &b) const {
        return Vector3D<double>(iD.x*b.x + iOD.x*b.y + iOD.z*b.z,
                                iOD.x*b.x + iD.y*b.y + iOD.y*b.z,
                                iOD.z*b.x + iOD.y*b.y + iD.z*b.z);
        }
    };

/// Q (to p->fdmQ) and P_Q (to P) from g = grad ln rho and H = grad grad ln rho.
inline void fdmFinish(GravityParticle *p, const Vector3D<double> &g,
                      const double H[6], double c, double P[6])
{
    p->fdmQ = -c*(H[0] + H[1] + H[2] + 0.5*g.lengthSquared());
    double crho = -c*p->fDensity;
    for(int k = 0; k < 6; ++k)
        P[k] = crho*H[k];
}

/// The force pass adds its accelerations straight into treeAcceleration of
/// active particles, as the SPH pressure pass does (gravity zeroed it when it
/// started; inactive particles keep the force of their last kick).
/// addFDMAcc: an FDM term da in comoving form; the kick takes f da (f = 1/a
/// for -grad Q and the face pressure, a for the pressure of e). FDM_DEBUG
/// also sums da into fdmAcc of every particle, for .aqp.
inline void addFDMAcc(GravityParticle *p, const Vector3D<double> &da,
                      double f, int activeRung)
{
    if(p->rung >= activeRung) {
        p->treeAcceleration.x += f*da.x;
        p->treeAcceleration.y += f*da.y;
        p->treeAcceleration.z += f*da.z;
        }
#ifdef FDM_DEBUG
    p->fdmAcc += da;
#endif
}

/// addGravAcc: a gravity term (the zeta term), no 1/a.
inline void addGravAcc(GravityParticle *p, const Vector3D<double> &da,
                       int activeRung)
{
    if(p->rung >= activeRung) {
        p->treeAcceleration.x += da.x;
        p->treeAcceleration.y += da.y;
        p->treeAcceleration.z += da.z;
        }
}

} // namespace

// ---------------------------------------------------------------- F1 density

int FDMDensitySmoothParams::isSmoothActive(GravityParticle *p)
{
    if(!TYPETest(p, iType))
        return 0;
    // Newton: only the particles fdmHPrep marked (fDensity = 0)
    return iHMode == 0 || p->fDensity <= 0.0;
}

/// Newton h: mark dark particles (all if bAll) by fDensity = 0 and widen the
/// search ball of the marked ones by dFac. Reduces {marked, marked without a
/// ball yet}.
void TreePiece::fdmHPrep(int bAll, double dFac, const CkCallback& cb)
{
    double n[2] = {0.0, 0.0};
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i];
        if(!TYPETest(p, TYPE_DARK))
            continue;
        if(bAll)
            p->fDensity = 0.0;
        if(p->fDensity > 0.0)
            continue;
        p->fBall *= dFac;
        n[0] += 1.0;
        if(p->fBall <= 0.0)
            n[1] += 1.0;
        }
    contribute(2*sizeof(double), n, CkReduction::sum_double, cb);
}

void FDMDensitySmoothParams::initSmoothParticle(GravityParticle *p)
{
    p->fDensity = 0.0;
}

void FDMDensitySmoothParams::fcnSmooth(GravityParticle *p, int nSmooth,
                                       pqSmoothNode *nnList)
{
    if(iHMode != 0) {
        fcnSmoothNewton(p, nSmooth, nnList);
        return;
        }
    double ih2 = invH2(p);
    double rho = 0.0;
    for(int i = 0; i < nSmooth; ++i) {
        double r2 = nnList[i].fKey*ih2;
        double m = nnList[i].p->mass;
        rho += m*KERNEL(r2, kernel);
        }
    p->fDensity = rho*M_1_PI*ih2*sqrt(ih2);
    p->fdmOmega = 1.0;
}

/// Newton for rho(h) h^3 = dTarget m on the neighbours inside the search ball
/// fBall = dFac x 2h_last. Converged inside it: fBall = 2h, fDensity and
/// fdmOmega are set. Otherwise fBall = 2h and fDensity stays 0, so
/// fdmHPrep widens the ball and the particle is redone.
/// F(h) = rho h^3 - T never decreases with h, so after nNewton Newton steps
/// (which can cycle on the kernel's piecewise F) the root is bisected in
/// [hlo, hhi]: F < 0 at 2h <= R bounds it from below (the list holds every
/// neighbour within 2h), F >= 0 at any h from above (a truncated list only
/// lowers F). F(R/2) < 0 puts the root outside the ball: the ball grows.
/// Newton stops at the last evaluated h once its step is below 1e-12 h, so
/// h, fDensity and fdmOmega come from one evaluation; a bisected h is
/// evaluated once more.
/// dW/dh = -(3 K + ar2 DK)/(pi h^4). With rho h^3 fixed, dh_i/dr = -(h/(3 rho
/// Omega)) d rho_i/dr|_h, Omega = 1 + (h/3rho) d rho/dh (iHMode 2; the gravity
/// zeta term uses it).
void FDMDensitySmoothParams::fcnSmoothNewton(GravityParticle *p, int nSmooth,
                                             pqSmoothNode *nnList)
{
    const double R = p->fBall;
    const double T = dTarget*p->mass;
    const int nNewton = 10, nMax = 100;
    double rho3 = 0.0, drho3 = 0.0;   // rho h^3, (d rho/dh) h^3 of the last evalF
    auto evalF = [&](double h, double &dF) {   // F = rho h^3 - T, dF = dF/dh
        double ih2 = 1.0/(h*h), rho = 0.0, drho = 0.0;
        for(int i = 0; i < nSmooth; ++i) {
            double ar2 = nnList[i].fKey*ih2;
            if(ar2 >= 4.0)
                continue;
            double m = nnList[i].p->mass, K = KERNEL(ar2, kernel);
            rho += m*K;
            drho -= m*(3.0*K + ar2*DKERNEL(ar2, kernel));
            }
        rho *= M_1_PI;                    // rho h^3
        drho *= M_1_PI/h;                 // (d rho/dh) h^3
        rho3 = rho;
        drho3 = drho;
        dF = drho + 3.0*rho/h;
        return rho - T;
        };
    double h = 0.5*R/dFac, hlo = 0.0, hhi = HUGE_VAL;
    int bConv = 0, bAtEval = 0;           // bAtEval: rho3, drho3 are at h
    for(int it = 0; it < nMax && !bConv; ++it) {
        double dF, F = evalF(h, dF);
        if(F >= 0.0)
            hhi = fmin(hhi, h);
        else if(2.0*h <= R)
            hlo = fmax(hlo, h);
        if(it < nNewton) {
            double dh = (dF > 0.0) ? -F/dF : 0.2*h;
            dh = fmax(-0.2*h, fmin(0.2*h, dh));
            bConv = bAtEval = fabs(dh) < 1e-12*(h + dh);
            if(!bConv)
                h += dh;
            continue;
            }
        if(hhi > 0.5*R) {                 // no upper bound inside the ball yet
            double hb = 0.5*R, dFb, Fb = evalF(hb, dFb);
            if(Fb < 0.0) {                // root outside: uniform-rho estimate
                h = fmin(hhi, hb*cbrt(T/(Fb + T)));
                break;
                }
            hhi = hb;
            }
        h = 0.5*(hlo + hhi);
        bConv = hhi - hlo < 1e-12*h;
        }
    p->fBall = 2.0*h;
    if(!bConv || 2.0*h > R)
        return;                           // fDensity stays 0: redo
    if(!bAtEval) {                        // bisected: h not evaluated yet
        double dF;
        evalF(h, dF);
        }
    const double ih3 = 1.0/(h*h*h);
    const double rho = rho3*ih3;
    const double drho = drho3*ih3;
    p->fDensity = rho;
    p->fdmOmega = 1.0;
    if(iHMode == 2)
        p->fdmOmega = 1.0 + h/(3.0*rho)*drho;
}

// ------------------------------------------------------------ F2 grad ln rho

int FDMGradSmoothParams::isSmoothActive(GravityParticle *p)
{
    return TYPETest(p, iType);
}

void FDMGradSmoothParams::fcnSmooth(GravityParticle *p, int nSmooth,
                                    pqSmoothNode *nnList)
{
    const double rhoi = p->fDensity;
    const double powif = powFacQ(rhoi, dFacQf);
    const double ih2 = invH2(p);
    const double fNorm1 = fdmNorm1(ih2);

    // Linear-corrected gradient of ln rho; the force pass differentiates it again.
    FDMCorr M;
    Vector3D<double> b(0.0);
    Vector3D<double> bv[3] = {Vector3D<double>(0.0), Vector3D<double>(0.0),
                              Vector3D<double>(0.0)};
    const double lnrhoi = log(rhoi);
    const double hp = 0.5*p->fBall;
    double psi = 0.0;                     // bZeta: p's own sum
    for(int i = 0; i < nSmooth; ++i) {
        GravityParticle *q = nnList[i].p;
        const Vector3D<double> &dx = nnList[i].dx;
        double rs1 = DKERNEL(nnList[i].fKey*ih2, kernel)*fNorm1;
        double V = fdmVolume(q, powif, dFacQf);
        M.add(V, rs1, dx);
        b += (V*(log(q->fDensity) - lnrhoi)*rs1)*dx;
        if(bVelGrad) {
            Vector3D<double> dv = q->velocity - p->velocity;
            bv[0] += (V*dv.x*rs1)*dx;
            bv[1] += (V*dv.y*rs1)*dx;
            bv[2] += (V*dv.z*rs1)*dx;
            }
        if(bZeta && q != p) {
            const double r = sqrt(nnList[i].fKey);
            const double twoh = hp + 0.5*q->fBall;     // eps_p + eps_q
            if(r < twoh) {
                const double dih = 2.0/twoh, u = r*dih;
                const double D = (u < 1.0)
                    ? 1.4 + u*u*(-2.0 + u*u*(1.5 - 0.6*u))
                    : 1.6 + u*u*(-4.0 + u*(4.0 + u*(-1.5 + 0.2*u)));
                const double c = 0.5*dih*dih*D;        // -d phi/d twoh
                psi += q->mass*c;
                // q's half, if q's gather misses p (the walk's own test)
                if(nnList[i].fKey > q->fBall*q->fBall*(1.0 + RESMOOTH_SEARCH_EPS))
                    atomicAdd(q->fdmZeta, p->mass*c);
                }
            }
        }
    if(bZeta)
        atomicAdd(p->fdmZeta, psi);
    M.invert();
    p->fdmGrad = M.apply(b);
    if(bVelGrad) {
        // corrected grad v_x, grad v_y, grad v_z; keep the symmetric part
        // (only dx.grad v.dx enters the pair reconstruction)
        Vector3D<double> gx = M.apply(bv[0]), gy = M.apply(bv[1]),
            gz = M.apply(bv[2]);
        p->fdmDvD = Vector3D<double>(gx.x, gy.y, gz.z);
        p->fdmDvOD = Vector3D<double>(0.5*(gx.y + gy.x), 0.5*(gy.z + gz.y),
                                      0.5*(gx.z + gz.x));
        }
}

// --------------------------------------------------------------- force pass

int FDMForceSmoothParams::isSmoothActive(GravityParticle *p)
{
    return TYPETest(p, iType);
}

void FDMForceSmoothParams::initSmoothParticle(GravityParticle *p)
{
    p->fdmEDot = 0.0;
#ifdef FDM_DEBUG
    p->fdmAcc = 0.0;
#endif
}

void FDMForceSmoothParams::initTreeParticle(GravityParticle *p)
{
    p->fdmEDot = 0.0;
#ifdef FDM_DEBUG
    p->fdmAcc = 0.0;
#endif
}

/// A cached copy collects only the contributions; its owner's
/// treeAcceleration already holds gravity.
void FDMForceSmoothParams::initSmoothCache(GravityParticle *p)
{
    if(p->rung >= activeRung)
        p->treeAcceleration = 0.0;
    p->fdmEDot = 0.0;
#ifdef FDM_DEBUG
    p->fdmAcc = 0.0;
#endif
}

void FDMForceSmoothParams::combSmoothCache(GravityParticle *p1,
                                           ExternalSmoothParticle *p2)
{
    if(p1->rung >= activeRung)
        p1->treeAcceleration += p2->treeAcceleration;
    p1->fdmEDot += p2->fdmEDot;
#ifdef FDM_DEBUG
    p1->fdmAcc += p2->fdmAcc;
#endif
}

/// Force pass. bFDMDiss, after Hopkins (2019) Secs. 2.7-2.8 in SPH form, in
/// the stress loop: on approaching
/// pairs (w = v_pq.dx/r < 0) a face pressure q = alpha rho_bar c |w|/2
/// (alpha = dFDMDissAlpha, 1 is Rusanov),
/// w taken from the slope-limited linear reconstruction of v to the pair
/// midpoint,
/// c = (hbar/m) min(1/r_h, k_est), k_est = max(|g_p|, |g_q|, sqrt(K)), capped
/// at psi (hbar^2/4m^2) rho_bar K, psi = dFDMDissCap, with K = |g_p - g_q|/r_h
/// the curvature of ln rho along the pair: the dissipation vanishes where the
/// quantum stress does. r_h = max(r, h_p): the gradients are kernel averages
/// over h, so a pair closer than h_p gives no larger curvature or wavenumber. p applies q/(rho_p rho_q) grad W(h_p) to itself and,
/// opposite, to q (q's loop adds the h_q half): momentum exact. The kinetic
/// energy removed goes half to each particle's e. e acts as the pressure
/// P_e = (2/3) rho e; p applies its own term with its PdV work into its e,
/// so K + sum m e is conserved by both parts. Velocities are the half-step
/// ones of the kick-drift-kick.
/// Comoving runs: the same method on the physical flow. The velocity jump and
/// its gradients include the Hubble flow (v + H a^2 x is a times the physical
/// velocity, v canonical); q then scales as a^-5, like P_Q, so its force
/// takes 1/a. e is physical, as the gas u: its pressure force takes a (the
/// gas aFac), the dissipated power a^-4, its PdV a^-2 on the peculiar part;
/// the Hubble part is the sink de/dt = -3H P_e/rho = -2He, as the gas
/// -3H P/rho. The kick advances e with the physical dt.
void FDMForceSmoothParams::fcnSmooth(GravityParticle *p, int nSmooth,
                                     pqSmoothNode *nnList)
{
    const double rhoi = p->fDensity;
    const double powif = powFacQ(rhoi, dFacQf);
    const double ih2 = invH2(p);
    const double fNorm1 = fdmNorm1(ih2);
    const Vector3D<double> gi = p->fdmGrad;
    const double ia = 1.0/a;

    // Corrected gradient of g = grad ln rho (the neighbours' g are final
    // after the grad pass): B_ab = sum V_j (g_j - g_i)_b (grad W)_a; for
    // linear g, B = M K^T with K_bc = d_c g_b, so d_c g_b = (C B)_cb.
    // The same M corrects the force below.
    FDMCorr M;
    double B[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
    // rs1 and rho_q^(1-f) per neighbour, for the second loop
    static thread_local std::vector<double> nbrBuf;
    if(nbrBuf.size() < 2*(size_t)nSmooth)
        nbrBuf.resize(2*(size_t)nSmooth);
    double *rs1s = nbrBuf.data(), *rhoqf = rs1s + nSmooth;
    for(int i = 0; i < nSmooth; ++i) {
        GravityParticle *q = nnList[i].p;
        const Vector3D<double> &dx = nnList[i].dx;
        double rs1 = DKERNEL(nnList[i].fKey*ih2, kernel)*fNorm1;
        double sq = powFacQ(q->fDensity, 1.0 - dFacQf);
        double V = q->mass/(powif*sq);    // fdmVolume
        rs1s[i] = rs1;
        rhoqf[i] = sq;
        M.add(V, rs1, dx);
        Vector3D<double> dg = q->fdmGrad - gi;
        double s = V*rs1;
        double gw[3] = {s*dx.x, s*dx.y, s*dx.z};
        double dgv[3] = {dg.x, dg.y, dg.z};
        for(int ia = 0; ia < 3; ++ia)
            for(int ib = 0; ib < 3; ++ib)
                B[ia][ib] += gw[ia]*dgv[ib];
        }
    M.invert();
    const double C[3][3] = {{M.iD.x, M.iOD.x, M.iOD.z},
                            {M.iOD.x, M.iD.y, M.iOD.y},
                            {M.iOD.z, M.iOD.y, M.iD.z}};
    double K[3][3];
    for(int ic = 0; ic < 3; ++ic)
        for(int ib = 0; ib < 3; ++ib)
            K[ic][ib] = C[ic][0]*B[0][ib] + C[ic][1]*B[1][ib]
                + C[ic][2]*B[2][ib];
    double Hl[6] = {K[0][0], K[1][1], K[2][2], 0.5*(K[0][1] + K[1][0]),
                    0.5*(K[1][2] + K[2][1]), 0.5*(K[0][2] + K[2][0])};
    double P[6];
    fdmFinish(p, gi, Hl, dHbar2Over4M2, P);

    // Pair-wise divergence of P_Q: p applies its own stress term with h_p
    // to itself and to each neighbour; the neighbours' loops add theirs.
    // a_i = -sum_j m_j [P_i G_ij(h_i) + P_j G_ij(h_j)]/(rho^(1+f) rho^(1-f)),
    // G = C grad W: momentum and angular momentum conserving.
    // bDiss adds the face dissipation and the pressure of e to the same loop
    // (see the comment above this function).
    const double powip = powFacQ(rhoi, 1.0 + dFacQf);
    const double psi = dDissCap;
    const double vFac = ia*ia;           // canonical v to dx/dt
    const double wFac = vFac*vFac;       // dissipated power to physical
    const double Ha2 = H*a*a;            // Hubble flow in canonical units
    const Vector3D<double> hD(Ha2);      // its gradient, H a^2 I
    const double gil = gi.length();
    const double hp = 0.5*p->fBall;
    const double Peo = (2.0/3.0)*p->fdmE/rhoi; // P_e/rho^2
    if(bDiss)
        p->fdmEDot -= 2.0*H*p->fdmE;     // Hubble cooling of e
    // gravity zeta term: zeta_p from psi of the grad pass; p's own-kernel half,
    // to p and (opposite) to q
    const double zp = bZeta
        ? p->fdmZeta*(0.5*p->fBall/(3.0*rhoi*p->fdmOmega)) : 0.0;
    for(int i = 0; i < nSmooth; ++i) {
        GravityParticle *q = nnList[i].p;
        if(q == p)
            continue;
        const Vector3D<double> &dx = nnList[i].dx;
        double rs1 = rs1s[i];
        Vector3D<double> G = M.apply(rs1*dx);
        Vector3D<double> PG(P[0]*G.x + P[3]*G.y + P[5]*G.z,
                            P[3]*G.x + P[1]*G.y + P[4]*G.z,
                            P[5]*G.x + P[4]*G.y + P[2]*G.z);
        double igD = 1.0/(powip*rhoqf[i]);
        addFDMAcc(p, (-q->mass*igD)*PG, ia, activeRung);
        addFDMAcc(q, (p->mass*igD)*PG, ia, activeRung);
        if(bZeta) {
            Vector3D<double> Gz = (zp*rs1)*dx;
            addGravAcc(p, q->mass*Gz, activeRung);
            addGravAcc(q, (-p->mass)*Gz, activeRung);
            }
        if(!bDiss)
            continue;
        Vector3D<double> Gw = rs1*dx;     // plain grad W: central pair force
        Vector3D<double> dv = p->velocity - q->velocity;
        double vG = rs1*dot(dv, dx);      // peculiar, for the PdV of e
        Vector3D<double> dvH = dv + Ha2*dx;
        double vdx = dot(dvH, dx);        // with the Hubble flow
        if(vdx < 0.0) {
            double vGH = rs1*vdx;         // > 0 (rs1 <= 0)
            double r = sqrt(nnList[i].fKey);
            // the jump the dissipation acts on: slope-limited linear
            // reconstruction to the pair midpoint (SlopeLimiter.h,
            // dx = x_p - x_q); a linear velocity field gives no dissipation
            Vector3D<double> recP = -gradDotDx(p->fdmDvD + hD, p->fdmDvOD,
                                               dx);
            Vector3D<double> recQ = gradDotDx(q->fdmDvD + hD, q->fdmDvOD, dx);
            double vj = dot(reconstructDiff(dvH, recP, recQ, dx), dx);
            limitOvershoot(vj, vdx);
            double rh = fmax(r, hp);
            double K = (gi - q->fdmGrad).length()/rh;
            double kest = fmax(fmax(gil, q->fdmGrad.length()), sqrt(K));
            double c = dHbarOverM*fmin(1.0/rh, kest);
            double rhob = 0.5*(rhoi + q->fDensity);
            double qd = fmin(0.5*dDissAlpha*rhob*c*(-vj/r),
                             psi*dHbar2Over4M2*rhob*K);
            double Pi = qd/(rhoi*q->fDensity);
            addFDMAcc(p, (-q->mass*Pi)*Gw, ia, activeRung);
            addFDMAcc(q, (p->mass*Pi)*Gw, ia, activeRung);
            p->fdmEDot += 0.5*q->mass*Pi*vGH*wFac;
            q->fdmEDot += 0.5*p->mass*Pi*vGH*wFac;
            }
        addFDMAcc(p, (-q->mass*Peo)*Gw, a, activeRung);
        addFDMAcc(q, (p->mass*Peo)*Gw, a, activeRung);
        p->fdmEDot += q->mass*Peo*vG*vFac;
        }
}

#endif /* FDM */
