/*
 * This file contains inline utility functions and function declarations needed
 * for SPH
 * 
 * Based on the physics modules implemented by James Wadsley in GASOLINE.
 * Implemented by Tom Quinn in ChaNGa and refactored by Isaac Backus
 * Oct 14, 2016
 */
#ifndef SPHUTILS_H
#define SPHUTILS_H

// Include Sph.h for possible macro definitions in there
#include "Sph.h"
#include "SimdUtils.h"

/**
 * Inverting of a symmetric matrix and calculation of condition number, used for linear gradient correction.
 */

inline void InvertSymMatrix3x3(
    Vector3D<double> D,Vector3D<double> OD,
    Vector3D<double>& iD, Vector3D<double>& iOD,double& frobCond) {

    const double m11 = D.x;
    const double m22 = D.y;
    const double m33 = D.z;
    const double m12 = OD.x;
    const double m23 = OD.y;
    const double m13 = OD.z;

    const double det = m11 * (m22 * m33 - m23 * m23)
                     - m12 * (m12 * m33 - m23 * m13)
                     + m13 * (m12 * m23 - m22 * m13);

    if (det == 0.0) {
        // Matrix not invertible; signal caller to fall back to regular SPH.
        iD = 0.0;
        iOD = 0.0;
        frobCond = -1.0;
        return;
    }
    double idet = 1.0 / det;
    const double norm = D.x*D.x + D.y*D.y + D.z*D.z +
                            2*(OD.x*OD.x + OD.y*OD.y + OD.z*OD.z);

    iD.x = (m22 * m33 - m23 * m23) * idet;
    iD.y = (m11 * m33 - m13 * m13) * idet;
    iD.z = (m11 * m22 - m12 * m12) * idet;
    iOD.x = (m13 * m23 - m12 * m33) * idet;
    iOD.y = (m12 * m13 - m11 * m23) * idet;
    iOD.z = (m12 * m23 - m13 * m22) * idet;

    const double inorm = iD.x*iD.x + iD.y*iD.y + iD.z*iD.z +
                            2*(iOD.x*iOD.x + iOD.y*iOD.y + iOD.z*iOD.z);
    frobCond = sqrt(norm*inorm);
}

/**
 * Largest eigenvalue of C S, used for the ISPH stiffness time step. C is the
 * linear correction matrix (D = xx,yy,zz; OD = xy,yz,zx as in
 * InvertSymMatrix3x3), symmetric positive definite, and S is symmetric
 * (S[0..5] = xx,yy,zz,xy,yz,zx). C S then has real eigenvalues, those of the
 * symmetric L^T S L with C = L L^T (Cholesky), taken in closed form (Smith
 * 1961). If C is not positive definite, fall back on the bound |C|_F |S|_F.
 */
inline double maxEigCS(const Vector3D<double> &D, const Vector3D<double> &OD,
                       const double S[6]) {
    const double C[3][3] = {{D.x, OD.x, OD.z}, {OD.x, D.y, OD.y}, {OD.z, OD.y, D.z}};
    const double Sm[3][3] = {{S[0], S[3], S[5]}, {S[3], S[1], S[4]}, {S[5], S[4], S[2]}};
    double L[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
    double d1 = 0.0, d2 = 0.0;
    if (C[0][0] > 0.0) {
        L[0][0] = sqrt(C[0][0]);
        L[1][0] = C[1][0]/L[0][0];
        L[2][0] = C[2][0]/L[0][0];
        d1 = C[1][1] - L[1][0]*L[1][0];
        if (d1 > 0.0) {
            L[1][1] = sqrt(d1);
            L[2][1] = (C[2][1] - L[2][0]*L[1][0])/L[1][1];
            d2 = C[2][2] - L[2][0]*L[2][0] - L[2][1]*L[2][1];
        }
    }
    if (!(C[0][0] > 0.0 && d1 > 0.0 && d2 > 0.0)) {
        double c2 = 0.0, s2 = 0.0;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) { c2 += C[i][j]*C[i][j]; s2 += Sm[i][j]*Sm[i][j]; }
        return sqrt(c2*s2);
    }
    L[2][2] = sqrt(d2);
    double B[3][3], A[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            B[i][j] = Sm[i][0]*L[0][j] + Sm[i][1]*L[1][j] + Sm[i][2]*L[2][j];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            A[i][j] = L[0][i]*B[0][j] + L[1][i]*B[1][j] + L[2][i]*B[2][j];
    const double p1 = A[0][1]*A[0][1] + A[0][2]*A[0][2] + A[1][2]*A[1][2];
    const double tr = (A[0][0] + A[1][1] + A[2][2])/3.0;
    if (p1 <= 0.0) return fmax(A[0][0], fmax(A[1][1], A[2][2]));
    double a0 = A[0][0] - tr, a1 = A[1][1] - tr, a2 = A[2][2] - tr;
    const double pp = sqrt((a0*a0 + a1*a1 + a2*a2 + 2.0*p1)/6.0);
    const double b01 = A[0][1]/pp, b02 = A[0][2]/pp, b12 = A[1][2]/pp;
    a0 /= pp; a1 /= pp; a2 /= pp;
    double r = 0.5*(a0*(a1*a2 - b12*b12) - b01*(b01*a2 - b12*b02) + b02*(b01*b12 - a1*b02));
    r = fmin(1.0, fmax(-1.0, r));
    return tr + 2.0*pp*cos(acos(r)/3.0);
}




/**
 * @brief rhoDivv can be used for switching between using gdforce and not
 * @return b if gdforce is compiled, otherwise return a
 */
inline double rhoDivv(const double a, const double b) {
#ifdef GDFORCE
    return b;
#else
    return a;
#endif
}

/// The scalar function f (e.g. exp) of each lane of x, so that every lane
/// gets the scalar result.
template <class T, class F>
SIMD_INLINE T laneApply(const T &x, F f)
{
    return laneGen<T>([&](int l) { return f(laneAt(x, l)); });
}

/// powFacQ of each lane of x.
template <class T>
SIMD_INLINE T powFacQV(const T &x, double e)
{
    if (e == 0.0) return T(1.0);
    if (e == 1.0) return x;
    if (e == 2.0) return x*x;
    if (e == 0.5) return sqrt(x);
    if (e == 1.5) return x*sqrt(x);
    if (e == 0.25) return sqrt(sqrt(x));
    if (e == 0.75) return sqrt(x*sqrt(x));
    if (e == 1.25) return x*sqrt(sqrt(x));
    return laneApply(x, [e](double v) { return pow(v, e); });
}

/// The density rho_p^(1-sigma) rho_q^sigma of the volume weight sigma
/// (eq. 12): rho_p for sigma = 0, exactly rho_q for sigma = 1.  Each argument
/// is a double or has one value per SIMD lane.
template <class TP, class TQ>
SIMD_INLINE auto densitySigma(const TP &rhoP, const TQ &rhoQ, double sigma)
{
    return powFacQV(rhoP, 1.0 - sigma)*powFacQV(rhoQ, sigma);
}

/// The volume of the neighbour q seen from p with the volume weight sigma
/// (eq. 12), V_sigma,qp = m_q/(rho_p^(1-sigma) rho_q^sigma): m_q/rho_p for
/// sigma = 0, m_q/rho_q for sigma = 1.  Each argument is a double or has one
/// value per SIMD lane.
template <class TM, class TP, class TQ>
SIMD_INLINE auto volumeSigma(const TM &mq, const TP &rhoP, const TQ &rhoQ,
                             double sigma)
{
    return mq/densitySigma(rhoP, rhoQ, sigma);
}

#ifdef CORRPARTITION
/// The partition sums of CorrPartition on the lanes of T (one neighbour q
/// per lane, mass 0 in the lanes that add nothing); addTo() adds them to a
/// CorrPartition.
template <class T>
struct CorrPartitionLanes {
    T Q0 = 0.0, Q0c = 0.0, Q1x = 0.0, Q1y = 0.0, Q1z = 0.0, Q0b = 0.0;

    /// mass and rhoQq are q's mass and fDensityQ, rhoQp p's fDensityQ.
    SIMD_INLINE void accum(const T &mass, const T &rhoQq, double rhoQp,
                           const T &rs, const T &dx_h, const T &dy_h,
                           const T &dz_h, double sigma, double sigmaLim) {
        const T mq = volumeSigma(mass, rhoQp, rhoQq, 1.0);
        Q0  += volumeSigma(mass, rhoQp, rhoQq, sigma)    * rs;
        Q0c += volumeSigma(mass, rhoQp, rhoQq, sigmaLim) * rs;
        Q1x -= mq * rs * dx_h;
        Q1y -= mq * rs * dy_h;
        Q1z -= mq * rs * dz_h;
        Q0b += mq * rs;
    }
    SIMD_INLINE void add(const CorrPartitionLanes &t) {
        Q0 += t.Q0; Q0c += t.Q0c; Q1x += t.Q1x; Q1y += t.Q1y; Q1z += t.Q1z;
        Q0b += t.Q0b;
    }
    void addTo(CorrPartition &c) const {
        c.Q0 += laneSum(Q0); c.Q0c += laneSum(Q0c);
        c.Q1x += laneSum(Q1x); c.Q1y += laneSum(Q1y); c.Q1z += laneSum(Q1z);
        c.Q0b += laneSum(Q0b);
    }
};
#endif

/// The loop invariants of the centre p of a pressure face: the particle
/// whose h, kernel normalisation and per-particle terms the face uses.
struct PressFaceCentre {
    GravityParticle *p;
    double ph, ih2, fNorm, fNorm1, vFac;
    double phCour;              ///< Courant length h_p/faceOpFac(p)
    double fDivvC;              ///< p's partition factor (1 without CORRPARTITION)
    double P;                   ///< p's pressure
#ifdef CORRPARTITION
    CorrPartition *cpa;         ///< p's partition sums (own faces), or NULL
#endif
    double *S;                  ///< p's stiffness sums (own faces), or NULL
#ifdef PHYSVISC
    Vector3D<double> tauD, tauOD; ///< p's viscous stress (xx,yy,zz; xy,yz,zx)
    double dtPhysVisc;          ///< p's viscous diffusion time step
#endif
#ifdef MHD
    Vector3D<double> BField;    ///< p's physical B
    double B2;
    double ch;                  ///< p's cleaning speed / a
    double vMag;                ///< p's signal speed of the linear resistivity
    double Bfac;                ///< p's tensile correction factor
    double dtClean;             ///< p's cleaning wave time step
#endif
};

/// The neighbour side of pressure faces: one neighbour q (T = double) or one
/// per SIMD lane (T = SimdDouble).  With the one-sided kernel q's matrix and
/// pressure weighting do not enter the face, so they are not loaded (q's
/// matrix only for SPIN's entropy condition).
template <class T>
struct PressFaceQ {
    T fDist2;
    Vector3D<T> dx;             ///< x_p - x_q
    T mass;                     ///< 0 in the padding lanes
    T fDensity, vSig;
#if defined(CHECKQUALITY) || defined(SPIN) || defined(DIFFUSIONPRICE) \
    || defined(HYPCOND)
    T fBall;
#endif
#ifdef HYPCOND
    T c;
#endif
#ifdef FEEDBACKDIFFLIMIT
    T fTimeCoolIsOffUntil;
#endif
#ifdef SPIN
    Vector3D<T> LerrPred;
#ifdef ISPH
    Vector3D<T> IgrD, IgrOD;
#endif
#endif
#if (defined(DIFFUSION) && !defined(NODIFFUSIONTHERMAL)) \
    || defined(CORRPARTITION_ENTROPY_CLEANING)
    T uPred;
#endif
#ifdef CORRPARTITION
    T fDensityQ;
#endif
#ifdef CORRPARTITION_AV
    T S;                        ///< the switch (CullenAlpha)
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
    T sErrPred;
#endif
    Vector3D<T> vPred;
#ifdef RECONSTRUCTION
    Vector3D<T> dvdxD, dvdxOD;
#ifdef DIFFUSIONPRICE
    Vector3D<T> dudxD;
#endif
#ifdef MHD
    Vector3D<T> dBdxD, dBdxUOD, dBdxLOD;
#endif
#endif
#ifdef DIFFUSION
    T diff, fMetals, fMFracOxygen, fMFracIron;
#ifdef SUPERBUBBLE
    T fThermalCond;
#endif
#endif
#ifdef MHD
    Vector3D<T> BPred;
#endif
#if defined(MHD) || defined(DIFFUSIONPRICE)
    T PoverRho2;                ///< for q's tensile correction and vsig
#endif
};

/// What one pressure face adds to its centre p, or the sum over p's faces.
/// acc, fDivv_PdV, divB and E0 are subtracted from p's, the rest added.
template <class T>
struct PressTermsP {
    Vector3D<T> acc;
    T PdV, uDotPdV, uDotAV, uDotDiff;
#ifdef DIFFUSION
    T fMetalsDot, fMFracOxygenDot, fMFracIronDot;
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
    T fDivv_PdV;
#endif
#ifdef CORRPARTITION
    CorrPartitionLanes<T> cpa;  ///< p's partition sums (zero unless c.cpa is set)
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
    T duErrDot;
#endif
#ifdef HYPCOND
    Vector3D<T> QCondTarget;    ///< p's -kappa grad u (p's own faces only)
#endif
#ifdef CHECKQUALITY
    T E0;
#endif
#ifdef SPIN
    Vector3D<T> LerrDot;
#endif
#ifdef MHD
    Vector3D<T> BDot, curlB;
    T BCleanDot, divB;
#endif
#ifdef ISPH_STIFF_DT
    T S[6];                     ///< stiffness sums (zero unless c.S is set)
#endif
};

/// What one pressure face adds to its neighbour q (the terms with p's
/// pressure weighting are those of p's own face; see pressureFaceV).
/// The acceleration is added to treeAcceleration.
template <class T>
struct PressTermsQ {
    Vector3D<T> acc;
    T PdV, uDotDiff;
#ifdef DIFFUSION
    T fMetalsDot, fMFracOxygenDot, fMFracIronDot;
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
    T duErrDot;
#endif
#ifdef CHECKQUALITY
    T E0;
#endif
#ifdef SPIN
    Vector3D<T> LerrDot;
#endif
#ifdef MHD
    Vector3D<T> BDot;
#endif
};

#endif // SPHUTILS_H
