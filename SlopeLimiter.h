/*
 * Slope limiters and pairwise linear reconstruction for RECONSTRUCTION.
 *
 * The reconstruction replaces the raw pairwise difference dQ = Q_p - Q_q by a
 * limited midpoint-extrapolated difference
 *
 *     dQrec = dQ + 0.5*phi(A)*(recP - recQ)
 *
 * where recP = -(grad Q)_p . dx and recQ = +(grad Q)_q . dx are the two
 * one-sided extrapolations to the pair midpoint (dx = x_p - x_q), A is the
 * ratio of the two, and phi is the slope limiter selected at compile time.
 *
 * Two ways to limit a vector field:
 *   reconstructDiff()              one limiter from the slopes projected on dx.
 *                                  For the velocity, where only dv.dx enters.
 *   reconstructDiffComponentwise() one limiter per component.  For B, where
 *                                  every component enters; the dx projection
 *                                  vanishes for a transverse jump and would
 *                                  switch the reconstruction off there.
 *
 * To add a field: build its recP/recQ with the matching gradDotDx() overload,
 * call one of the two above, then limitOvershoot() against the raw difference.
 * To add a limiter: add one branch to slopeLimiter().  No call site changes.
 */
#ifndef SLOPELIMITER_H
#define SLOPELIMITER_H

#include <math.h>
#include <float.h>
#include "Vector3D.h"
#include "SimdUtils.h"

/* Available limiters */
#define SLOPELIM_NONE     0
#define SLOPELIM_VANLEER  1
#define SLOPELIM_MINMOD   2
#define SLOPELIM_MC       3

#ifndef RECONSTRUCTION_LIMITER
#define RECONSTRUCTION_LIMITER SLOPELIM_MINMOD
#endif

/* Guard against division by (near) zero slopes */
inline double reconEps() { return sqrt(FLT_MIN); }

/**
 * @brief Slope limiter phi(A).
 *
 * A is the ratio of the p-side to the q-side slope:
 *   A < 0  -> local extremum, no reconstruction (phi = 0)
 *   A = 1  -> locally linear, full reconstruction (phi = 1)
 *
 * All limiters are normalised to phi(1) = 1 and clipped to [0,1].
 *
 * NOTE: phi here multiplies the AVERAGE of the two projected slopes, not one
 * one-sided slope, so p<->q invariance requires phi(A) = phi(1/A).  A
 * classical limiter phi_c is converted by phi(A) = 2*phi_c(A)/(1+A).  After
 * that conversion and the clip, superbee is identical to MC.
 *
 * T is double or SimdDouble.  MINMOD and MC give phi = 0 for A <= 0 through
 * Ap = 0, so no lane divides by 1 + A <= 0.
 */
template <class T>
inline T slopeLimiter(T A)
{
#if RECONSTRUCTION_LIMITER == SLOPELIM_NONE
    return T(1.0);
#elif RECONSTRUCTION_LIMITER == SLOPELIM_VANLEER
    /* van Leer harmonic limiter, phi = 4A/(1+A)^2 */
    return vmax(T(0.0), vmin(T(1.0), (4.0*A + reconEps())
                                     /((1.0 + A)*(1.0 + A) + reconEps())));
#elif RECONSTRUCTION_LIMITER == SLOPELIM_MINMOD
    const T Ap = select(A > 0.0, A, T(0.0));
    return vmin(T(1.0), 2.0*vmin(T(1.0), Ap)/(1.0 + Ap));
#elif RECONSTRUCTION_LIMITER == SLOPELIM_MC
    /* monotonised central */
    const T Ap = select(A > 0.0, A, T(0.0));
    return vmin(T(1.0), 2.0*vmin(0.5*(1.0 + Ap), vmin(T(2.0), 2.0*Ap))
                        /(1.0 + Ap));
#else
#error "Unknown RECONSTRUCTION_LIMITER"
#endif
}

/**
 * @brief Ratio of the p-side to the q-side slope, with a zero-slope guard.
 *
 * A vanishing denominator means the q-side gradient has no component along
 * dx, in which case there is nothing to reconstruct and phi(0) = 0 returns
 * the raw difference.
 */
template <class T>
inline T slopeRatio(T num, T den)
{
    const auto ok = fabs(den) > reconEps();
    return select(ok, num/select(ok, den, T(1.0)), T(0.0));
}

/**
 * @brief M.dx for a symmetric tensor held as diagonal D and off-diagonal OD.
 *
 * OD.x = M_xy = M_yx, OD.y = M_yz = M_zy, OD.z = M_xz = M_zx.
 * This is the storage used for the velocity strain tensor dvdxD/dvdxOD.
 * M and T are double or SimdDouble (a per-lane tensor or dx).
 */
template <class M, class T>
inline Vector3D<T> gradDotDx(const Vector3D<M> &D,
                             const Vector3D<M> &OD,
                             const Vector3D<T> &dx)
{
    return Vector3D<T>(dx.x*D.x  + dx.y*OD.x + dx.z*OD.z,
                       dx.x*OD.x + dx.y*D.y  + dx.z*OD.y,
                       dx.x*OD.z + dx.y*OD.y + dx.z*D.z);
}

/**
 * @brief M.dx for a full tensor M_ij = dQ_i/dx_j held as D, UOD, LOD:
 *
 *     M = [[ D.x  , UOD.x, LOD.x ],
 *          [ UOD.y,  D.y , LOD.y ],
 *          [ UOD.z, LOD.z,  D.z  ]]
 *
 * This is the storage used for the magnetic field gradients
 * dBdxD/dBdxUOD/dBdxLOD.
 */
template <class M, class T>
inline Vector3D<T> gradDotDx(const Vector3D<M> &D,
                             const Vector3D<M> &UOD,
                             const Vector3D<M> &LOD,
                             const Vector3D<T> &dx)
{
    return Vector3D<T>(dx.x*D.x   + dx.y*UOD.x + dx.z*LOD.x,
                       dx.x*UOD.y + dx.y*D.y   + dx.z*LOD.y,
                       dx.x*UOD.z + dx.y*LOD.z + dx.z*D.z);
}

/** @brief grad.dx for a scalar field. */
template <class M, class T>
inline T gradDotDx(const Vector3D<M> &g, const Vector3D<T> &dx)
{
    return dot(g, dx);
}

/* Projection of an extrapolated value onto dx, used to form the slope ratio.
 * Scalar extrapolations are already projected. */
template <class T>
inline T reconProject(T s, const Vector3D<T> &) { return s; }
template <class T>
inline T reconProject(const Vector3D<T> &v, const Vector3D<T> &dx)
{
    return dot(v, dx);
}

/**
 * @brief The slope limiter for a single field: phi(A).
 *
 * projP/projQ are recP/recQ projected on dx (a scalar extrapolation is already
 * projected, so pass it directly).
 */
template <class T>
inline T reconLimiter(T projP, T projQ)
{
    return slopeLimiter(slopeRatio(-projP, projQ));
}

/**
 * @brief Limited pairwise reconstruction of a field difference, with one
 * limiter taken from the slopes projected on dx.
 *
 * @param dQ    raw difference Q_p - Q_q
 * @param recP  p-side extrapolation, -(grad Q)_p . dx
 * @param recQ  q-side extrapolation, +(grad Q)_q . dx
 * @param dx    x_p - x_q
 *
 * Works for scalar (T) and vector (Vector3D<T>) fields, T = double or
 * SimdDouble.
 */
template <typename F, typename T>
inline F reconstructDiff(const F &dQ, const F &recP, const F &recQ,
                         const Vector3D<T> &dx)
{
    const T limiter = reconLimiter(reconProject(recP, dx),
                                   reconProject(recQ, dx));
    return dQ + (0.5*limiter)*(recP - recQ);
}

/**
 * @brief Limited pairwise reconstruction of a vector difference, with each
 * component limited by its own slope ratio.
 *
 * Arguments as for reconstructDiff(); dx is not needed since each component's
 * extrapolation is already a scalar along dx.
 */
template <class T>
inline Vector3D<T> reconstructDiffComponentwise(const Vector3D<T> &dQ,
                                                const Vector3D<T> &recP,
                                                const Vector3D<T> &recQ)
{
    return Vector3D<T>(
        dQ.x + 0.5*reconLimiter(recP.x, recQ.x)*(recP.x - recQ.x),
        dQ.y + 0.5*reconLimiter(recP.y, recQ.y)*(recP.y - recQ.y),
        dQ.z + 0.5*reconLimiter(recP.z, recQ.z)*(recP.z - recQ.z));
}

/*
 * Reconstruction guards: the reconstructed difference must not flip sign
 * relative to the raw difference, and must not exceed it in magnitude.
 *
 * The sign is restored by REFLECTION, not by zeroing, and deliberately so for
 * every field -- u and B as well as the velocity, where the older code zeroed
 * the reconstructed jump instead.  A sign flip means the pair straddles an
 * extremum, which is where the dissipation is needed; zeroing there switches it
 * off exactly at shocks and contacts.  Reflection keeps it on, and the
 * magnitude clamp against the raw difference keeps it bounded.
 *
 * T is double or SimdDouble.
 */
template <class T>
inline void matchSign(T &x, const T &ref)
{
    x = select(x*ref < 0.0, -x, x);
}

template <class T>
inline void clampMagnitude(T &x, const T &ref)
{
    x = select(x*x > ref*ref, ref, x);
}

template <class T>
inline void limitOvershoot(T &x, const T &ref)
{
    matchSign(x, ref);
    clampMagnitude(x, ref);
}

template <class T>
inline void matchSign(Vector3D<T> &x, const Vector3D<T> &ref)
{
    matchSign(x.x, ref.x);
    matchSign(x.y, ref.y);
    matchSign(x.z, ref.z);
}

template <class T>
inline void clampMagnitude(Vector3D<T> &x, const Vector3D<T> &ref)
{
    clampMagnitude(x.x, ref.x);
    clampMagnitude(x.y, ref.y);
    clampMagnitude(x.z, ref.z);
}

template <class T>
inline void limitOvershoot(Vector3D<T> &x, const Vector3D<T> &ref)
{
    limitOvershoot(x.x, ref.x);
    limitOvershoot(x.y, ref.y);
    limitOvershoot(x.z, ref.z);
}

#endif //SLOPELIMITER_H
