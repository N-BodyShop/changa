/*
 * Choice of evolved magnetic variable.
 *
 * The magnetic field is evolved as W = B*rho^-n, and the divergence
 * cleaning field as Psi = psi*rho^-m/c_h.  Starting from
 *
 *     DB/Dt = (B.grad)v - B(div v),      Drho/Dt = -rho(div v)
 *
 * the evolution of W is
 *
 *     DW/Dt = rho^(1-n) * [ (1-n)*B(div v) + (Bgrad)v ]
 *
 * so a single prefactor rho^(1-n) and a single coefficient (1-n) cover every
 * choice of n.
 *
 * The cleaning power m is independent of n.  It sets the stored wave speed
 * c_h,stored = fch*vSig*rho^-m, the recovery psi = Psi*c_h,stored*rho^(2m),
 * and the coefficient (0.5 - m) of the psi(div v) term in the psi equation --
 * m=1/2 is the value that removes that term entirely.
 *
 *   variable        n     m
 *   B               0     0
 *   B/sqrt(rho)     1/2   1/2      (= the Alfven velocity in code units)
 *   B/rho           1     1/2
 *
 * B/sqrt(rho) is v_A, so alfvenSpeed2() carries no density factor at all.
 *
 * A benefit to evolving v_A is that energy conservation now relies solely on the conjugate gradient operator 
 * and becomes independent on the deviation error of the gradient operator and effective volume evolution (which can be an issue when using
 * trad. density est. and alternative gradients, like GDSPH and LESPH)
 *
 *
 */
#ifndef MHDVARIABLE_H
#define MHDVARIABLE_H

#include <math.h>
#include "Vector3D.h"

#define MHD_B_VAR_B        0
#define MHD_B_VAR_SQRTRHO  1
#define MHD_B_VAR_RHO      2

#ifndef MHD_B_VAR
#define MHD_B_VAR MHD_B_VAR_SQRTRHO
#endif

#if (MHD_B_VAR != MHD_B_VAR_B) && (MHD_B_VAR != MHD_B_VAR_SQRTRHO) \
        && (MHD_B_VAR != MHD_B_VAR_RHO)
#error "Unknown MHD_B_VAR"
#endif

/* The functions used per particle pair are templates on T = double or
 * SimdDouble (the pressure faces run on SIMD lanes). */

/** @brief W*rho^n : physical B from the evolved variable. */
template <class T>
inline Vector3D<T> BFromEvolved(const Vector3D<T> &W, T rho)
{
#if MHD_B_VAR == MHD_B_VAR_B
    return W;
#elif MHD_B_VAR == MHD_B_VAR_SQRTRHO
    return W*sqrt(rho);
#else
    return W*rho;
#endif
}

/** @brief B*rho^-n : evolved variable from physical B. */
inline Vector3D<double> evolvedFromB(const Vector3D<double> &B, double rho)
{
#if MHD_B_VAR == MHD_B_VAR_B
    return B;
#elif MHD_B_VAR == MHD_B_VAR_SQRTRHO
    return B/sqrt(rho);
#else
    return B/rho;
#endif
}

/** @brief rho^(1-n) : prefactor common to every dW/dt source term. */
template <class T>
inline T bDotRhoFac(T rho)
{
#if MHD_B_VAR == MHD_B_VAR_B
    return rho;
#elif MHD_B_VAR == MHD_B_VAR_SQRTRHO
    return sqrt(rho);
#else
    return T(1.0);
#endif
}

/** @brief (1-n) : coefficient of the B(div v) term in the induction equation. */
inline double divTermCoeff()
{
#if MHD_B_VAR == MHD_B_VAR_B
    return 1.0;
#elif MHD_B_VAR == MHD_B_VAR_SQRTRHO
    return 0.5;
#else
    return 0.0;
#endif
}

/** @brief |W|^2 rho^(2n-1) : Alfven speed squared from the evolved variable. */
template <class T>
inline T alfvenSpeed2(const Vector3D<T> &W, T rho)
{
#if MHD_B_VAR == MHD_B_VAR_B
    return dot(W,W)/rho;
#elif MHD_B_VAR == MHD_B_VAR_SQRTRHO
    return dot(W,W);
#else
    return dot(W,W)*rho;
#endif
}

/** @brief vSig*rho^-m : stored cleaning wave speed (caller applies fch). */
template <class T>
inline T cleanWaveSpeed(T vSig, T rho)
{
#if MHD_B_VAR == MHD_B_VAR_B
    return vSig;
#else
    return vSig/sqrt(rho);
#endif
}

/** @brief rho^(2m) : with Psi*c_h,stored, recovers the physical psi. */
template <class T>
inline T psiRhoFac(T rho)
{
#if MHD_B_VAR == MHD_B_VAR_B
    return T(1.0);
#else
    return rho;
#endif
}

/** @brief (0.5 - m) : coefficient of the psi(div v) term in the psi equation. */
inline double psiDivvCoeff()
{
#if MHD_B_VAR == MHD_B_VAR_B
    return 0.5;
#else
    return 0.0;
#endif
}

/** @brief Psi*rho^m : psi/c_h from the evolved cleaning variable (diagnostics). */
inline double cleanFromEvolved(double Psi, double rho)
{
#if MHD_B_VAR == MHD_B_VAR_B
    return Psi;
#else
    return Psi*sqrt(rho);
#endif
}

/** @brief Name of the evolved variable, for the run log. */
inline const char *mhdBVarName()
{
#if MHD_B_VAR == MHD_B_VAR_B
    return "B";
#elif MHD_B_VAR == MHD_B_VAR_SQRTRHO
    return "B/sqrt(rho)";
#else
    return "B/rho";
#endif
}

#endif //MHDVARIABLE_H
