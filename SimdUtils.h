#ifndef SIMDUTILS_H
#define SIMDUTILS_H

/// @file SimdUtils.h
/// Portable SIMD layer on std::experimental::simd (C++17; libstdc++ from
/// GCC 11). The vector width follows the compile target (-march): 2 doubles
/// with SSE2 or NEON, 4 with AVX2, 8 with AVX-512, and twice as many floats.
/// Where <experimental/simd> is not available (e.g. libc++) or cannot be
/// compiled (nvc++, nvcc), the vector types are the scalar types, so the
/// same code runs with width 1.
///
/// SimdCosmo has the precision of cosmoType (float with COSMO_FLOAT).
/// Code written on these types uses the same calls for vectors and scalars:
/// select(), vmin(), vmax(), any_of(), all_of(), none_of(), simdLoad(),
/// simdStore(). The SPH pair loops are templates on T = double or
/// SimdDouble (enableIfReal).
/// Unqualified math calls (sqrt, exp, ...) take both; on vectors, functions
/// other than sqrt call the scalar libm function lane by lane.

#include <cmath>
#include <type_traits>
#include "cosmoType.h"
#include "Vector3D.h"

// The EDG front ends of nvc++ and nvcc fail on libstdc++'s <experimental/simd>.
#if __has_include(<experimental/simd>) && !defined(__NVCOMPILER) && !defined(__NVCC__)
#include <experimental/simd>
#endif

/// The wrappers below are always inlined, as libstdc++ does for its own
/// simd functions: in large callers GCC otherwise makes calls of them, with
/// the vectors passed through memory.
#define SIMD_INLINE inline __attribute__((always_inline))

/// a where m holds, b elsewhere.
SIMD_INLINE double select(bool m, double a, double b) { return m ? a : b; }
SIMD_INLINE float select(bool m, float a, float b) { return m ? a : b; }
/// Minimum and maximum (fmin/fmax for scalars).
SIMD_INLINE double vmin(double a, double b) { return fmin(a, b); }
SIMD_INLINE double vmax(double a, double b) { return fmax(a, b); }
SIMD_INLINE float vmax(float a, float b) { return fmaxf(a, b); }
/// Reductions of a comparison; with scalars the comparison is a bool.
SIMD_INLINE bool any_of(bool m) { return m; }
SIMD_INLINE bool all_of(bool m) { return m; }
SIMD_INLINE bool none_of(bool m) { return !m; }

#ifdef __cpp_lib_experimental_parallel_simd
namespace stdx = std::experimental;

typedef stdx::native_simd<double> SimdDouble;
typedef SimdDouble::mask_type SimdMask;
/// Number of lanes of SimdDouble.
constexpr int simdDoubleWidth = SimdDouble::size();
typedef stdx::native_simd<cosmoType> SimdCosmo;

SIMD_INLINE SimdDouble select(const SimdDouble::mask_type& m,
                              const SimdDouble& a, SimdDouble b)
{
    stdx::where(m, b) = a;
    return b;
}
/// Minimum and maximum without libm calls (stdx::fmin/fmax call libm lane
/// by lane); they do not follow fmin/fmax for NaN arguments.
SIMD_INLINE SimdDouble vmin(const SimdDouble& a, const SimdDouble& b)
{
    return stdx::min(a, b);
}
SIMD_INLINE SimdDouble vmax(const SimdDouble& a, const SimdDouble& b)
{
    return stdx::max(a, b);
}
#ifdef COSMO_FLOAT
SIMD_INLINE SimdCosmo select(const SimdCosmo::mask_type& m,
                             const SimdCosmo& a, SimdCosmo b)
{
    stdx::where(m, b) = a;
    return b;
}
SIMD_INLINE SimdCosmo vmax(const SimdCosmo& a, const SimdCosmo& b)
{
    return stdx::max(a, b);
}
#endif
// any_of, all_of and none_of of a simd_mask are found in stdx by ADL.

/// Sum over the lanes.
SIMD_INLINE double laneSum(const SimdDouble& v) { return stdx::reduce(v); }
SIMD_INLINE Vector3D<double> laneSum(const Vector3D<SimdDouble>& v)
{
    return Vector3D<double>(stdx::reduce(v.x), stdx::reduce(v.y), stdx::reduce(v.z));
}

/// Number of lanes of SimdCosmo.
constexpr int simdCosmoWidth = SimdCosmo::size();

/// Member m of the particles p[i], ..., p[i + simdCosmoWidth - 1].
template <class P, class C>
SIMD_INLINE SimdCosmo simdLoad(P *const *p, int i, cosmoType C::*m)
{
    return SimdCosmo([&](auto l) { return p[i + l]->*m; });
}
template <class P, class C>
SIMD_INLINE Vector3D<SimdCosmo> simdLoad(P *const *p, int i,
                                         Vector3D<cosmoType> C::*m)
{
    return Vector3D<SimdCosmo>(SimdCosmo([&](auto l) { return (p[i + l]->*m).x; }),
                               SimdCosmo([&](auto l) { return (p[i + l]->*m).y; }),
                               SimdCosmo([&](auto l) { return (p[i + l]->*m).z; }));
}
/// Store v into member m of p[i], ..., p[i + simdCosmoWidth - 1].
template <class P, class C>
SIMD_INLINE void simdStore(const SimdCosmo& v, P *const *p, int i,
                           cosmoType C::*m)
{
    for(int l = 0; l < simdCosmoWidth; ++l)
        p[i + l]->*m = v[l];
}
template <class P, class C>
SIMD_INLINE void simdStore(const Vector3D<SimdCosmo>& v, P *const *p, int i,
                           Vector3D<cosmoType> C::*m)
{
    for(int l = 0; l < simdCosmoWidth; ++l)
        p[i + l]->*m = Vector3D<cosmoType>(v.x[l], v.y[l], v.z[l]);
}

#else // no <experimental/simd>: scalar code, width 1

typedef double SimdDouble;
typedef bool SimdMask;
constexpr int simdDoubleWidth = 1;
typedef cosmoType SimdCosmo;

SIMD_INLINE double laneSum(double v) { return v; }
SIMD_INLINE Vector3D<double> laneSum(const Vector3D<double>& v) { return v; }

constexpr int simdCosmoWidth = 1;

template <class P, class C>
SIMD_INLINE cosmoType simdLoad(P *const *p, int i, cosmoType C::*m)
{
    return p[i]->*m;
}
template <class P, class C>
SIMD_INLINE Vector3D<cosmoType> simdLoad(P *const *p, int i,
                                         Vector3D<cosmoType> C::*m)
{
    return p[i]->*m;
}
template <class P, class C>
SIMD_INLINE void simdStore(cosmoType v, P *const *p, int i, cosmoType C::*m)
{
    p[i]->*m = v;
}
template <class P, class C>
SIMD_INLINE void simdStore(const Vector3D<cosmoType>& v, P *const *p, int i,
                           Vector3D<cosmoType> C::*m)
{
    p[i]->*m = v;
}

#endif

/// Return type T for the floating types the SPH templates are meant for
/// (double and SimdDouble), so that e.g. a float argument fails to compile.
template <class T>
using enableIfReal = typename std::enable_if<std::is_same<T, double>::value
                                             || std::is_same<T, SimdDouble>::value,
                                             T>::type;

/// f(l) in each lane l of T (f(0) for a double).
template <class T, class F>
SIMD_INLINE enableIfReal<T> laneGen(F f)
{
    if constexpr (std::is_same<T, double>::value) return f(0);
    else return T([&](auto l) { return double(f(int(l))); });
}
/// Lane l of x (x itself for a double).
SIMD_INLINE double laneAt(double x, int) { return x; }
/// Lane l of the comparison m (m itself for a bool).
SIMD_INLINE bool laneTest(bool m, int) { return m; }
#ifdef __cpp_lib_experimental_parallel_simd
SIMD_INLINE double laneAt(const SimdDouble &x, int l) { return x[l]; }
SIMD_INLINE bool laneTest(const SimdMask &m, int l) { return m[l]; }
/// The simdDoubleWidth doubles from p on.
SIMD_INLINE SimdDouble simdLoadU(const double *p)
{
    return SimdDouble(p, stdx::element_aligned);
}
/// Store v into p[0], ..., p[simdDoubleWidth - 1].
SIMD_INLINE void simdStoreU(const SimdDouble &v, double *p)
{
    v.copy_to(p, stdx::element_aligned);
}
#ifdef COSMO_FLOAT
SIMD_INLINE SimdCosmo simdLoadU(const float *p)
{
    return SimdCosmo(p, stdx::element_aligned);
}
SIMD_INLINE void simdStoreU(const SimdCosmo &v, float *p)
{
    v.copy_to(p, stdx::element_aligned);
}
#endif
#else
SIMD_INLINE double simdLoadU(const double *p) { return *p; }
SIMD_INLINE void simdStoreU(double v, double *p) { *p = v; }
SIMD_INLINE float simdLoadU(const float *p) { return *p; }
SIMD_INLINE void simdStoreU(float v, float *p) { *p = v; }
#endif

#endif // SIMDUTILS_H
