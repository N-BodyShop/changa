#include <assert.h>
#include "ParallelGravity.h"
#include "SimdUtils.h"
#include <cstdint>
#include <cstring>
// Ewald summation code.
// First implemented by Thomas Quinn and Joachim Stadel in PKDGRAV.

#ifdef HEXADECAPOLE
inline
static
void QEVAL(MOMC mom, double gam[], double dx, double dy,
		  double dz, double &ax, double &ay, double &az, double &fPot)
{
    double Qmirx,Qmiry,Qmirz,Qmir,Qta;
    Qta = 0.0;
    Qmirx = (1.0/6.0)*(mom.xzzz*dz*dz*dz + 3*mom.xyzz*dy*dz*dz + 3*mom.xyyz*dy*dy*dz + mom.xyyy*dy*dy*dy + 3*mom.xxzz*dx*dz*dz + 6*mom.xxyz*dx*dy*dz + 3*mom.xxyy*dx*dy*dy + 3*mom.xxxz*dx*dx*dz + 3*mom.xxxy*dx*dx*dy + mom.xxxx*dx*dx*dx);
    Qmiry = (1.0/6.0)*(mom.yzzz*dz*dz*dz + 3*mom.xyzz*dx*dz*dz + 3*mom.xxyz*dx*dx*dz + mom.xxxy*dx*dx*dx + 3*mom.yyzz*dy*dz*dz + 6*mom.xyyz*dx*dy*dz + 3*mom.xxyy*dx*dx*dy + 3*mom.yyyz*dy*dy*dz + 3*mom.xyyy*dx*dy*dy + mom.yyyy*dy*dy*dy);
    Qmirz = (1.0/6.0)*(mom.yyyz*dy*dy*dy + 3*mom.xyyz*dx*dy*dy + 3*mom.xxyz*dx*dx*dy + mom.xxxz*dx*dx*dx + 3*mom.yyzz*dy*dy*dz + 6*mom.xyzz*dx*dy*dz + 3*mom.xxzz*dx*dx*dz + 3*mom.yzzz*dy*dz*dz + 3*mom.xzzz*dx*dz*dz + mom.zzzz*dz*dz*dz);
    Qmir = (1.0/4.0)*(Qmirx*dx + Qmiry*dy + Qmirz*dz);
    fPot -= gam[4]*Qmir;
    Qta += gam[5]*Qmir;
    ax += gam[4]*Qmirx;
    ay += gam[4]*Qmiry;
    az += gam[4]*Qmirz;
    Qmirx = (1.0/2.0)*(mom.xzz*dz*dz + 2*mom.xyz*dy*dz + mom.xyy*dy*dy + 2*mom.xxz*dx*dz + 2*mom.xxy*dx*dy + mom.xxx*dx*dx);
    Qmiry = (1.0/2.0)*(mom.yzz*dz*dz + 2*mom.xyz*dx*dz + mom.xxy*dx*dx + 2*mom.yyz*dy*dz + 2*mom.xyy*dx*dy + mom.yyy*dy*dy);
    Qmirz = (1.0/2.0)*(mom.yyz*dy*dy + 2*mom.xyz*dx*dy + mom.xxz*dx*dx + 2*mom.yzz*dy*dz + 2*mom.xzz*dx*dz + mom.zzz*dz*dz);
    Qmir = (1.0/3.0)*(Qmirx*dx + Qmiry*dy + Qmirz*dz);
    fPot -= gam[3]*Qmir;
    Qta += gam[4]*Qmir;
    ax += gam[3]*Qmirx;
    ay += gam[3]*Qmiry;
    az += gam[3]*Qmirz;
    Qmirx = (1.0/1.0)*(mom.xz*dz + mom.xy*dy + mom.xx*dx);
    Qmiry = (1.0/1.0)*(mom.yz*dz + mom.xy*dx + mom.yy*dy);
    Qmirz = (1.0/1.0)*(mom.yz*dy + mom.xz*dx + mom.zz*dz);
    Qmir = (1.0/2.0)*(Qmirx*dx + Qmiry*dy + Qmirz*dz);
    fPot -= gam[2]*Qmir;
    Qta += gam[3]*Qmir;
    ax += gam[2]*Qmirx;
    ay += gam[2]*Qmiry;
    az += gam[2]*Qmirz;
    fPot -= gam[0]*mom.m;
    Qta += gam[1]*mom.m;
    ax -= dx*Qta;
    ay -= dy*Qta;
    az -= dz*Qta;
}
#else
inline
static
void QEVAL(MultipoleMoments mom, double gam[], double dx, double dy,
		  double dz, double &ax, double &ay, double &az, double &fPot)
{
    double Qmirx,Qmiry,Qmirz,Qmir,Qta;
    Qta = 0.0;
    Qmirx = (1.0/1.0)*(mom.xz*dz + mom.xy*dy + mom.xx*dx);
    Qmiry = (1.0/1.0)*(mom.yz*dz + mom.xy*dx + mom.yy*dy);
    Qmirz = (1.0/1.0)*(mom.yz*dy + mom.xz*dx + mom.zz*dz);
    Qmir = (1.0/2.0)*(Qmirx*dx + Qmiry*dy + Qmirz*dz);
    fPot -= gam[2]*Qmir;
    Qta += gam[3]*Qmir;
    ax += gam[2]*Qmirx;
    ay += gam[2]*Qmiry;
    az += gam[2]*Qmirz;
    fPot -= gam[0]*mom.totalMass;
    Qta += gam[1]*mom.totalMass;
    ax -= dx*Qta;
    ay -= dy*Qta;
    az -= dz*Qta;
}
#endif

/// @brief cos(h theta) and sin(h theta) for h = -hReps..hReps, by
/// recurrence from h = 1; c and s point at the h = 0 element.
template <class T>
static inline void ewaldPhases(const T &theta, int hReps, T *c, T *s)
{
	c[0] = 1.0;
	s[0] = 0.0;
	if (hReps < 1) return;
	c[1] = cos(theta);
	s[1] = sin(theta);
	for (int h = 2; h <= hReps; ++h) {
		c[h] = c[h-1]*c[1] - s[h-1]*s[1];
		s[h] = s[h-1]*c[1] + c[h-1]*s[1];
	}
	for (int h = 1; h <= hReps; ++h) {
		c[-h] = c[h];
		s[-h] = -s[h];
	}
}

/*
 ** exp, erf and erfc of the real-space sum.  On SimdDouble vectors they
 ** are computed here (stdx would call libm lane by lane); erf and erfc
 ** follow fdlibm's s_erf.c, the method of the libm functions: the same
 ** intervals, rational approximations and coefficients.  exp(-x*x) is
 ** shared by the closed form and erfc(x).  Without <experimental/simd>
 ** the closed form calls the libm functions.
 **
 ** The erf and erfc coefficients and method are from fdlibm s_erf.c:
 ** ====================================================
 ** Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
 **
 ** Developed at SunPro, a Sun Microsystems, Inc. business.
 ** Permission to use, copy, modify, and distribute this
 ** software is freely granted, provided that this notice
 ** is preserved.
 ** ====================================================
 */
#ifdef __cpp_lib_experimental_parallel_simd
namespace {
static const double
	erx = 8.45062911510467529297e-01,
	pp0 = 1.28379167095512558561e-01,
	pp1 = -3.25042107247001499370e-01,
	pp2 = -2.84817495755985104766e-02,
	pp3 = -5.77027029648944159157e-03,
	pp4 = -2.37630166566501626084e-05,
	qq1 = 3.97917223959155352819e-01,
	qq2 = 6.50222499887672944485e-02,
	qq3 = 5.08130628187576562776e-03,
	qq4 = 1.32494738004321644526e-04,
	qq5 = -3.96022827877536812320e-06,
	pa0 = -2.36211856075265944077e-03,
	pa1 = 4.14856118683748331666e-01,
	pa2 = -3.72207876035701323847e-01,
	pa3 = 3.18346619901161753674e-01,
	pa4 = -1.10894694282396677476e-01,
	pa5 = 3.54783043256182359371e-02,
	pa6 = -2.16637559486879084300e-03,
	qa1 = 1.06420880400844228286e-01,
	qa2 = 5.40397917702171048937e-01,
	qa3 = 7.18286544141962662868e-02,
	qa4 = 1.26171219808761642112e-01,
	qa5 = 1.36370839120290507362e-02,
	qa6 = 1.19844998467991074170e-02,
	ra0 = -9.86494403484714822705e-03,
	ra1 = -6.93858572707181764372e-01,
	ra2 = -1.05586262253232909814e+01,
	ra3 = -6.23753324503260060396e+01,
	ra4 = -1.62396669462573470355e+02,
	ra5 = -1.84605092906711035994e+02,
	ra6 = -8.12874355063065934246e+01,
	ra7 = -9.81432934416914548592e+00,
	sa1 = 1.96512716674392571292e+01,
	sa2 = 1.37657754143519042600e+02,
	sa3 = 4.34565877475229228821e+02,
	sa4 = 6.45387271733267880336e+02,
	sa5 = 4.29008140027567833386e+02,
	sa6 = 1.08635005541779435134e+02,
	sa7 = 6.57024977031928170135e+00,
	sa8 = -6.04244152148580987438e-02,
	rb0 = -9.86494292470009928597e-03,
	rb1 = -7.99283237680523006574e-01,
	rb2 = -1.77579549177547519889e+01,
	rb3 = -1.60636384855821916062e+02,
	rb4 = -6.37566443368389627722e+02,
	rb5 = -1.02509513161107724954e+03,
	rb6 = -4.83519191608651397019e+02,
	sb1 = 3.03380607434824582924e+01,
	sb2 = 3.25792512996573918826e+02,
	sb3 = 1.53672958608443695994e+03,
	sb4 = 3.19985821950859553908e+03,
	sb5 = 2.55305040643316442583e+03,
	sb6 = 4.74528541206955367215e+02,
	sb7 = -2.24409524465858183362e+01;

typedef stdx::rebind_simd_t<std::uint64_t, SimdDouble> SimdBits;

SIMD_INLINE SimdBits simdAsBits(const SimdDouble &x)
{
	SimdBits b;
	static_assert(sizeof(b) == sizeof(x), "SimdBits and SimdDouble differ in size");
	std::memcpy(static_cast<void *>(&b), &x, sizeof(b));
	return b;
}

SIMD_INLINE SimdDouble simdFromBits(const SimdBits &b)
{
	SimdDouble x;
	std::memcpy(static_cast<void *>(&x), &b, sizeof(x));
	return x;
}

/// exp(hi + lo) for hi + lo <= 709, with lo small (an exact split of the
/// argument): hi + lo = k ln2 + r, |r| <= ln2/2, and exp(r) by its Taylor
/// series to r^13 (truncation error < 2^-57), times 2^k set in the
/// exponent bits.  hi + lo < -708.7 (k < -1022) gives 0, where libm gives
/// denormals down to -745.
SIMD_INLINE SimdDouble ewExp(const SimdDouble &hi,
			     const SimdDouble &lo = SimdDouble(0.0))
{
	const double invln2 = 1.44269504088896338700e+00;
	const double ln2hi = 6.93147180369123816490e-01;
	const double ln2lo = 1.90821492927058770002e-10;
	const double shift = 6755399441055744.0;	// 1.5 2^52
	const double c2 = 1.0/2, c3 = 1.0/6, c4 = 1.0/24, c5 = 1.0/120,
		c6 = 1.0/720, c7 = 1.0/5040, c8 = 1.0/40320, c9 = 1.0/362880,
		c10 = 1.0/3628800, c11 = 1.0/39916800, c12 = 1.0/479001600,
		c13 = 1.0/6227020800.0;
	SimdDouble v = hi + lo;
	// k = round(v/ln2) by a rounding instruction, not by adding and
	// subtracting 1.5 2^52, which reassociating fp modes (-ffast-math, icpx's
	// default) fold away; t holds k in its low mantissa bits
	SimdDouble k = rint(v*invln2);
	SimdDouble t = k + shift;
	SimdDouble r = ((hi - k*ln2hi) + lo) - k*ln2lo;
	SimdDouble r2 = r*r, r4 = r2*r2;
	// exp(r) - 1, the small terms summed first
	SimdDouble u = r + (r2*(c2 + c3*r) + r4*(((c4 + c5*r) + r2*(c6 + c7*r))
		+ r4*((c8 + c9*r) + r2*(c10 + c11*r) + r4*(c12 + c13*r))));
	SimdDouble scale = simdFromBits((simdAsBits(t) << 52)
					+ (std::uint64_t(1023) << 52));
	return select(v < -708.7, SimdDouble(0.0), scale + scale*u);
}

/// R/S of erfc(x) = exp(-x*x-0.5625+R/S)/x for x >= 1.25, s = 1/(x*x);
/// the second approximation from xSwitch on.
SIMD_INLINE SimdDouble ewErfcRS(const SimdDouble &x, const SimdDouble &s,
				double xSwitch)
{
	SimdDouble s2 = s*s, s4 = s2*s2;
	SimdDouble R(0.0), S(1.0);
	auto ma = x < xSwitch;
	if (any_of(ma)) {
		R = select(ma, (ra0 + ra1*s) + s2*(ra2 + ra3*s)
			   + s4*((ra4 + ra5*s) + s2*(ra6 + ra7*s)), R);
		S = select(ma, (1.0 + sa1*s) + s2*(sa2 + sa3*s)
			   + s4*((sa4 + sa5*s) + s2*(sa6 + sa7*s) + s4*sa8), S);
	}
	if (!all_of(ma)) {
		R = select(ma, R, (rb0 + rb1*s) + s2*(rb2 + rb3*s)
			   + s4*((rb4 + rb5*s) + s2*rb6));
		S = select(ma, S, (1.0 + sb1*s) + s2*(sb2 + sb3*s)
			   + s4*((sb4 + sb5*s) + s2*(sb6 + sb7*s)));
	}
	return R/S;
}

/// erfc(x), or -erf(x) if bErf, for x > 0, given e = exp(-x*x),
/// xinv = 1/x and xinv2 = 1/(x*x).
SIMD_INLINE SimdDouble ewErfc(const SimdDouble &x, const SimdDouble &e,
			      const SimdDouble &xinv, const SimdDouble &xinv2,
			      int bErf)
{
	SimdDouble res(bErf ? -1.0 : 0.0);
	auto m1 = x < 0.84375;
	auto m2 = x < 1.25 && !m1;
	auto m3 = x < (bErf ? 6.0 : 28.0) && !(x < 1.25);
	if (any_of(m1)) {
		SimdDouble z = x*x;
		SimdDouble r = pp0+z*(pp1+z*(pp2+z*(pp3+z*pp4)));
		SimdDouble s = 1.0+z*(qq1+z*(qq2+z*(qq3+z*(qq4+z*qq5))));
		SimdDouble y = r/s;
		if (bErf) res = select(m1, -(x+x*y), res);
		else res = select(m1, select(x < 0.25, 1.0-(x+x*y),
					     0.5-(x*y+(x-0.5))), res);
	}
	if (any_of(m2)) {
		SimdDouble s = x-1.0;
		SimdDouble P = pa0+s*(pa1+s*(pa2+s*(pa3+s*(pa4+s*(pa5+s*pa6)))));
		SimdDouble Q = 1.0+s*(qa1+s*(qa2+s*(qa3+s*(qa4+s*(qa5+s*qa6)))));
		if (bErf) res = select(m2, -(erx+P/Q), res);
		else res = select(m2, (1.0-erx)-P/Q, res);
	}
	if (any_of(m3)) {
		SimdDouble RS = ewErfcRS(x, xinv2, bErf ? 2.8571434020996094
					 : 2.8571414947509766);
		SimdDouble tail = e*ewExp(RS-0.5625)*xinv;
		res = select(m3, bErf ? tail-1.0 : tail, res);
	}
	return res;
}
}

/// @brief The g_n(r) of the real-space sum by the closed form; bInHole
/// images subtract the Newtonian part (-erf instead of erfc).
static inline void ewaldGClosed(const SimdDouble &r2, int bInHole, double alpha,
				double alpha2, double ka, SimdDouble g[6])
{
	SimdDouble sq,dir,dir2,x,z,a,e;
	double alphan;
	sq = sqrt(r2);
	dir = 1/sq;
	dir2 = dir*dir;
	x = alpha*sq;
	// exp(-x*x) with x*x split exactly: z is x with the low 32 bits cleared
	z = simdFromBits(simdAsBits(x) & SimdBits(0xffffffff00000000ull));
	e = ewExp(-z*z, (z-x)*(z+x));
	a = e*(ka*dir2);
	g[0] = ewErfc(x, e, dir*(1/alpha), dir2*(1/alpha2), bInHole);
	g[0] *= dir;
	g[1] = g[0]*dir2 + a;
	alphan = 2*alpha2;
	g[2] = 3*g[1]*dir2 + alphan*a;
	alphan *= 2*alpha2;
	g[3] = 5*g[2]*dir2 + alphan*a;
	alphan *= 2*alpha2;
	g[4] = 7*g[3]*dir2 + alphan*a;
	alphan *= 2*alpha2;
	g[5] = 9*g[4]*dir2 + alphan*a;
}
#else
/// @brief The g_n(r) of the real-space sum by the closed form; bInHole
/// images subtract the Newtonian part (-erf instead of erfc).
static inline void ewaldGClosed(double r2, int bInHole, double alpha,
				double alpha2, double ka, double g[6])
{
	double dir,dir2,a;
	double alphan;
	dir = 1/sqrt(r2);
	dir2 = dir*dir;
	a = exp(-r2*alpha2);
	a *= ka*dir2;
	if (bInHole) g[0] = -erf(alpha/dir);
	else g[0] = erfc(alpha/dir);
	g[0] *= dir;
	g[1] = g[0]*dir2 + a;
	alphan = 2*alpha2;
	g[2] = 3*g[1]*dir2 + alphan*a;
	alphan *= 2*alpha2;
	g[3] = 5*g[2]*dir2 + alphan*a;
	alphan *= 2*alpha2;
	g[4] = 7*g[3]*dir2 + alphan*a;
	alphan *= 2*alpha2;
	g[5] = 9*g[4]*dir2 + alphan*a;
}
#endif

/// @brief The g_n(r) for small r, series expanded about the origin to
/// avoid errors caused by cancellation of large terms.
static inline void ewaldGSeries(SimdDouble r2, double alpha2, double ka,
				SimdDouble g[6])
{
	double alphan = ka;
	r2 *= alpha2;
	g[0] = alphan*((1.0/3.0)*r2 - 1.0);
	alphan *= 2*alpha2;
	g[1] = alphan*((1.0/5.0)*r2 - (1.0/3.0));
	alphan *= 2*alpha2;
	g[2] = alphan*((1.0/7.0)*r2 - (1.0/5.0));
	alphan *= 2*alpha2;
	g[3] = alphan*((1.0/9.0)*r2 - (1.0/7.0));
	alphan *= 2*alpha2;
	g[4] = alphan*((1.0/11.0)*r2 - (1.0/9.0));
	alphan *= 2*alpha2;
	g[5] = alphan*((1.0/13.0)*r2 - (1.0/11.0));
}

/*
 ** The active particles of the bucket are summed simdDoubleWidth at a time,
 ** one per SimdDouble lane; the list is padded with the last active
 ** particle, whose extra results are discarded.  Each lane takes the steps
 ** of the scalar sum: an image beyond the cut-off and outside the hole
 ** adds nothing, and the series replaces the closed form at small r.
 */
void TreePiece::BucketEwald(GenericTreeNode *req, int nReps,double fEwCut)
{
#ifndef BENCHMARK_NO_WORK
	GravityParticle *p;
#ifdef HEXADECAPOLE
        MOMC mom = dm->momcRoot;
	MultipoleMoments momQuad = root->moments;
	SimdDouble xx,xxx,xxy,xxz,yy,yyy,yyz,xyy,zz,zzz,xzz,yzz,xy,xyz,xz,yz;
	SimdDouble Q4mirx,Q4miry,Q4mirz,Q4mir,Q4x,Q4y,Q4z;
	double Q4xx,Q4xy,Q4xz,Q4yy,Q4yz,Q4zz,Q4,Q3x,Q3y,Q3z;
	SimdDouble Q3mirx,Q3miry,Q3mirz,Q3mir;
	const double onethird = 1.0/3.0;
#else
	MultipoleMoments mom = root->moments;
	MultipoleMoments &momQuad = mom;
#endif
	double Q2;
	double L,fEwCut2,fInner2,alpha,alpha2,k1,ka;
	SimdDouble fPot,ax,ay,az;
	SimdDouble dx,dy,dz,x,y,z,r2;
	SimdDouble Q2mirx,Q2miry,Q2mirz,Q2mir,Qta;
	SimdDouble g[6],gs[6],dPot,dax,day,daz;
	SimdDouble s,c,cxy,sxy;
	int i,j,l,n,nAct,ix,iy,iz,nEwReps,bInHole,bInHolex,bInHolexy;
	double lane[4][simdDoubleWidth];

	/*
	 ** Set up traces of the complete multipole moments.
	 */
#ifdef HEXADECAPOLE
        Q4xx = 0.5*(mom.xxxx + mom.xxyy + mom.xxzz);
        Q4xy = 0.5*(mom.xxxy + mom.xyyy + mom.xyzz);
        Q4xz = 0.5*(mom.xxxz + mom.xyyz + mom.xzzz);
        Q4yy = 0.5*(mom.xxyy + mom.yyyy + mom.yyzz);
        Q4yz = 0.5*(mom.xxyz + mom.yyyz + mom.yzzz);
        Q4zz = 0.5*(mom.xxzz + mom.yyzz + mom.zzzz);
        Q4 = 0.25*(Q4xx + Q4yy + Q4zz);
        Q3x = 0.5*(mom.xxx + mom.xyy + mom.xzz);
        Q3y = 0.5*(mom.xxy + mom.yyy + mom.yzz);
        Q3z = 0.5*(mom.xxz + mom.yyz + mom.zzz);
#endif
	Q2 = 0.5*(mom.xx + mom.yy + mom.zz);	

	n = req->lastParticle - req->firstParticle + 1;
	p = &myParticles[req->firstParticle];
	std::vector<GravityParticle *> act(n + simdDoubleWidth - 1);
	nAct = 0;
	for(j=0;j<n;++j)
		if (p[j].rung >= gravActiveRung) act[nAct++] = &p[j];
	if (nAct == 0) return;
	for(j=nAct;j%simdDoubleWidth != 0;++j) act[j] = act[nAct-1];
	nEwReps = (int) ceil(fEwCut);
	L = fPeriod.x;
	fEwCut2 = fEwCut*fEwCut*L*L;
	fInner2 = 1.2e-3*L*L;
	nEwReps = nEwReps > nReps ? nEwReps : nReps;
	alpha = 2.0/L;
	alpha2 = alpha*alpha;
	k1 = M_PI/(alpha2*L*L*L);
	ka = 2.0*alpha/sqrt(M_PI);
	/*
	 ** exp(i h.x) of the h-loop is the product of the per-axis factors
	 ** exp(i hx 2pi/L dx) etc., hx = -hReps..hReps, set up per particle.
	 */
	std::vector<EWT> &ewt = dm->ewt;
	const int hReps = (int) ceil(dm->dEwhCut);
	const int nh = 2*hReps + 1;
	std::vector<SimdDouble> phase(6*nh);
	SimdDouble *cosx = &phase[hReps], *sinx = cosx + nh;
	SimdDouble *cosy = sinx + nh, *siny = cosy + nh;
	SimdDouble *cosz = siny + nh, *sinz = cosz + nh;
	const double k0 = 2*M_PI/L;
	for(j=0;j<nAct;j+=simdDoubleWidth) {
		fPot = momQuad.totalMass*k1;
		ax = 0.0;
		ay = 0.0;
		az = 0.0;
		for(l=0;l<simdDoubleWidth;++l) {
			lane[0][l] = act[j+l]->position.x - momQuad.cm.x;
			lane[1][l] = act[j+l]->position.y - momQuad.cm.y;
			lane[2][l] = act[j+l]->position.z - momQuad.cm.z;
		}
		dx = simdLoadU(lane[0]);
		dy = simdLoadU(lane[1]);
		dz = simdLoadU(lane[2]);
		for (ix=-nEwReps;ix<=nEwReps;++ix) {
			bInHolex = (ix >= -nReps && ix <= nReps);
			x = dx + ix*L;
			for(iy=-nEwReps;iy<=nEwReps;++iy) {
				bInHolexy = (bInHolex && iy >= -nReps && iy <= nReps);
				y = dy + iy*L;
				for(iz=-nEwReps;iz<=nEwReps;++iz) {
					bInHole = (bInHolexy && iz >= -nReps && iz <= nReps);
					/*
					 ** Scoring for Ewald inner stuff = (+,*)
					 **		Visible ops 		= (104,161)
					 **		sqrt, 1/sqrt est. 	= (6,11)
					 **     division            = (6,11)  same as sqrt.
					 **		exp est.			= (6,11)  same as sqrt.
					 **		erf/erfc est.		= (12,22) twice a sqrt.	
					 **		Total			= (128,205) = 333
					 **     Old scoring				    = 447
					 */
					z = dz + iz*L;
					r2 = x*x + y*y + z*z;
					auto bOut = r2 > fEwCut2;
					if (!bInHole && all_of(bOut)) continue;
					auto bSeries = r2 < fInner2;
					if (none_of(bSeries))
						ewaldGClosed(r2, bInHole, alpha, alpha2, ka, g);
					else if (all_of(bSeries))
						ewaldGSeries(r2, alpha2, ka, g);
					else {
						// series lanes get a finite closed form, then replaced
						ewaldGClosed(select(bSeries, SimdDouble(fInner2), r2),
							     bInHole, alpha, alpha2, ka, g);
						ewaldGSeries(r2, alpha2, ka, gs);
						for(i=0;i<6;++i) g[i] = select(bSeries, gs[i], g[i]);
					}
#ifdef HEXADECAPOLE
					xx = 0.5*x*x;
					xxx = onethird*xx*x;
					xxy = xx*y;
					xxz = xx*z;
					yy = 0.5*y*y;
					yyy = onethird*yy*y;
					xyy = yy*x;
					yyz = yy*z;
					zz = 0.5*z*z;
					zzz = onethird*zz*z;
					xzz = zz*x;
					yzz = zz*y;
					xy = x*y;
					xyz = xy*z;
					xz = x*z;
					yz = y*z;
					Q2mirx = mom.xx*x + mom.xy*y + mom.xz*z;
					Q2miry = mom.xy*x + mom.yy*y + mom.yz*z;
					Q2mirz = mom.xz*x + mom.yz*y + mom.zz*z;
					Q3mirx = mom.xxx*xx + mom.xxy*xy + mom.xxz*xz + mom.xyy*yy + mom.xyz*yz + mom.xzz*zz;
					Q3miry = mom.xxy*xx + mom.xyy*xy + mom.xyz*xz + mom.yyy*yy + mom.yyz*yz + mom.yzz*zz;
					Q3mirz = mom.xxz*xx + mom.xyz*xy + mom.xzz*xz + mom.yyz*yy + mom.yzz*yz + mom.zzz*zz;
					Q4mirx = mom.xxxx*xxx + mom.xxxy*xxy + mom.xxxz*xxz + mom.xxyy*xyy + mom.xxyz*xyz +
						mom.xxzz*xzz + mom.xyyy*yyy + mom.xyyz*yyz + mom.xyzz*yzz + mom.xzzz*zzz;
					Q4miry = mom.xxxy*xxx + mom.xxyy*xxy + mom.xxyz*xxz + mom.xyyy*xyy + mom.xyyz*xyz +
						mom.xyzz*xzz + mom.yyyy*yyy + mom.yyyz*yyz + mom.yyzz*yzz + mom.yzzz*zzz;
					Q4mirz = mom.xxxz*xxx + mom.xxyz*xxy + mom.xxzz*xxz + mom.xyyz*xyy + mom.xyzz*xyz +
						mom.xzzz*xzz + mom.yyyz*yyy + mom.yyzz*yyz + mom.yzzz*yzz + mom.zzzz*zzz;
					Q4x = Q4xx*x + Q4xy*y + Q4xz*z;
					Q4y = Q4xy*x + Q4yy*y + Q4yz*z;
					Q4z = Q4xz*x + Q4yz*y + Q4zz*z;
					Q2mir = 0.5*(Q2mirx*x + Q2miry*y + Q2mirz*z) - (Q3x*x + Q3y*y + Q3z*z) + Q4;
					Q3mir = onethird*(Q3mirx*x + Q3miry*y + Q3mirz*z) - 0.5*(Q4x*x + Q4y*y + Q4z*z);
					Q4mir = 0.25*(Q4mirx*x + Q4miry*y + Q4mirz*z);
					Qta = g[1]*mom.m - g[2]*Q2 + g[3]*Q2mir + g[4]*Q3mir + g[5]*Q4mir;
					dPot = g[0]*mom.m - g[1]*Q2 + g[2]*Q2mir + g[3]*Q3mir + g[4]*Q4mir;
					dax = g[2]*(Q2mirx - Q3x) + g[3]*(Q3mirx - Q4x) + g[4]*Q4mirx - x*Qta;
					day = g[2]*(Q2miry - Q3y) + g[3]*(Q3miry - Q4y) + g[4]*Q4miry - y*Qta;
					daz = g[2]*(Q2mirz - Q3z) + g[3]*(Q3mirz - Q4z) + g[4]*Q4mirz - z*Qta;
#else
					Q2mirx = mom.xx*x + mom.xy*y + mom.xz*z;
					Q2miry = mom.xy*x + mom.yy*y + mom.yz*z;
					Q2mirz = mom.xz*x + mom.yz*y + mom.zz*z;
					Q2mir = 0.5*(Q2mirx*x + Q2miry*y + Q2mirz*z);
					Qta = g[1]*mom.totalMass - g[2]*Q2 + g[3]*Q2mir;
					dPot = g[0]*mom.totalMass - g[1]*Q2 + g[2]*Q2mir;
					dax = g[2]*(Q2mirx) - x*Qta;
					day = g[2]*(Q2miry) - y*Qta;
					daz = g[2]*(Q2mirz) - z*Qta;
#endif
					if (!bInHole && any_of(bOut)) {
						dPot = select(bOut, SimdDouble(0.0), dPot);
						dax = select(bOut, SimdDouble(0.0), dax);
						day = select(bOut, SimdDouble(0.0), day);
						daz = select(bOut, SimdDouble(0.0), daz);
					}
					fPot -= dPot;
					ax += dax;
					ay += day;
					az += daz;
					}
				}
			}
		/*
		 ** Scoring for the h-loop (+,*)
		 ** 	Without trig = (10,14)
		 **	    Trig est.	 = 2*(6,11)  same as 1/sqrt scoring.
		 **		Total        = (22,36)
		 **					 = 58
		 */
		ewaldPhases(k0*dx, hReps, cosx, sinx);
		ewaldPhases(k0*dy, hReps, cosy, siny);
		ewaldPhases(k0*dz, hReps, cosz, sinz);
                for (i=0;i<(int)ewt.size();++i) {
			const int hx = ewt[i].ihx, hy = ewt[i].ihy, hz = ewt[i].ihz;
			cxy = cosx[hx]*cosy[hy] - sinx[hx]*siny[hy];
			sxy = sinx[hx]*cosy[hy] + cosx[hx]*siny[hy];
			c = cxy*cosz[hz] - sxy*sinz[hz];
			s = sxy*cosz[hz] + cxy*sinz[hz];
			fPot += ewt[i].hCfac*c + ewt[i].hSfac*s;
			ax += ewt[i].hx*(ewt[i].hCfac*s - ewt[i].hSfac*c);
			ay += ewt[i].hy*(ewt[i].hCfac*s - ewt[i].hSfac*c);
			az += ewt[i].hz*(ewt[i].hCfac*s - ewt[i].hSfac*c);
			}
		simdStoreU(fPot, lane[0]);
		simdStoreU(ax, lane[1]);
		simdStoreU(ay, lane[2]);
		simdStoreU(az, lane[3]);
		for(l=0;l<simdDoubleWidth && j+l<nAct;++l) {
			act[j+l]->potential += lane[0][l];
			act[j+l]->treeAcceleration.x += lane[1][l];
			act[j+l]->treeAcceleration.y += lane[2][l];
			act[j+l]->treeAcceleration.z += lane[3][l];
		}
	    }
	return;
#endif
}

/// @brief Set up table for Ewald h (Fourier space) loop

void DataManager::EwaldInit()
{
        int hReps,hx,hy,hz,h2;
	double alpha,k4,L;
	double gam[6],mfacc,mfacs;
	double ax,ay,az;

#ifdef HEXADECAPOLE
	/* convert to complete moments */
	momRescaleFmomr(&(root->moments.mom),1.0f,root->moments.getRadius());
	momFmomr2Momc(&(root->moments.mom), &momcRoot);
	/* XXX note that we could leave the scaling as is and change
	   the radius of the root. */
	momRescaleFmomr(&(root->moments.mom),root->moments.getRadius(),1.0f);
#endif
	/*
	 ** Now setup stuff for the h-loop.
	 */
	hReps = (int) ceil(dEwhCut);
	L = fPeriod.x;
	alpha = 2.0/L;
	k4 = M_PI*M_PI/(alpha*alpha*L*L);
        ewt.clear();
	for (hx=-hReps;hx<=hReps;++hx) {
		for (hy=-hReps;hy<=hReps;++hy) {
			for (hz=-hReps;hz<=hReps;++hz) {
				h2 = hx*hx + hy*hy + hz*hz;
				if (h2 == 0) continue;
				if (h2 > dEwhCut*dEwhCut) continue;
				gam[0] = exp(-k4*h2)/(M_PI*h2*L);
				gam[1] = 2*M_PI/L*gam[0];
				gam[2] = -2*M_PI/L*gam[1];
				gam[3] = 2*M_PI/L*gam[2];
				gam[4] = -2*M_PI/L*gam[3];
				gam[5] = 2*M_PI/L*gam[4];
				gam[1] = 0.0;
				gam[3] = 0.0;
				gam[5] = 0.0;
				ax = 0.0;
				ay = 0.0;
				az = 0.0;
				mfacc = 0.0;
#ifdef HEXADECAPOLE
				QEVAL(momcRoot, gam, hx, hy, hz,
				      ax, ay, az, mfacc);
#else
				QEVAL(root->moments, gam, hx, hy, hz,
				      ax, ay, az, mfacc);
#endif
				gam[0] = exp(-k4*h2)/(M_PI*h2*L);
				gam[1] = 2*M_PI/L*gam[0];
				gam[2] = -2*M_PI/L*gam[1];
				gam[3] = 2*M_PI/L*gam[2];
				gam[4] = -2*M_PI/L*gam[3];
				gam[5] = 2*M_PI/L*gam[4];
				gam[0] = 0.0;
				gam[2] = 0.0;
				gam[4] = 0.0;
				ax = 0.0;
				ay = 0.0;
				az = 0.0;
				mfacs = 0.0;
#ifdef HEXADECAPOLE
				QEVAL(momcRoot, gam,hx,hy,hz,
				      ax,ay,az,mfacs);
#else
				QEVAL(root->moments, gam,hx,hy,hz,
				      ax,ay,az,mfacs);
#endif
                                EWT ewtTmp;
                                ewtTmp.hx = 2*M_PI/L*hx;
                                ewtTmp.hy = 2*M_PI/L*hy;
                                ewtTmp.hz = 2*M_PI/L*hz;
                                ewtTmp.hCfac = mfacc;
                                ewtTmp.hSfac = mfacs;
                                ewtTmp.ihx = hx;
                                ewtTmp.ihy = hy;
                                ewtTmp.ihz = hz;
                                ewt.push_back(ewtTmp);
				}
			}
		}

}
