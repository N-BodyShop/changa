#ifndef COOLING_GPU_COSMO_HINCLUDED
#define COOLING_GPU_COSMO_HINCLUDED

/* clIntegrateEnergy() of cooling_cosmo.c, with StiffStep() and RootFind() of
 * stiff.c, as one flat loop for the GPU, included by CoolGPU.cu for the
 * device only.  Each turn of the loop is one evaluation of the rates and
 * equilibrium abundances at a temperature, at the same place for every
 * thread whatever its particle needs it for, so that the threads of a warp
 * stay together.  A thread that has finished a particle takes the next one
 * of the batch.  The arithmetic is that of the host's integration.
 */

/// What the next evaluation of the abundances is for
enum CoolNext {
    COOL_EMIN,          ///< the minimum energy
    COOL_LOW,           ///< the lower end of the bracket of the temperature
    COOL_HIGH,          ///< the upper end
    COOL_ROOT,          ///< an iteration of RootFind()
    COOL_FOUND          ///< the abundances at the temperature found
};
/// What the temperature is for
enum CoolStage {
    COOL_INIT,          ///< the first derivatives
    COOL_CORRECT,       ///< a corrector iteration
    COOL_STEP,          ///< the start of the next step
    COOL_LAST           ///< the abundances at the end
};

/// The integration of one particle by one thread
struct CoolLane {
    COOL *cl;
    double rho, ExternalHeating, ZMetal, tStep;
    double EMin, yMin;                  ///< at TMin: of the result, of the integrator
    double T;                           ///< of the next evaluation
    RATE Rate;                          ///< of the last one
    PERBARYON Y;
    double a, b, c, d, e, fa, fb, fc, tol;      ///< of RootFind()
    double y, q, l;                     ///< energy, its gain and loss
    double ys, qs, rtau, rtaus, scr, y1;        ///< of StiffAdvance()
    double ts, tn, dt;                  ///< start and end of the step, step
    int iter, nEval;
    int stage, next;
};

/// Pade b approximation of CHEMEQ2's alpha
__device__ __forceinline__ double coolAlpha(double r)
{
    return (180. + r*(60. + r*(11. + r)))/(360. + r*(60. + r*(12. + r)));
}

/// Start the search for the temperature at the energy y, for stage
__device__ __forceinline__ void coolSearch(CoolLane &s, int stage)
{
    const COOL *cl = s.cl;
    const double Tn = clTemperature((cl->Y_H + cl->Y_He)*.9999, s.y);
    const double Ti = clTemperature((cl->Y_eMAX + cl->Y_H + cl->Y_He)*1.0001, s.y);
    s.a = fmin(Tn, Ti);
    s.b = fmax(Tn, Ti);
    s.tol = EPSTEMP*s.a;
    s.T = s.a;
    s.next = COOL_LOW;
    s.stage = stage;
}

/// One turn of RootFind() with fb at b.  Returns true when b is the root,
/// else b is the next guess.
__device__ __forceinline__ bool coolRoot(CoolLane &s)
{
    bool ac_equal = false;
    if((s.fb < 0 && s.fc < 0) || (s.fb > 0 && s.fc > 0)) {
        ac_equal = true;
        s.c = s.a;
        s.fc = s.fa;
        s.d = s.e = s.b - s.a;
        }
    if(fabs(s.fc) < fabs(s.fb)) {
        ac_equal = true;
        s.a = s.b;
        s.b = s.c;
        s.c = s.a;
        s.fa = s.fb;
        s.fb = s.fc;
        s.fc = s.fa;
        }
    const double dTol = 0.5*3.0e-8*fabs(s.b) + 0.5*s.tol;
    const double m = 0.5*(s.c - s.b);
    if(s.fb == 0 || fabs(m) <= dTol)
        return true;
    bool bBisect = fabs(s.e) < dTol || fabs(s.fa) <= fabs(s.fb);
    if(!bBisect) {      // inverse cubic interpolation
        const double t = s.fb/s.fa;
        double p, q;
        if(ac_equal) {
            p = 2*m*t;
            q = 1 - t;
            }
        else {
            const double r = s.fb/s.fc;
            q = s.fa/s.fc;
            p = t*(2*m*q*(q - r) - (s.b - s.a)*(r - 1));
            q = (q - 1)*(r - 1)*(t - 1);
            }
        if(p > 0)
            q = -q;
        else
            p = -p;
        bBisect = !(2*p < fmin(3*m*q - fabs(dTol*q), fabs(s.e*q)));
        if(!bBisect) {
            s.e = s.d;
            s.d = p/q;
            }
        }
    if(bBisect)
        s.d = s.e = m;
    s.a = s.b;
    s.fa = s.fb;
    s.b += fabs(s.d) > dTol ? s.d : (m > 0 ? dTol : -dTol);
    return false;
}

/// One turn of StiffAdvance() with the gain q and loss l at the energy y.
/// Returns 0 when they are needed at a new y, 1 at the end of the particle's
/// step and -1 when the step got too small.
__device__ __forceinline__ int coolAdvance(CoolLane &s, const STIFF &p)
{
    const double tfd = 1.000008;        // fudge for completion of the step
    if(s.stage == COOL_CORRECT) {
        const double rtaub = .5*(s.rtaus + s.dt*s.l/s.y);
        const double alpha = coolAlpha(rtaub);
        const double qt = s.qs*(1. - alpha) + s.q*alpha;
        s.scr = (qt - s.ys*(rtaub/s.dt))/(1.0 + alpha*rtaub);
        if(++s.iter > p.itermax) {
            double eps = 1.0e-10;
            const double scr2 = fmax(s.ys + s.dt*s.scr, 0.0);
            double scr1 = fabs(scr2 - s.y1);
            s.y = fmax(scr2, s.yMin);
            if(.25*(s.ys + s.y) > s.yMin) {
                scr1 = scr1/s.y;
                eps = fmax(.5*(scr1 + fmin(fabs(s.q - s.l)
                                           /(s.q + s.l + 1.0e-30), scr1)), eps);
                }
            eps *= p.epscl;
            if(s.dt <= p.dtmin + 1.0e-16*s.tn)
                return -1;
            const bool bAccept = eps <= p.epsmax;
            if(!bAccept)
                s.tn = s.ts;
            else if(s.tStep <= s.tn*tfd)
                return 1;
            double rteps = 0.5*(eps + 1.0);
            rteps = 0.5*(rteps + eps/rteps);
            rteps = 0.5*(rteps + eps/rteps);
            const double dto = s.dt;
            s.dt = fmin(s.dt*(1.0/rteps + .005), tfd*(s.tStep - s.tn));
            if(bAccept) {
                s.stage = COOL_STEP;
                return 0;
                }
            s.rtaus *= s.dt/dto;
            s.iter = 0;
            }
        }
    else {              // a new step
        if(s.stage == COOL_INIT) {
            const double ascr = fabs(s.q);
            const double scr2 = copysign(1./s.y, .1*p.epsmin*ascr - s.l);
            double temp = -fabs(ascr - s.l)*scr2;
            if(s.y == s.yMin) temp = 0.0;
            s.dt = fmin(p.sqreps/fmax(scr2*s.l, fmax(temp, 1.0e-25)), s.tStep);
            s.tn = 0.0;
            }
        s.ts = s.tn;
        s.ys = s.y;
        s.qs = s.q;
        s.rtau = s.rtaus = s.dt*s.l/s.y;
        s.iter = 0;
        }
    if(s.iter == 0) {
        s.scr = (s.q - s.l)/(1.0 + coolAlpha(s.rtau)*s.rtau);
        s.iter = 1;
        }
    s.y = s.ys + s.dt*s.scr;
    if(s.y < s.yMin)    // off the bottom of the cooling table
        return 1;
    s.tn = s.ts + s.dt;
    s.y1 = s.y;
    s.stage = COOL_CORRECT;
    return 0;
}

/// One turn of the integration of s with the abundances at T.  Returns 0
/// when it needs them at a new T, 1 when the particle is done and -1 when it
/// is left to the host.
__device__ __forceinline__ int coolTurn(CoolLane &s, const STIFF &p)
{
    if(s.next == COOL_EMIN) {
        s.EMin = clThermalEnergy(s.Y.Total, s.cl->TMin);
        if(s.tStep < 0) {       // Don't integrate the energy equation
            s.y += s.ExternalHeating*fabs(s.tStep);
            if(s.y < s.EMin) s.y = s.EMin;
            coolSearch(s, COOL_LAST);
            }
        else {
            s.y = fmax(s.y, s.yMin);
            coolSearch(s, COOL_INIT);
            }
        return 0;
        }
    if(s.next != COOL_FOUND) {
        const double f = s.y - clThermalEnergy(s.Y.Total, s.T);
        if(s.next == COOL_LOW) {
            s.fa = f;
            s.T = s.b;
            s.next = COOL_HIGH;
            return 0;
            }
        s.fb = f;
        if(s.next == COOL_HIGH) {
            if((s.fa < 0 && s.fb < 0) || (s.fa > 0 && s.fb > 0))
                return -1;
            s.c = s.b;
            s.fc = s.fb;
            s.d = s.e = s.b - s.a;
            s.next = COOL_ROOT;
            }
        if(coolRoot(s))
            s.next = COOL_FOUND;
        if(s.next != COOL_FOUND || s.b != s.T) {
            s.T = s.b;
            return 0;
            }
        // else the last evaluation was at the root
        }
    if(s.stage == COOL_LAST)
        return 1;
    clEdotInstant(s.cl, &s.Y, &s.Rate, s.rho, s.ZMetal, &s.q, &s.l);
    if(s.ExternalHeating > 0.0)
        s.q += s.ExternalHeating;
    else
        s.l -= s.ExternalHeating;
    const int done = coolAdvance(s, p);
    if(done < 0)
        return -1;
    if(done == 1) {
        if(s.y < s.EMin) s.y = s.EMin;
        s.stage = COOL_LAST;
        }
    coolSearch(s, s.stage);
    return 0;
}

/// A thread's integration of the particles of the batch parts[n], as next
/// hands them out.  A particle that needs more than nMaxEval evaluations is
/// left as it was, with the sign of rho flipped, for the host.
__device__ __forceinline__ void coolLanes(COOL *cl, CoolGpuPart *parts, int n,
                                          int *next, const STIFF &p, int nMaxEval)
{
    CoolLane s;
    s.cl = cl;
    s.yMin = clThermalEnergy((cl->Y_H + cl->Y_He)*.9999, cl->TMin);
    int i = atomicAdd(next, 1);
    bool bNew = true;
    while(i < n) {
        if(bNew) {
            const CoolGpuPart &part = parts[i];
            s.tStep = part.dt;
            if(s.tStep == 0.0) {
                i = atomicAdd(next, 1);
                continue;
                }
            s.y = CoolCodeEnergyToErgPerGm(cl, part.E);
            s.ExternalHeating = CoolCodeWorkToErgPerGmPerSec(cl, part.ExternalHeating);
            s.rho = CodeDensityToComovingGmPerCc(cl, part.rho);
            s.ZMetal = part.ZMetal;
            s.T = cl->TMin;
            s.next = COOL_EMIN;
            s.nEval = 0;
            bNew = false;
            }
        clRates(cl, &s.Rate, s.T, s.rho);
        clAbunds(cl, &s.Y, &s.Rate, s.rho);
        const int done = coolTurn(s, p);
        if(done == 0 && ++s.nEval < nMaxEval)
            continue;
        if(done == 1) {
            CoolPERBARYONtoPARTICLE(cl, &s.Y, &parts[i].cp);
            parts[i].E = CoolErgPerGmToCodeEnergy(cl, s.y);
            }
        else
            parts[i].rho = -parts[i].rho;
        i = atomicAdd(next, 1);
        bNew = true;
        }
}

#endif
