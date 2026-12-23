#ifndef COOLING_GPU_HINCLUDED
#define COOLING_GPU_HINCLUDED

/* The hybrid cooling integration (cooling_hybrid.h with StiffAdvance() of
 * stiff.c) as one flat loop for the GPU, included by CoolGPU.cu for the
 * device only.  Each turn of the loop is one evaluation of clDerivs(), at
 * the same place for every thread whatever its particle needs it for, so
 * that the threads of a warp stay together.  A thread that has finished a
 * particle takes the next one of the batch.  The arithmetic is that of the
 * host's integration.
 */

/// What the next evaluation of the derivatives is for
enum CoolNext {
    COOL_STAGE,         ///< choose between the warm and the floor stage
    COOL_INIT,          ///< the first of a stage
    COOL_CORRECT,       ///< a corrector iteration
    COOL_STEP           ///< the start of the next step
};
/// The stages of clIntegrateEnergyHybrid(): what y holds and which event ends them
enum CoolStage {
    COOL_WARM,          ///< energy, until the temperature floor
    COOL_FLOOR,         ///< chemistry at the floor, until reheating
    COOL_FALLBACK       ///< temperature coordinate, no event
};

/// The integration of one particle by one thread
struct CoolLane {
    clDerivsData d;
    double y[CL_HYBRID_NV];             ///< variables of the stage
    double q[CL_HYBRID_NV], l[CL_HYBRID_NV];    ///< gain and loss at y
    double ys[CL_HYBRID_NV], qs[CL_HYBRID_NV], ls[CL_HYBRID_NV]; ///< at the start of the step
    double rtaus[CL_HYBRID_NV], scr[CL_HYBRID_NV], y1[CL_HYBRID_NV];
    double tStep, elapsed;              ///< the particle's step, done before this stage
    double dtg, ts, tn, dt;             ///< stage: length, start and end of the step, step
    double margin;                      ///< event function at the start of the step
    int armed, iter, switches, nEval;
    int stage, next;
};

__device__ __forceinline__ double coolYMin(const CoolLane &s, int i)
{
    static const double aMin[5] = {1e-30, 1e-12, 1e-13, 1e-13, 5e-13};
    return i == 0 && s.stage != COOL_WARM ? s.d.cl->TMin : aMin[i];
}

/// The event function of the stage, positive before the event
__device__ __forceinline__ double coolEvent(CoolLane &s)
{
    return s.stage == COOL_WARM ? clHybridFloorEvent(s.y, &s.d)
        : clHybridReheatEvent(s.y, &s.d);
}

/// Pade b approximation of CHEMEQ2's alpha
__device__ __forceinline__ double coolAlpha(double r)
{
    return (180. + r*(60. + r*(11. + r)))/(360. + r*(60. + r*(12. + r)));
}

/// Back to the start of the step, to take it again with dt
__device__ __forceinline__ void coolRestore(CoolLane &s)
{
    for(int i = 0; i < CL_HYBRID_NV; i++) {
        s.q[i] = s.qs[i];
        s.l[i] = s.ls[i];
        s.y[i] = s.ys[i];
        s.rtaus[i] = s.dt*s.l[i]/s.y[i];
        }
    s.tn = s.ts;
}

/// The step ran past the event, by trial: shorten it.  Returns true when
/// the event is reached at the start of the step.
__device__ __forceinline__ bool coolShrink(CoolLane &s, double trial, double dtmin)
{
    const double factor = s.margin > 0.0 ?
        fmin(0.8, fmax(0.05, 0.9*s.margin/(s.margin - trial))) : 0.5;
    if(!s.armed || s.dt*factor <= dtmin + 1.0e-16*s.ts) {
        for(int i = 0; i < CL_HYBRID_NV; i++)
            s.y[i] = s.ys[i];
        s.tn = s.ts;
        return true;
        }
    s.dt *= factor;
    coolRestore(s);
    return false;
}

/// One turn of the integration of s with its derivatives q and l at y.
/// Returns 0 when s needs the derivatives at a new y, 1 when the particle is
/// done and -1 when the step got too small.
__device__ __forceinline__ int coolAdvance(CoolLane &s, const STIFF &p)
{
    const double tol = CL_HYBRID_EVENT_TOL;
    clDerivsData *d = &s.d;
    COOL *cl = d->cl;
    bool bPredict = false, bCorrect = false, bEnd = false, bStopped = false;

    if(s.next == COOL_STAGE) {
        const double T = clTemperature(clHybridTotal(d, s.y), s.y[0]);
        s.stage = COOL_WARM;
        if(!(T > cl->TMin*(1.0 + tol)
             || clHybridTemperatureRate(d, T, s.q, s.l) > 0.0)) {
            double f[CL_HYBRID_NV];
            clHybridToFloor(d, s.y, f);
            f[0] = cl->TMin;
            for(int i = 0; i < CL_HYBRID_NV; i++)
                s.y[i] = f[i];
            s.stage = COOL_FLOOR;
            s.next = COOL_INIT;
            return 0;
            }
        }
    if(s.next == COOL_STAGE || s.next == COOL_INIT) {
        // The start of StiffAdvance(): margin of the event and first dt.
        // For the warm stage COOL_STAGE's derivatives are the first ones.
        s.tn = 0.0;
        s.margin = 0.0;
        s.armed = 0;
        if(s.stage != COOL_FALLBACK) {
            s.margin = coolEvent(s);
            s.armed = s.margin > tol;
            }
        double scrtch = 1.0e-25;
        for(int i = 0; i < CL_HYBRID_NV; i++) {
            const double ascr = fabs(s.q[i]);
            const double scr2 = copysign(1./s.y[i], .1*p.epsmin*ascr - s.l[i]);
            double temp = -fabs(ascr - s.l[i])*scr2;
            if(s.y[i] == coolYMin(s, i)) temp = 0.0;
            scrtch = fmax(scr2*s.l[i], fmax(temp, scrtch));
            }
        s.dt = fmin(p.sqreps/scrtch, s.dtg);
        bPredict = true;
        }
    else if(s.next == COOL_STEP)
        bPredict = true;
    else {
        double eps = 1.0e-10;
        for(int i = 0; i < CL_HYBRID_NV; i++) {
            const double rtaub = .5*(s.rtaus[i] + s.dt*s.l[i]/s.y[i]);
            const double alpha = coolAlpha(rtaub);
            const double qt = s.qs[i]*(1. - alpha) + s.q[i]*alpha;
            s.scr[i] = (qt - s.ys[i]*(rtaub/s.dt))/(1.0 + alpha*rtaub);
            }
        if(++s.iter <= p.itermax)
            bCorrect = true;
        else {
            for(int i = 0; i < CL_HYBRID_NV; i++) {
                const double ymin = coolYMin(s, i);
                const double scr2 = fmax(s.ys[i] + s.dt*s.scr[i], 0.0);
                double scr1 = fabs(scr2 - s.y1[i]);
                s.y[i] = fmax(scr2, ymin);
                if(.25*(s.ys[i] + s.y[i]) > ymin) {
                    scr1 = scr1/s.y[i];
                    eps = fmax(.5*(scr1 + fmin(fabs(s.q[i] - s.l[i])
                                        /(s.q[i] + s.l[i] + 1.0e-30), scr1)), eps);
                    }
                }
            eps *= p.epscl;
            double event = 0.0;
            if(s.stage != COOL_FALLBACK)
                event = coolEvent(s);
            if(event < -tol) {
                bEnd = bStopped = coolShrink(s, event, p.dtmin);
                bCorrect = !bEnd;
                s.iter = 0;
                }
            else {
                if(s.dt <= p.dtmin + 1.0e-16*s.tn)
                    return -1;
                const bool bAccept = eps <= p.epsmax;
                if(bAccept) {
                    if(s.stage != COOL_FALLBACK) {
                        s.margin = event;
                        bEnd = bStopped = s.armed && s.margin <= tol;
                        if(s.margin > tol) s.armed = 1;
                        }
                    if(s.tn >= s.dtg) bEnd = true;
                    }
                else
                    s.tn = s.ts;
                if(!bEnd) {
                    double rteps = 0.5*(eps + 1.0);
                    rteps = 0.5*(rteps + eps/rteps);
                    rteps = 0.5*(rteps + eps/rteps);
                    s.dt = fmin(s.dt*(1.0/rteps + .005), s.dtg - s.tn);
                    if(bAccept) {
                        s.next = COOL_STEP;
                        return 0;
                        }
                    coolRestore(s);
                    bCorrect = true;
                    s.iter = 0;
                    }
                }
            }
        }

    if(bPredict) {      // a new step
        s.ts = s.tn;
        for(int i = 0; i < CL_HYBRID_NV; i++) {
            s.ys[i] = s.y[i];
            s.qs[i] = s.q[i];
            s.ls[i] = s.l[i];
            s.rtaus[i] = s.dt*s.l[i]/s.y[i];
            }
        s.iter = 0;
        }
    while(bPredict || bCorrect) {
        if(s.iter == 0) {
            for(int i = 0; i < CL_HYBRID_NV; i++)
                s.scr[i] = (s.q[i] - s.l[i])
                    /(1.0 + coolAlpha(s.rtaus[i])*s.rtaus[i]);
            s.iter = 1;
            }
        for(int i = 0; i < CL_HYBRID_NV; i++)
            s.y[i] = fmax(s.ys[i] + s.dt*s.scr[i], coolYMin(s, i));
        if(s.stage != COOL_FALLBACK) {
            const double trial = coolEvent(s);
            if(trial < -tol) {
                if(coolShrink(s, trial, p.dtmin)) {
                    bEnd = bStopped = true;
                    break;
                    }
                s.iter = 0;
                continue;
                }
            }
        s.tn = s.ts + s.dt;
        for(int i = 0; i < CL_HYBRID_NV; i++)
            s.y1[i] = s.y[i];
        s.next = COOL_CORRECT;
        return 0;
        }

    // The end of a stage, at the event (bStopped) or of the particle's step
    if(s.stage == COOL_WARM) {
        clHybridBounds(d, s.y);
        if(bStopped)
            s.y[0] = clThermalEnergy(clHybridTotal(d, s.y), cl->TMin);
        }
    else {
        double f[CL_HYBRID_NV];
        for(int i = 0; i < CL_HYBRID_NV; i++)
            f[i] = s.y[i];
        clHybridFromFloor(d, f, s.y);
        }
    d->bFixedRates = 0;
    s.elapsed += s.tn;
    const double remaining = fmax(0.0, s.tStep - s.elapsed);
    if(!bStopped || !(remaining > 0.0))
        return 1;
    s.dtg = remaining;
    if(s.tn <= 0.0 || ++s.switches >= 32) {
        double f[CL_HYBRID_NV];
        clHybridToFloor(d, s.y, f);
        for(int i = 0; i < CL_HYBRID_NV; i++)
            s.y[i] = f[i];
        s.stage = COOL_FALLBACK;
        s.next = COOL_INIT;
        }
    else
        s.next = COOL_STAGE;
    return 0;
}

/// Set s up for the particle p.  Returns false for a step of 0.
__device__ __forceinline__ bool coolBegin(CoolLane &s, COOL *cl, const CoolGpuPart &p)
{
    clDerivsData *d = &s.d;
    PERBARYON Y;
    COOLPARTICLE cp = p.cp;
    CoolPARTICLEtoPERBARYON(cl, &Y, &cp, p.ZMetal);
    d->bCool = p.dt > 0.0;
    d->rho = CodeDensityToComovingGmPerCc(cl, p.rho);
    d->ZMetal = p.ZMetal;
#ifdef NOEXTHEAT
    d->ExternalHeating = 0.0;
#else
    d->ExternalHeating = CoolCodeWorkToErgPerGmPerSec(cl, p.ExternalHeating);
#endif
    d->bFixedRates = 0;
    clSetAbundanceTotals(cl, p.ZMetal, &d->Y_H, &d->Y_He, &d->Y_eMax);
    s.y[0] = CoolCodeEnergyToErgPerGm(cl, p.E);
    s.y[1] = Y.HI;
    s.y[2] = Y.HeI;
    s.y[3] = Y.HeII;
#ifdef COOLING_MOLECULARH
    s.y[4] = Y.H2;
    d->columnL = p.columnL;
    d->dLymanWerner = p.cp.dLymanWerner;
#endif
    clHybridBounds(d, s.y);
    s.y[0] = fmax(s.y[0], clThermalEnergy(clHybridTotal(d, s.y), cl->TMin));
    s.tStep = s.dtg = fabs(p.dt);
    s.elapsed = 0.0;
    s.switches = s.nEval = 0;
    s.stage = COOL_WARM;
    s.next = COOL_STAGE;
    return p.dt != 0.0;
}

/// The results of s to the particle p
__device__ __forceinline__ void coolEnd(CoolLane &s, COOL *cl, CoolGpuPart &p)
{
    clDerivsData *d = &s.d;
    PERBARYON Y;
    COOLPARTICLE cp = p.cp;
    clHybridBounds(d, s.y);
    s.y[0] = fmax(s.y[0], clThermalEnergy(clHybridTotal(d, s.y), cl->TMin));
    Y.HI = s.y[1];
    Y.HeI = s.y[2];
    Y.HeII = s.y[3];
    Y.HeIII = d->Y_He - Y.HeI - Y.HeII;
    Y.HII = d->Y_H - Y.HI;
#ifdef COOLING_MOLECULARH
    Y.H2 = s.y[4];
    Y.HII -= 2*Y.H2;
#endif
    CoolPERBARYONtoPARTICLE(cl, &Y, &cp, d->ZMetal);
    p.cp = cp;
    p.E = CoolErgPerGmToCodeEnergy(cl, s.y[0]);
}

/// A thread's integration of the particles of the batch parts[n], as next
/// hands them out.  A particle that needs more than nMaxEval evaluations is
/// left as it was, with the sign of rho flipped, for the host.
__device__ __forceinline__ void coolLanes(COOL *cl, CoolGpuPart *parts, int n,
                                          int *next, const STIFF &p, int nMaxEval)
{
    CoolLane s;
    s.d.cl = cl;
    int i = atomicAdd(next, 1);
    bool bNew = true;
    while(i < n) {
        if(bNew) {
            bNew = false;
            if(!coolBegin(s, cl, parts[i])) {
                i = atomicAdd(next, 1);
                bNew = true;
                continue;
                }
            }
        // The derivatives at y, in the coordinates of the stage
        const bool bFloor = s.stage != COOL_WARM;
        double y[CL_HYBRID_NV], g[CL_HYBRID_NV], l[CL_HYBRID_NV];
        if(bFloor)
            clHybridFloorY(&s.d, s.y, y);
        else
            for(int k = 0; k < CL_HYBRID_NV; k++)
                y[k] = s.y[k];
        clDerivs(0.0, y, g, l, &s.d);
        s.nEval++;
        if(bFloor) {
            clHybridFloorRates(&s.d, s.y, g, l, s.q, s.l);
            // The rates stay those of the floor
            if(s.stage == COOL_FLOOR) s.d.bFixedRates = 1;
            }
        else
            for(int k = 0; k < CL_HYBRID_NV; k++) {
                s.q[k] = g[k];
                s.l[k] = l[k];
                }
        const int done = coolAdvance(s, p);
        if(done == 0 && s.nEval < nMaxEval)
            continue;
        if(done == 1)
            coolEnd(s, cl, parts[i]);
        else
            parts[i].rho = -parts[i].rho;
        i = atomicAdd(next, 1);
        bNew = true;
        }
}

#endif
