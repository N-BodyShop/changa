#ifndef COOLING_HYBRID_HINCLUDED
#define COOLING_HYBRID_HINCLUDED

/* Internal implementation shared by the CHEMEQ2 metal and H2 modules.
 * Persistent particle data is unchanged. The second integrator and rate
 * cache belong to clDerivsData, which is reused for successive particles.
 */
#ifdef COOLING_MOLECULARH
#define CL_HYBRID_NV 5
#else
#define CL_HYBRID_NV 4
#endif
#define CL_HYBRID_EVENT_TOL 1e-8
#define CL_HYBRID_REHEAT_TOL 1e-6
#ifdef HYBRID_TESTING
static double clHybridStats[6];
void clHybridGetStats(double out[]) { for(int i=0;i<6;i++) out[i]=clHybridStats[i]; }
#define CL_HYBRID_STAT(i,v) (clHybridStats[i]+=(v))
#else
#define CL_HYBRID_STAT(i,v) ((void)0)
#endif

CUDA_DH static double clHybridTotal(const clDerivsData *d,const double y[])
{
    double HII=d->Y_H-y[1],HeIII=d->Y_He-y[2]-y[3],H2=0.0;
#ifdef COOLING_MOLECULARH
    H2=y[4]; HII-=2.0*H2;
#endif
    double e=fmax(HII,0.0)+y[3]+2.0*fmax(HeIII,0.0);
    return fmax(e,Y_EMIN)+d->Y_H+d->Y_He+d->ZMetal/MU_METAL-H2;
}

CUDA_DH static void clHybridBounds(const clDerivsData *d,double y[])
{
    const double Hmin=1e-12,Hemin=1e-13;
    y[1]=fmin(fmax(y[1],Hmin),d->Y_H-Hmin);
#ifdef COOLING_MOLECULARH
    y[4]=fmin(fmax(y[4],0.5*Hmin),0.5*(d->Y_H-2*Hmin));
    if(y[1]+2*y[4]>d->Y_H-Hmin) {
        if(y[1]>=2*y[4]) y[1]=d->Y_H-2*y[4]-Hmin;
        else y[4]=0.5*(d->Y_H-y[1]-Hmin);
    }
#endif
    y[2]=fmin(fmax(y[2],Hemin),d->Y_He-2*Hemin);
    y[3]=fmin(fmax(y[3],Hemin),d->Y_He-2*Hemin);
    if(y[2]+y[3]>d->Y_He-Hemin) {
        if(y[2]>=y[3]) y[2]=d->Y_He-y[3]-Hemin;
        else y[3]=d->Y_He-y[2]-Hemin;
    }
}

CUDA_DH static void clHybridToFloor(const clDerivsData *d,const double y[],double f[])
{
    f[0]=fmax(d->cl->TMin,clTemperature(clHybridTotal(d,y),y[0]));
    f[1]=d->Y_H-y[1]; f[2]=d->Y_He-y[2]-y[3]; f[3]=y[3];
#ifdef COOLING_MOLECULARH
    f[1]-=2*y[4]; f[4]=y[4];
#endif
}

CUDA_DH static void clHybridFromFloor(const clDerivsData *d,const double f[],double y[])
{
    y[1]=d->Y_H-f[1]; y[2]=d->Y_He-f[2]-f[3]; y[3]=f[3];
#ifdef COOLING_MOLECULARH
    y[4]=f[4]; y[1]-=2*f[4];
#endif
    clHybridBounds(d,y);
    y[0]=clThermalEnergy(clHybridTotal(d,y),fmax(f[0],d->cl->TMin));
}

CUDA_DH static double clHybridFloorEvent(const double y[],void *data)
{
    clDerivsData *d=(clDerivsData *)data;
    return clTemperature(clHybridTotal(d,y),y[0])/d->cl->TMin-1.0;
}

CUDA_DH static double clHybridReheatEvent(const double f[],void *data)
{
    clDerivsData *d=(clDerivsData *)data;
    return 1.0+CL_HYBRID_REHEAT_TOL-f[0]/d->cl->TMin;
}

/* T,HII,HeIII,HeII[,H2]. At the floor only chemistry evolves; the T
 * coordinate detects reheating and hands control back to energy evolution.
 * Reuse the production RHS, including evolving electrons and shielding:
 * clHybridFloorY() gives its y, clHybridFloorRates() turns its g and l into
 * the rates of f.
 */
CUDA_DH static void clHybridFloorY(const clDerivsData *d,const double f[],double y[])
{
    double T=fmax(f[0],d->cl->TMin);
    y[1]=fmax(d->Y_H-f[1],1e-12);
#ifdef COOLING_MOLECULARH
    y[4]=f[4]; y[1]=fmax(d->Y_H-f[1]-2*f[4],1e-12);
#endif
    y[2]=fmax(d->Y_He-f[2]-f[3],1e-13); y[3]=f[3];
    y[0]=clThermalEnergy(clHybridTotal(d,y),
                        d->bFixedRates ? d->cl->TMin : T);
}

CUDA_DH static void clHybridFloorRates(clDerivsData *d,const double f[],
                                const double g[],const double l[],
                                double gain[],double loss[])
{
    double T=fmax(f[0],d->cl->TMin);
    PERBARYON *p=&d->Y; RATE *r=&d->Rate;
    double ne=d->rho*CL_B_gm*p->e,photo=r->Phot_HI;
#ifdef COOLING_MOLECULARH
    if(d->cl->bShieldHI)
        photo*=clDustShield(p->HI*d->rho*CL_B_gm,p->H2*d->rho*CL_B_gm,
                           d->ZMetal,r->CorreLength);
#endif
    gain[1]=p->HI*(ne*r->Coll_HI+photo);
    loss[1]=ne*p->HII*r->Radr_HII;
    gain[2]=p->HeII*(ne*r->Coll_HeII+r->Phot_HeII);
    loss[2]=ne*p->HeIII*r->Radr_HeIII;
    gain[3]=g[3]; loss[3]=l[3];
    double Ngain=0.0,Nloss=0.0;
#ifdef COOLING_MOLECULARH
    /* k HI = k(H-HII) - 2 k H2: expose reservoir depletion as an
     * implicit molecular loss without changing the net reaction RHS. */
    double formation=g[4]/p->HI;
    gain[4]=g[4]+2*formation*p->H2;
    loss[4]=l[4]+2*formation*p->H2;
    Ngain=loss[4]; Nloss=gain[4];
#endif
    if(p->HII+p->HeII+2*p->HeIII>Y_EMIN) {
        Ngain+=gain[1]+gain[3]+2*gain[2];
        Nloss+=loss[1]+loss[3]+2*loss[2];
    }
    double C=clThermalEnergy(1.0,1.0),N=p->Total;
    gain[0]=(g[0]/C+T*Nloss)/N;
    loss[0]=(l[0]/C+T*Ngain)/N;
    if(T<=d->cl->TMin*(1.0+1e-10) && gain[0]<=loss[0])
        gain[0]=loss[0]=0.0;
}

static void clHybridFloorDerivs(double t,const double f[],double gain[],
                                 double loss[],void *data)
{
    clDerivsData *d=(clDerivsData *)data;
    double y[CL_HYBRID_NV],g[CL_HYBRID_NV]={0},l[CL_HYBRID_NV]={0};
    clHybridFloorY(d,f,y);
    clDerivs(t,y,g,l,d);
    clHybridFloorRates(d,f,g,l,gain,loss);
}

CUDA_DH static double clHybridTemperatureRate(const clDerivsData *d,double T,
                                       const double g[],const double l[])
{
    double Ndot=0.0;
    if(d->Y.HII+d->Y.HeII+2*d->Y.HeIII>Y_EMIN)
        Ndot=-(g[1]-l[1])-2*(g[2]-l[2])-(g[3]-l[3]);
#ifdef COOLING_MOLECULARH
    if(d->Y.HII+d->Y.HeII+2*d->Y.HeIII>Y_EMIN)
        Ndot-=3*(g[4]-l[4]);
    else Ndot=-(g[4]-l[4]);
#endif
    return ((g[0]-l[0])/clThermalEnergy(1.0,1.0)-T*Ndot)/d->Y.Total;
}

static void clHybridCacheFloor(clDerivsData *d)
{
#ifdef COOLING_MOLECULARH
    CLRATES(d->cl,&d->Rate,d->cl->TMin,d->rho,d->ZMetal,
            d->columnL,d->dLymanWerner);
#else
    CLRATES(d->cl,&d->Rate,d->cl->TMin,d->rho);
#endif
    if(d->bCool)
        clRateMetalTable(d->cl,&d->Rate,d->cl->TMin,d->rho,d->Y_H,d->ZMetal);
    d->bFixedRates=1;
}

static void clIntegrateEnergyHybrid(COOL *cl,clDerivsData *d,PERBARYON *Y,
                                     double *E,double ExternalHeating,
                                     double rho,double ZMetal,double tStep,
                                     double columnL,double LymanWerner)
{
#ifdef HYBRID_TESTING
    for(int i=0;i<6;i++) clHybridStats[i]=0;
#endif
    if(tStep==0.0) return;
    d->bCool=tStep>0.0; tStep=fabs(tStep);
    d->rho=rho; d->ZMetal=ZMetal; d->ExternalHeating=ExternalHeating;
    d->bFixedRates=0;
#ifdef COOLING_MOLECULARH
    d->columnL=columnL; d->dLymanWerner=LymanWerner;
#endif
    clSetAbundanceTotals(cl,ZMetal,&d->Y_H,&d->Y_He,&d->Y_eMax);
    double y[CL_HYBRID_NV]={*E,Y->HI,Y->HeI,Y->HeII};
#ifdef COOLING_MOLECULARH
    y[4]=Y->H2;
#endif
    clHybridBounds(d,y);
    y[0]=fmax(y[0],clThermalEnergy(clHybridTotal(d,y),cl->TMin));
    double warmMin[CL_HYBRID_NV]={1e-30,1e-12,1e-13,1e-13};
    double floorMin[CL_HYBRID_NV]={cl->TMin,1e-12,1e-13,1e-13};
#ifdef COOLING_MOLECULARH
    warmMin[4]=floorMin[4]=5e-13;
#endif
    StiffSetYMin(d->IntegratorContext,warmMin);
    StiffSetYMin(d->FloorIntegratorContext,floorMin);
    double remaining=tStep,elapsed=0.0;
    int switches=0;
    while(remaining>0.0) {
        double g[CL_HYBRID_NV]={0},l[CL_HYBRID_NV]={0};
        d->bFixedRates=0;
        clDerivs(elapsed,y,g,l,d);
        double T=clTemperature(clHybridTotal(d,y),y[0]);
        STIFF_RESULT result;
        if(T>cl->TMin*(1.0+CL_HYBRID_EVENT_TOL) ||
           clHybridTemperatureRate(d,T,g,l)>0.0) {
            CL_HYBRID_STAT(0,1);
            StiffStepUntil(d->IntegratorContext,y,elapsed,remaining,
                           clHybridFloorEvent,CL_HYBRID_EVENT_TOL,&result);
            clHybridBounds(d,y);
            if(result.stopped)
                y[0]=clThermalEnergy(clHybridTotal(d,y),cl->TMin);
        }
        else {
            CL_HYBRID_STAT(1,1);
            double f[CL_HYBRID_NV];
            clHybridToFloor(d,y,f); f[0]=cl->TMin;
            clHybridCacheFloor(d);
            StiffStepUntil(d->FloorIntegratorContext,f,elapsed,remaining,
                           clHybridReheatEvent,CL_HYBRID_EVENT_TOL,&result);
            clHybridFromFloor(d,f,y);
        }
        elapsed+=result.elapsed;
        CL_HYBRID_STAT(4,result.nEval); CL_HYBRID_STAT(5,result.elapsed);
        remaining=fmax(0.0,tStep-elapsed);
        if(!result.stopped) break;
        CL_HYBRID_STAT(2,1);
        /* A full temperature-coordinate solve is a safe fallback if an
         * event makes no representable progress or repeatedly switches. */
        if(result.elapsed<=0.0 || ++switches>=32) {
            CL_HYBRID_STAT(3,1);
            double f[CL_HYBRID_NV];
            d->bFixedRates=0; clHybridToFloor(d,y,f);
            StiffStepUntil(d->FloorIntegratorContext,f,elapsed,remaining,
                           NULL,0.0,&result);
            CL_HYBRID_STAT(4,result.nEval); CL_HYBRID_STAT(5,result.elapsed);
            clHybridFromFloor(d,f,y);
            break;
        }
    }
    d->bFixedRates=0; clHybridBounds(d,y);
    y[0]=fmax(y[0],clThermalEnergy(clHybridTotal(d,y),cl->TMin));
    *E=d->E=y[0];
    Y->HI=y[1]; Y->HeI=y[2]; Y->HeII=y[3];
    Y->HeIII=d->Y_He-Y->HeI-Y->HeII; Y->HII=d->Y_H-Y->HI;
#ifdef COOLING_MOLECULARH
    Y->H2=y[4]; Y->HII-=2*Y->H2;
#endif
    Y->e=Y->HII+Y->HeII+2*Y->HeIII;
    Y->Total=Y->e+d->Y_H+d->Y_He+ZMetal/MU_METAL;
#ifdef COOLING_MOLECULARH
    Y->Total-=Y->H2;
#endif
    cl->its=1;
}

#endif
