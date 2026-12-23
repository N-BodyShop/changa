#ifdef OUTURBDRIVER

#include <float.h>
#include <limits.h>
#include <math.h>
#include <string.h>

#include "ParallelGravity.h"
#include "outurb.h"

/* Drive turbulence as in Price & Federrath 2010 with Ornstein-Uhlenbeck variables
   Adapted from code originally written by Daniel Price, via gasoline's
   outurb.c (three dimensions only) */

/* PHANTOM/FLASH forcing.dat: 4-byte Fortran record markers, int32 and
 * IEEE float64 payloads. Each record stores the modes, projected real/imaginary coefficients,
 * amplitudes and OU phases, in that order; do not redraw or reproject them. */
struct outurbFileHeader {
    uint32_t steps, modes, recordBytes;
    int bigEndian;
    double endTime, decay, energy, weight, norm, kmin, kmax;
    uint32_t spectrum;
    };

static void outurb_file_error(const char *message)
    {
    CkAbort("OUturb forcing file: %s\n",message);
    }

static uint64_t outurb_file_uint(FILE *file, int bytes, int bigEndian)
    {
    unsigned char data[8];
    uint64_t value = 0;
    int i;
    if (fread(data,1,bytes,file) != (size_t)bytes)
        outurb_file_error("truncated or unreadable record");
    for (i = 0; i < bytes; ++i)
        value = (value << 8) | data[bigEndian ? i : bytes-1-i];
    return value;
    }

static double outurb_file_double(FILE *file, int bigEndian)
    {
    uint64_t bits = outurb_file_uint(file,8,bigEndian);
    double value;
    if (sizeof(value) != sizeof(bits) || DBL_MANT_DIG != 53)
        outurb_file_error("IEEE float64 is required");
    memcpy(&value,&bits,sizeof(value));
    if (!isfinite(value)) outurb_file_error("non-finite coefficient/header");
    return value;
    }

static FILE *outurb_file_header(const char *path, struct outurbFileHeader *h)
    {
    uint32_t marker;
    uint64_t expectedBytes;
    long actualBytes;
    FILE *file = fopen(path,"rb");
    if (file == NULL) outurb_file_error("cannot open StForcingFile");
    marker = (uint32_t)outurb_file_uint(file,4,0);
    if (marker == 68) h->bigEndian = 0;
    else if (marker == UINT32_C(0x44000000)) h->bigEndian = 1;
    else outurb_file_error("expected a 68-byte PHANTOM header record");
    h->steps = (uint32_t)outurb_file_uint(file,4,h->bigEndian);
    h->modes = (uint32_t)outurb_file_uint(file,4,h->bigEndian);
    h->endTime = outurb_file_double(file,h->bigEndian);
    h->decay = outurb_file_double(file,h->bigEndian);
    h->energy = outurb_file_double(file,h->bigEndian);
    h->weight = outurb_file_double(file,h->bigEndian);
    h->norm = outurb_file_double(file,h->bigEndian);
    h->kmin = outurb_file_double(file,h->bigEndian);
    h->kmax = outurb_file_double(file,h->bigEndian);
    h->spectrum = (uint32_t)outurb_file_uint(file,4,h->bigEndian);
    if (outurb_file_uint(file,4,h->bigEndian) != 68)
        outurb_file_error("mismatched header record markers");
    if (h->steps == 0 || h->steps > INT_MAX || h->modes == 0 ||
        h->modes > (INT_MAX-12)/128 || h->endTime <= 0. ||
        h->decay <= 0. || h->energy < 0. || h->weight < 0. ||
        h->weight > 1. || h->norm <= 0. || h->kmin <= 0. ||
        h->kmax < h->kmin || h->spectrum > 3)
        outurb_file_error("invalid header parameters");
    h->recordBytes = 12 + 128*h->modes;
    expectedBytes = 76 + ((uint64_t)h->steps+1)*(h->recordBytes+8);
    if (expectedBytes > LONG_MAX || fseek(file,0,SEEK_END) != 0)
        outurb_file_error("unsupported file size or seek failure");
    actualBytes = ftell(file);
    if (actualBytes < 0 || (uint64_t)actualBytes != expectedBytes)
        outurb_file_error("file size does not match declared records");
    return file;
    }

void outurbReadFileParams(OUTurbParam &params)
    {
    struct outurbFileHeader h;
    FILE *file;
    if (params.StForcingFile[0] == '\0') return;
    file = outurb_file_header(params.StForcingFile,&h);
    fclose(file);
    params.StEnergy = h.energy;
    params.StDecay = h.decay;
    params.StDtFreq = h.endTime/h.steps;
    params.StSolWeight = h.weight;
    params.StKmin = h.kmin;
    params.StKmax = h.kmax;
    params.StSpectForm = h.spectrum;
    if (params.StStartTime > 1.e30) params.StStartTime = 0.;
    if (params.StStartTime != 0.)
        outurb_file_error("StStartTime must be zero for the absolute file timeline");
    }

void OUTurb::fileReadStep(uint64_t step)
    {
    uint64_t offset;
    uint32_t storedStep;
    double storedTime, expectedTime, tolerance;
    double *arrays[5];
    int counts[5], a, i;
    int nModes = forcing.vAmpl.size();
    if (step > StFileSteps)
        outurb_file_error("requested time exceeds the published sequence; no wrapping");
    offset = 76 + step*(StFileRecordBytes+8);
    if (offset > LONG_MAX || fseek(StFile,(long)offset,SEEK_SET) != 0)
        outurb_file_error("cannot seek to forcing record");
    if (outurb_file_uint(StFile,4,StFileBigEndian) != StFileRecordBytes)
        outurb_file_error("invalid leading record marker");
    storedStep = (uint32_t)outurb_file_uint(StFile,4,StFileBigEndian);
    storedTime = outurb_file_double(StFile,StFileBigEndian);
    expectedTime = step*StDtFreq;
    tolerance = fmax(1.e-9*StDtFreq,
                    64.*DBL_EPSILON*fmax(1.,fabs(expectedTime)));
    if (storedStep != step || fabs(storedTime-expectedTime) > tolerance)
        outurb_file_error("record index/time disagrees with the header timeline");
    arrays[0] = forcing.vMode.data(); counts[0] = 3*nModes;
    arrays[1] = forcing.vAka.data(); counts[1] = 3*nModes;
    arrays[2] = forcing.vAkb.data(); counts[2] = 3*nModes;
    arrays[3] = forcing.vAmpl.data(); counts[3] = nModes;
    arrays[4] = vOUPhases.data(); counts[4] = 6*nModes;
    for (a = 0; a < 5; ++a)
        for (i = 0; i < counts[a]; ++i)
            arrays[a][i] = outurb_file_double(StFile,StFileBigEndian);
    if (outurb_file_uint(StFile,4,StFileBigEndian) != StFileRecordBytes)
        outurb_file_error("invalid trailing record marker");
    }


void OUTurbParam::AddParams(PRM prm) {
    StDecay = 1.;
    prmAddParam(prm,"StDecay",paramDouble,&StDecay,
                sizeof(double),"StDecay",
                "<OU Turb driving decay time> = 1.");
    StEnergy = 0.0002;
    prmAddParam(prm,"StEnergy",paramDouble,&StEnergy,
                sizeof(double),"StEnergy",
                "<OU Turb driving Energy> = 0.0002");
    StDtFreq = 0.005;
    prmAddParam(prm,"StDtFreq",paramDouble,&StDtFreq,
                sizeof(double),"StDtFreq",
                "<OU Turb driving mode update timeStep> = 0.005");
    StKmin = 6.27;
    prmAddParam(prm,"StKmin",paramDouble,&StKmin,
                sizeof(double),"StKmin",
                "<OU Turb driving k min> = 6.27");
    StKmax = 12.57;
    prmAddParam(prm,"StKmax",paramDouble,&StKmax,
                sizeof(double),"StKmax",
                "<OU Turb driving k max> = 12.57");
    StSolWeight = 1.;
    prmAddParam(prm,"StSolWeight",paramDouble,&StSolWeight,
                sizeof(double),"StSolWeight",
                "<OU Turb driving mode Solenoidal fraction> = 1");
    StAmplFac = 1.;
    prmAddParam(prm,"StAmplFac",paramDouble,&StAmplFac,
                sizeof(double),"StAmplFac",
                "<OU Turb driving amplitude factor> = 1.");
    StScaleHeight = 1e30;
    prmAddParam(prm,"StScaleHeight",paramDouble,&StScaleHeight,
                sizeof(double),"StScaleHeight",
                "<OU Turb driving Scale Height (Gaussian)> = 1e30");
    StStartTime = 2e30;
    prmAddParam(prm,"StStartTime",paramDouble,&StStartTime,
        sizeof(double),"StStartTime",
                "<OU Turb driving start time -- for setting correct sequence> = ic time");

    StSeed = 42;
    prmAddParam(prm,"StSeed",paramInt,&StSeed,
                sizeof(int),"StSeed",
                "<OU Turb driving seed> = 42");
    StSpectForm = 0;
    prmAddParam(prm,"StSpectForm",paramInt,&StSpectForm,
                sizeof(int),"StSpectForm",
                "<OU Turb driving Spectral Form> = 0");
    StCorrectBulkMotion = 1;
    prmAddParam(prm,"StCorrectBulkMotion",paramInt,
                &StCorrectBulkMotion,
                sizeof(int),"StCorrectBulkMotion",
                "<remove global gas velocity/acceleration mode> = 1");
    StCorrectMeanForce = 1;
    prmAddParam(prm,"StCorrectMeanForce",paramInt,
                &StCorrectMeanForce,
                sizeof(int),"StCorrectMeanForce",
                "<subtract mass-weighted mean forcing acceleration> = 1");
    StSynchronousDriving = 1;
    prmAddParam(prm,"StSynchronousDriving",paramInt,
                &StSynchronousDriving,
                sizeof(int),"StSynchronousDriving",
                "<0=original driving, 1=stored particle driving> = 1");
    StForcingFile[0] = '\0';
    prmAddParam(prm,"StForcingFile",paramString,StForcingFile,
                sizeof(StForcingFile),"StForcingFile",
                "<PHANTOM forcing.dat path; empty generates OU modes>");
    dBoxSize = 1.;
    }


OUTurb::OUTurb(const OUTurbParam &param, double dTime, int bRestart)
    {
    int ikx, iky, ikz;
    double kx,ky,kz,k;
    double ampl;
    int ikxmax,ikymax,ikzmax;
    double kc, amin;
    double BoxSize = param.dBoxSize;
    double StSolWeightNorm;
    struct outurbFileHeader fileHeader;

    if (!(isfinite(BoxSize) && BoxSize > 0.) ||
        !(isfinite(dTime)) ||
        !(isfinite(param.StDecay) && param.StDecay > 0.) ||
        !(isfinite(param.StEnergy) && param.StEnergy >= 0.) ||
        !(isfinite(param.StDtFreq) && param.StDtFreq > 0.) ||
        !isfinite(param.StStartTime) ||
        !(isfinite(param.StKmin) && param.StKmin > 0.) ||
        !(isfinite(param.StKmax) &&
          param.StKmax >= param.StKmin) ||
        !(isfinite(param.StSolWeight) &&
          param.StSolWeight >= 0. && param.StSolWeight <= 1.) ||
        !(isfinite(param.StAmplFac)) ||
        !(isfinite(param.StScaleHeight) &&
          param.StScaleHeight > 0.) ||
        param.StSpectForm < 0 || param.StSpectForm > 3 ||
        (param.StCorrectBulkMotion != 0 &&
         param.StCorrectBulkMotion != 1) ||
        (param.StCorrectMeanForce != 0 &&
         param.StCorrectMeanForce != 1) ||
        (param.StSynchronousDriving < 0 ||
         param.StSynchronousDriving > 1) ||
        (param.StSpectForm == 1 &&
         param.StKmax == param.StKmin))
        CkAbort("OUturb: invalid forcing parameters or box/time\n");

    if (param.StStartTime > 1e30) {
        if (bRestart)
            CkAbort("OUturb: ERROR: Restarting without StStartTime specified:  Random sequence inconsistent\n");
        CkError("OUturb: WARNING: StStartTime not specified:  Cannot restart this run from an output, only from a checkpoint.\n");
        }
    else if (param.StStartTime > dTime +
                 32.*DBL_EPSILON*fmax(1.,fabs(dTime)))
        CkAbort("OUturb: StStartTime must be finite and no later than the current time\n");

    StDecay = param.StDecay;
    StEnergy = param.StEnergy;
    StDtFreq = param.StDtFreq;
    StKmin = param.StKmin;
    StKmax = param.StKmax;
    StSolWeight = param.StSolWeight;
    StSpectForm = param.StSpectForm;
    StFile = NULL;
    StFileBigEndian = 0;
    StFileSteps = 0;
    StFileRecordBytes = 0;
    forcing.dScaleHeight = param.StScaleHeight;

    StOUVar = sqrt(StEnergy/StDecay);
    if (param.StForcingFile[0]) {
        StFile = outurb_file_header(param.StForcingFile,&fileHeader);
        StFileBigEndian = fileHeader.bigEndian;
        StFileSteps = fileHeader.steps;
        StFileRecordBytes = fileHeader.recordBytes;
        forcing.vMode.resize(3*fileHeader.modes);
        forcing.vAka.resize(3*fileHeader.modes);
        forcing.vAkb.resize(3*fileHeader.modes);
        forcing.vAmpl.resize(fileHeader.modes);
        vOUPhases.resize(6*fileHeader.modes);
        StSolWeightNorm = fileHeader.norm;
        fileReadStep(0);
        }
    else {
        // Without periodic boundaries dxPeriod can be 0, i.e. 1e38
        if (!(BoxSize*StKmax/2./M_PI < INT_MAX))
            CkAbort("OUturb: dxPeriod %g is too large for the driving modes\n", BoxSize);
        ikxmax = BoxSize*StKmax/2./M_PI;
        ikymax = BoxSize*StKmax/2./M_PI;
        ikzmax = BoxSize*StKmax/2./M_PI;

        kc = 0.5*(StKmin+StKmax);
        amin = 0.;

        StSolWeightNorm = sqrt(3.0/3.0)*sqrt(3.0)*1.0/sqrt(1.0-2.0*StSolWeight+3.0*StSolWeight*StSolWeight);

        for(ikx = 0;ikx <= ikxmax; ikx++)
            {
            kx = 2.*M_PI*ikx/BoxSize;

            for(iky = 0;iky <= ikymax; iky++)
                {
                ky = 2.*M_PI*iky/BoxSize;

                for(ikz = 0;ikz <= ikzmax; ikz++)
                    {
                    kz = 2.*M_PI*ikz/BoxSize;

                    k = sqrt(kx*kx+ky*ky+kz*kz);
                    if(k>=StKmin && k<=StKmax)
                        {
                        ampl = 0.;
                        if(StSpectForm == 0)
                            {
                            ampl = 1.;
                            }
                        else if(StSpectForm ==  1)
                            {
                            ampl = 4.0*(amin-1.0)/((StKmax-StKmin)*(StKmax-StKmin))*((k-kc)*(k-kc))+1.0;
                            }
                        else if(StSpectForm == 2)
                            {
                            ampl = pow(StKmin,5./3)/pow(k,5./3);
                            }
                        else if(StSpectForm == 3)
                            {
                            ampl = pow(StKmin,2.)/pow(k,2.);
                            }

                        auto addMode = [&](double mx, double my, double mz) {
                            forcing.vAmpl.push_back(ampl);
                            forcing.vMode.push_back(mx);
                            forcing.vMode.push_back(my);
                            forcing.vMode.push_back(mz);
                            };
                        addMode(kx, ky, kz);
                        addMode(kx, -ky, kz);
                        addMode(kx, ky, -kz);
                        addMode(kx, -ky, -kz);
                        }
                    }
                }
            }

        CkPrintf("OUturb: using %d modes (index limits %d %d %d)\n",
                 (int) forcing.vAmpl.size(),ikxmax,ikymax,ikzmax);

        if (forcing.vAmpl.size() == 0)
            CkAbort("OUturb: no Fourier modes lie in [StKmin,StKmax]\n");

        forcing.vAka.resize(forcing.vMode.size());
        forcing.vAkb.resize(forcing.vMode.size());
        vOUPhases.resize(6*forcing.vAmpl.size());

        StRng = Rand(param.StSeed);

        initOUSeq();
        calcPhases();
        }
    forcing.dNorm = 2.*param.StAmplFac*StSolWeightNorm;

    dTimeOrigin = (param.StStartTime <= 1e30 ? param.StStartTime : dTime);
    dTimeLast = dTimeOrigin;
    StUpdateIndex = 0;
    setTime(dTime);
    }

OUTurb::~OUTurb()
    {
    if (StFile != NULL) fclose(StFile);
    }

void OUTurb::initOUSeq()
    {
    for(unsigned int i = 0;i<vOUPhases.size();i++)
        {
        vOUPhases[i] = grn()*StOUVar;
        }
    }

void OUTurb::updateOUSeq()
    {
    double damping = exp( -StDtFreq/StDecay);
    double innovation = sqrt(fmax(0.,1.-damping*damping));

    for(unsigned int i = 0;i<vOUPhases.size();i++)
        {
        vOUPhases[i] = vOUPhases[i] * damping +
            StOUVar * innovation*grn();
        }
    }

double OUTurb::grn()
    {
    /* Rand::dbl may return exactly zero, which would make Box--Muller take
     * log(1/0); redraw it. */
    double r0;
    do r0 = StRng.dbl(); while (r0 == 0.);
    double r1 = StRng.dbl();

    return sqrt(2. * log(1. / r0) ) * cos(2. * M_PI * r1);
    }

void OUTurb::calcPhases()
    {
    const std::vector<double> &mode = forcing.vMode;
    for(unsigned int i = 0; i < forcing.vAmpl.size();i++)
        {
        double ka = 0.;
        double kb = 0.;
        double kk = 0.;

        for(int j = 0; j<3;j++)
            {
            kk += mode[3*i+j]*mode[3*i+j];
            ka += mode[3*i+j]*vOUPhases[6*i+2*j+1];
            kb += mode[3*i+j]*vOUPhases[6*i+2*j+0];
            }
        for(int j = 0; j<3;j++)
            {
            double diva = mode[3*i+j]*ka/kk;
            double divb = mode[3*i+j]*kb/kk;
            double curla = vOUPhases[6*i+2*j+0] - divb;
            double curlb = vOUPhases[6*i+2*j+1] - diva;

            forcing.vAka[3*i+j] = StSolWeight*curla+(1.-StSolWeight)*divb;
            forcing.vAkb[3*i+j] = StSolWeight*curlb+(1.-StSolWeight)*diva;
            }
        }
    }

void OUTurb::setTime(double dTime)
    {
    long double index;
    uint64_t target;
    int changed = 0;
    double scale = fmax(1.,fmax(fabs(dTime),fabs(dTimeLast)));
    /* Snap only a tiny neighbourhood of an update boundary.  The interval
     * term also covers rounding in the integrator's repeated time additions.
     * The OU clock itself never accumulates time by repeated addition. */
    double tolerance = fmax(64.*DBL_EPSILON*scale,
                            1.e-9*StDtFreq);

    if (!isfinite(dTime) || dTime < dTimeLast - tolerance)
        CkAbort("OUturb: invalid/non-monotonic force time %g after %g\n",
                dTime,dTimeLast);

    index = floorl(((long double)dTime - dTimeOrigin + tolerance)
                    / StDtFreq);
    if (index < 0.L || index >= 18446744073709551616.L)
        CkAbort("OUturb: force time exceeds the supported update count\n");
    target = (uint64_t)index;
    if (StFile != NULL) {
        if (dTime > StFileSteps*StDtFreq + tolerance)
            outurb_file_error("requested time exceeds the published sequence; no wrapping");
        if (target > StUpdateIndex) {
            fileReadStep(target);
            StUpdateIndex = target;
            }
        }
    else {
    while (StUpdateIndex < target) {
        updateOUSeq();
        ++StUpdateIndex;
        changed = 1;
        }
        }
    dTimeLast = fmax(dTime,dTimeLast);
    if (changed) calcPhases();
    }

/* Shared raw Fourier evaluator. It neither advances the OU clock nor
 * changes particle state; original and stored paths use identical math. */
Vector3D<double> OUTurbForcing::accel(const Vector3D<cosmoType> &r) const
    {
    double fx = 0., fy = 0., fz = 0.;
    double u, vfac;
    for (unsigned int m = 0; m < vAmpl.size(); ++m) {
        double kxx = vMode[3*m+0]*r.x;
        double kyy = vMode[3*m+1]*r.y;
        double kzz = vMode[3*m+2]*r.z;
        double kdotx = kxx+kyy+kzz;
        double ampl = vAmpl[m];
        double realt = cos(kdotx), imagt = sin(kdotx);
        fx += ampl*(vAka[3*m+0]*realt-vAkb[3*m+0]*imagt);
        fy += ampl*(vAka[3*m+1]*realt-vAkb[3*m+1]*imagt);
        fz += ampl*(vAka[3*m+2]*realt-vAkb[3*m+2]*imagt);
        }
    fx *= dNorm;
    fy *= dNorm;
    fz *= dNorm;
    u = r.z/dScaleHeight;
    vfac = exp(-0.5*u*u);
    return Vector3D<double>(fx*vfac, fy*vfac, fz*vfac);
    }

/*
 * One driving pass over the gas of this TreePiece.  The passes never
 * alter velocity/predictors or repeat SPH, except the bulk motion
 * correction; the stored ones only replace the driving component of an
 * existing total acceleration.
 */
void TreePiece::outurbPass(int iOperation, const OUTurbForcing &forcing,
                           int iActiveRung, int bUpdateCached,
                           Vector3D<double> vMean, Vector3D<double> aMean,
                           const CkCallback& cb)
{
    OUTurbSums sums = {0.0, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};

    if (iOperation == OUTURB_OP_ADD_ACCEL || iOperation == OUTURB_OP_ADD_STORED)
        CkAssert(bBucketsInited);
    for(unsigned int i = 1; i <= myNumParticles; ++i) {
        GravityParticle *p = &myParticles[i];
        if (!TYPETest(p, TYPE_GAS)) continue;
        Vector3D<double> acc;   // driving (or total) acceleration to sum
        switch (iOperation) {
        case OUTURB_OP_STORE_RAW:
            /* Initial force construction has no old cached component. */
            if (bUpdateCached) p->treeAcceleration -= p->TurbAcc();
            p->TurbAcc() = forcing.accel(p->position);
            acc = p->TurbAcc();
            break;
        case OUTURB_OP_CENTER_STORED:
            p->TurbAcc() -= aMean;
            if (bUpdateCached) p->treeAcceleration += p->TurbAcc();
            acc = p->TurbAcc();
            break;
        case OUTURB_OP_ADD_STORED:
            if (p->rung < iActiveRung) continue;
            p->treeAcceleration += p->TurbAcc();
            acc = p->TurbAcc();
            break;
        case OUTURB_OP_ADD_ACCEL:
            if (p->rung < iActiveRung) continue;
            acc = forcing.accel(p->position);
            p->treeAcceleration += acc;
            break;
        case OUTURB_OP_SUBTRACT_MEAN_ACCEL:
            if (p->rung >= iActiveRung) p->treeAcceleration -= aMean;
            continue;
        case OUTURB_OP_MEASURE_BULK:
            acc = p->treeAcceleration;
            for (int j = 0; j < 3; ++j)
                sums.dMomentum[j] += p->mass*p->velocity[j];
            break;
        case OUTURB_OP_SUBTRACT_BULK:
            p->velocity -= vMean;
            p->vPred() -= vMean;
            p->treeAcceleration -= aMean;
            continue;
        default:
            CkAbort("OUturb: unknown driving operation %d\n", iOperation);
        }
        sums.dMass += p->mass;
        for (int j = 0; j < 3; ++j)
            sums.dMassAccel[j] += p->mass*acc[j];
    }
    contribute(sizeof(sums), &sums, CkReduction::sum_double, cb);
}

///
/// @brief Create the OU driving sequence at the current time.
///
/// Called at the start and at every restart; the sequence is replayed from
/// its origin, so it continues as if the run had not stopped.
///
void Main::initOuturb()
{
    double startTime = CkWallTimer();

    outurbReadFileParams(param.outurb);
    delete outurb;
    outurb = new OUTurb(param.outurb, dTime, bIsRestarting);
    // param is checkpointed: a checkpoint restart then replays from the
    // origin also when StStartTime was not given.
    param.outurb.StStartTime = outurb->timeOrigin();
    CkPrintf("OUturb: Init Completed, Wallclock: %f secs\n\n",
             CkWallTimer() - startTime);
}

/// @brief Run one driving pass (OUTURB_OP_*) over all gas.
/// @return Gas mass, mass-weighted acceleration and momentum of the pass
OUTurbSums Main::outurbPass(int iOperation, int iActiveRung, int bUpdateCached,
                            const Vector3D<double> &vMean,
                            const Vector3D<double> &aMean)
{
    CkReductionMsg *msg;
    treeProxy.outurbPass(iOperation, outurb->forcing, iActiveRung,
                         bUpdateCached, vMean, aMean,
                         CkCallbackResumeThread((void*&)msg));
    OUTurbSums sums = *(OUTurbSums *)msg->getData();
    delete msg;

    bool bFinite = isfinite(sums.dMass);
    for (int j = 0; j < 3; ++j)
        bFinite = bFinite && isfinite(sums.dMassAccel[j])
            && isfinite(sums.dMomentum[j]);
    if (!bFinite)
        CkAbort("OUturb: non-finite gas state or driving force\n");
    return sums;
}

///
/// @brief Refresh the stored driving sample (StSynchronousDriving).
/// @param bUpdateCached Also swap the new sample for the old one in the
/// accelerations of the last force calculation.
///
/// Called at the start of every big step, so all gas is driven by the
/// same, mean-free sample over the whole step.
///
void Main::outurbBeginStep(int bUpdateCached)
{
    const Vector3D<double> zero(0.0);
    Vector3D<double> aMean(0.0);

    /* Only stored driving holds corrected particle samples over a base step. */
    if (!param.outurb.StSynchronousDriving) return;

    outurb->setTime(dTime);
    OUTurbSums out = outurbPass(OUTURB_OP_STORE_RAW, 0, bUpdateCached,
                                zero, zero);
    if (param.outurb.StCorrectMeanForce && out.dMass > 0.)
        aMean = Vector3D<double>(out.dMassAccel)/out.dMass;
    outurbPass(OUTURB_OP_CENTER_STORED, 0, bUpdateCached, zero, aMean);
}

/// @brief Add the driving acceleration to the active gas.
/// @param iActiveRung Rung (and higher) of the force calculation
void Main::outurbAccel(int iActiveRung)
{
    const Vector3D<double> zero(0.0);

    if (param.outurb.StSynchronousDriving) {
        outurbPass(OUTURB_OP_ADD_STORED, iActiveRung, 0, zero, zero);
        return;
        }
    outurb->setTime(dTime);
    OUTurbSums out = outurbPass(OUTURB_OP_ADD_ACCEL, iActiveRung, 0,
                                zero, zero);
    if (!param.outurb.StCorrectMeanForce || out.dMass == 0.) return;

    outurbPass(OUTURB_OP_SUBTRACT_MEAN_ACCEL, iActiveRung, 0, zero,
               Vector3D<double>(out.dMassAccel)/out.dMass);
}

/// @brief Remove the gas bulk velocity and mean acceleration after a big
/// step (StCorrectBulkMotion).
void Main::outurbCorrectBulkMotion()
{
    const Vector3D<double> zero(0.0);

    if (!param.outurb.StCorrectBulkMotion) return;

    OUTurbSums out = outurbPass(OUTURB_OP_MEASURE_BULK, 0, 0, zero, zero);
    if (out.dMass == 0.) return;

    outurbPass(OUTURB_OP_SUBTRACT_BULK, 0, 0,
               Vector3D<double>(out.dMomentum)/out.dMass,
               Vector3D<double>(out.dMassAccel)/out.dMass);
}

#endif /* OUTURBDRIVER */
