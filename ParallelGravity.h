/** @file ParallelGravity.h
 */

#ifndef PARALLELGRAVITY_H
#define PARALLELGRAVITY_H

#include "config.h"
#include <string>
#include <map>
#include <functional>
#include <vector>
#include <algorithm>

#include "pup_stl.h"
#include "ckio.h"

#include "Vector3D.h"
#include "tree_xdr.h"
#include "TipsyFile.h"
#include "SFC.h"
#include "TreeNode.h"
#include "GenericTreeNode.h"
#include "Interval.h"
#include "parameters.h"
#include "param.h"
#include "dumpframe.h"
#include <liveViz.h>

#include "rand.h"

#include "TaggedVector3D.h"

#include "codes.h"
#include "CacheInterface.h"

#ifdef SPCUDA
#include "EwaldCUDA.h"
#endif

#ifdef CUDA
#include "cuda_typedef.h"
#include "hapi.h"
#ifdef CUDACOOL
#include "CoolGPU.h"
#endif
#endif

#include "keytype.h"

PUPbytes(InDumpFrame);
// Entry arguments, defined below
struct KickArgs;
struct UDotArgs;
struct DriftArgs;
struct AdjustArgs;
struct CoolTimeArgs;
PUPbytes(COOL);
PUPbytes(COOLPARAM);

#ifdef HPM_COUNTER
#include <libhpm.h>
#endif

#include <map>

#define MERGE_REMOTE_REQUESTS_VERBOSE(X) /*CkPrintf x*/

/// @brief CkAssert() replacement works even in production mode.
inline void CkMustAssert(bool cond, const char *err)
{
    if (!cond) CkAbort("%s", err);
}

using namespace std;

using namespace Tree;

/// Load balancers that need the spatial information.
enum LBStrategy{
  Null=0,
  Multistep,
  Orb3d,
  Multistep_notopo,
  MultistepNode_notopo,
  Orb3d_notopo,
  MultistepOrb,
  Multistep_SFC,
  HierarchOrb
};
PUPbytes(LBStrategy);

#ifdef SELECTIVE_TRACING
enum TraceState {
  TraceNormal = 0,
  TraceSkip
};
#endif

/// Possible domain decomposition methods
enum DomainsDec {
    SFC_dec=0,	// Space Filling Curve with Morton ordering
    Oct_dec=1, 	// Oct tree
    ORB_dec=2,	// Bisect the longest axis, balancing particles
    SFC_peano_dec=3,	// SFC with Peano-Hilbert ordering
    SFC_peano_dec_3D=4, // Joachim Stadel's implementation of P-H ordering
    SFC_peano_dec_2D=5,	// 2D version of Peano-Hilbert ordering
    ORB_space_dec=6		// Bisect space
};

/// Directions for sending boundaries
enum NborDir {
  LEFT = 0,
  RIGHT
};
PUPbytes(NborDir);

/// tolerance for unequal pieces in SFC based decompositions.
const double ddTolerance = 0.1;

inline void operator|(PUP::er &p,DomainsDec &d) {
  int di;
  if (p.isUnpacking()) {
    p | di;
    d = (DomainsDec)di;
  } else {
    di = (int)d;
    p | di;
  }
}

#include "GravityParticle.h"

class SmoothParams;

///  Class for new maxOrder broadcast
class NewMaxOrder
{
 public:
    int64_t nMaxOrderGas;
    int64_t nMaxOrderDark;
    int64_t nMaxOrder;
    void pup(PUP::er& p) {
        p| nMaxOrderGas;
        p| nMaxOrderDark;
        p| nMaxOrder;
        }
    };

#include "InOutput.h"

#include "NodeShuffle.h"

#include "ParallelGravity.decl.h"

extern CProxy_Main mainChare;
extern int verbosity;
extern bool _cache;
extern int _nocache;
extern int _cacheLineDepth;
extern unsigned int _yieldPeriod;
extern int _nTPReplicas;
extern DomainsDec domainDecomposition;
extern double dExtraStore;
extern int bLBInactiveLoad;
extern double dLBMoveCost;
extern double dLBActiveCap;
extern int bWorkDD;
extern double dWorkDDCap;
extern int nWorkDDFloor;
extern double dWorkDDReserve;
extern int gravActiveBox;
extern double dMaxBalance;
extern double dGlassDamper;
#ifdef SUPERBUBBLE
extern int bThermalCondLinear;
#endif
extern double dSoftQuadFrac;
#ifdef ISOR
extern double dDiskHr;
extern double dDiskq;
#endif
extern int bUseCkLoopPar;
#ifdef CUDACOOL
extern int nGpuGasMinParts;
#endif
extern GenericTrees useTree;
extern CProxy_TreePiece treeProxy;
extern CProxy_Writer writeProxy;
#ifdef REDUCTION_HELPER
extern CProxy_ReductionHelper reductionHelperProxy;
#endif
extern CProxy_LvArray lvProxy;	    // Proxy for the liveViz array
extern CProxy_LvArray smoothProxy;  // Proxy for smooth reduction
extern CProxy_LvArray gravityProxy; // Proxy for gravity reduction
extern CProxy_CoolingMgr coolMgrProxy;
#ifdef PUSH_GRAVITY
extern CProxy_PushGravityMgr pushGravityMgrProxy;
#endif
extern CProxy_TreePiece streamingProxy;
extern CProxy_DataManager dMProxy;
extern CProxy_TreePieceReplica tpReplicaProxy;
extern CProxy_IntraNodeLBManager nodeLBMgrProxy;
extern unsigned int numTreePieces;
extern unsigned int particlesPerChare;
extern int nIOProcessor;

extern CProxy_DumpFrameData dfDataProxy;
extern CProxy_PETreeMerger peTreeMergerProxy;

#ifdef CUDA
extern CProxy_PEList peNodeLocalListProxy;
extern CProxy_PEList peNodeRemoteListProxy;
extern CProxy_PEList peNodeRemoteResumeListProxy;
extern CProxy_PEList pePartLocalListProxy;
extern CProxy_PEList pePartRemoteListProxy;
extern CProxy_PEList pePartRemoteResumeListProxy;

extern CProxy_PEList* PEListProxies[];
extern const int numPEListProxies;
#endif

/// Aggregate the domain decomposition particle exchange per node
extern int bNodeShuffle;
extern CProxy_CkCacheManager<KeyType> cacheGravPart;
extern CProxy_CkCacheManager<KeyType> cacheSmoothPart;
extern CProxy_NodeCache cacheNode;

/// The group ID of your DataManager.  You must set this!
extern CkGroupID dataManagerID;

extern int START_REG;
extern int START_IB;
extern int START_PW;

extern int boundaryEvaluationUE;
extern int weightBalanceUE;
extern int networkProgressUE;
extern int nodeForceUE;
extern int partForceUE;

extern int tbFlushRequestsUE;
extern int prefetchDoneUE;

extern int _prefetch;
extern int _gravPartShare;
extern int _randChunks;
extern int _numChunks;
extern unsigned int bucketSize;

//jetley
extern int localNodesPerReq;
extern int remoteNodesPerReq;
extern int remoteResumeNodesPerReq;
extern int localPartsPerReq;
extern int remotePartsPerReq;
extern int remoteResumePartsPerReq;

extern cosmoType theta;
extern cosmoType thetaMono;

extern int numInitDecompBins;
extern int octRefineLevel;

/// @brief Message to efficiently start entry methods with no arguments.
class dummyMsg : public CMessage_dummyMsg{
public:
};

#if COSMO_STATS > 0
class TreePieceStatistics {
  u_int64_t nodesOpenedLocal;
  u_int64_t nodesOpenedRemote;
  u_int64_t nodeInterLocal;
  u_int64_t nodeInterRemote;
  u_int64_t particleInterLocal;
  u_int64_t particleInterRemote;
  u_int64_t openCriterionCalls;
  int nActive;

  TreePieceStatistics() : nodesOpenedLocal(0), nodesOpenedRemote(0),
      nodeInterLocal(0), nodeInterRemote(0), particleInterLocal(0),
      particleInterRemote(0), openCriterionCalls(0), nActive(0) { }

 public:
  TreePieceStatistics(u_int64_t nol, u_int64_t nor, u_int64_t occ, u_int64_t nil, u_int64_t nir,
		      u_int64_t pil, u_int64_t pir, int na) :
      nodesOpenedLocal(nol), nodesOpenedRemote(nor), nodeInterLocal(nil),
      nodeInterRemote(nir), particleInterLocal(pil), particleInterRemote(pir),
      openCriterionCalls(occ), nActive(na) { }

  void printTo(CkOStream &os) {
    os << "  TreePiece: " << nActive << " particles active." << endl;
    os << "  TreePiece: " << nodesOpenedLocal << " local nodes opened, ";
    os << nodesOpenedRemote << " remote" << endl;
    os << "  TreePiece: " << openCriterionCalls << " num of open criterion calls" << endl;
    os << "  TreePiece: " << nodeInterLocal << " local particle-node interactions, ";
    os << nodeInterRemote << " remote" << endl;
    os << "  TreePiece: " << particleInterLocal << " local particle-particle interactions, ";
    os << particleInterRemote << " remote" << endl;
    os << "  TreePiece: "
       << (particleInterLocal + particleInterRemote)/(double) nActive
       << " particles, "
       << (nodeInterLocal + nodeInterRemote)/(double) nActive
       << " nodes per particle" << endl;
  }

  static CkReduction::reducerType sum;

  static CkReductionMsg *sumFn(int nMsg, CkReductionMsg **msgs) {
    TreePieceStatistics ret;
    for (int i=0; i<nMsg; ++i) {
      CkAssert(msgs[i]->getSize() == sizeof(TreePieceStatistics));
      TreePieceStatistics *data = (TreePieceStatistics *)msgs[i]->getData();
      ret.nodesOpenedLocal += data->nodesOpenedLocal;
      ret.nodesOpenedRemote += data->nodesOpenedRemote;
      ret.openCriterionCalls += data->openCriterionCalls;
      ret.nodeInterLocal += data->nodeInterLocal;
      ret.nodeInterRemote += data->nodeInterRemote;
      ret.particleInterLocal += data->particleInterLocal;
      ret.particleInterRemote += data->particleInterRemote;
      ret.nActive += data->nActive;
    }
    return CkReductionMsg::buildNew(sizeof(TreePieceStatistics), &ret);
  }
};
#endif

/// @brief Message to start a remote gravity walk.
class ComputeChunkMsg : public CMessage_ComputeChunkMsg {
  ComputeChunkMsg() {} // not available
 public:
  int chunkNum;

  ComputeChunkMsg(int i) : chunkNum(i) {
  }
};

/// @brief Message for evaluating splits for the ORB domain decomposition
///
/// This message contains the splitting dimensions and values for an
/// ORB tree.  The size arrays pos and dim are set by arguments to
/// the new() operator, but should be equal to length.
class ORBSplittersMsg : public CMessage_ORBSplittersMsg{
public:
  /// Number of splits
  int length;
  /// Positions of splits
  double *pos;
  /// Dimension of splits
  char *dim;
  /// Callback for reduction of particle counts
  CkCallback cb;

  ORBSplittersMsg(int len, CkCallback callback): length (len), cb(callback) {}

};

/// Message for shuffling particles during domain decomposition
class ParticleShuffleMsg : public CMessage_ParticleShuffleMsg{
public:
    int nloads;
    int n;
    int nSPH;
    int nStar;
    double *loads;
    unsigned int *parts_per_phase;
    GravityParticle *particles;
    extraSPHData *pGas;
    extraStarData *pStar;
    ParticleShuffleMsg(int nload, int npart, int nsph, int nstar): 
      nloads(nload), n(npart), nSPH(nsph), nStar(nstar) {}
};


#ifndef NODE_SHUFFLE_CHUNK_BYTES
#define NODE_SHUFFLE_CHUNK_BYTES ((size_t)1 << 30)
#endif

/// @brief One node-to-node share of the domain decomposition particle
/// exchange, on either side.
///
/// Between processes: the bin table and per-phase loads travel as
/// marshalled arrays and the particle, gas and star data as one byte
/// buffer (`data`), sent as nocopypost chunks of at most
/// NODE_SHUFFLE_CHUNK_BYTES each and owned here on the sending side
/// until every chunk has been sent and on the receiving side until every
/// destination piece has copied its bins out.  Inside a process:
/// no buffer; the bins point into the source pieces' own arrays
/// (selfSources).  TreePieces only ever see this holder.
struct NodeShuffleBuf {
    int srcNode;
    int nBins;
    int nPart;
    int nGas;
    int nStar;
    int nLoads;
    /// receiver: bins not yet consumed by their TreePiece
    int nPending;
    ShuffleBin *bins;
    double *loads;
    unsigned int *parts_per_phase;
    /// Inter-process: one byte buffer holding particles, then pGas,
    /// then pStar (each 16-byte aligned), transferred in nChunks()
    /// nocopypost chunks.  NULL for the intra-process holder.
    char *data;
    size_t nBytes;
    /// chunks whose send (sender) or landing (receiver) is outstanding
    int nChunksPending;
    GravityParticle *particles;
    extraSPHData *pGas;
    extraStarData *pStar;

    /// Intra-process mode: bins point into the source pieces' own
    /// arrays (ShuffleBin::srcIndex selects the entry, srcFirst the
    /// offset).  The arrays are owned here from the handoff in
    /// TreePiece::fillNodeShuffle until the holder is freed, so the
    /// particles that stay inside the process are copied once, by the
    /// destination piece, with no intermediate buffer.
    struct SelfSource {
        GravityParticle *particles;
        extraSPHData *pGas;
        extraStarData *pStar;
    };
    std::vector<SelfSource> selfSources;
    bool isSelf() const { return !selfSources.empty(); }

    static size_t alignUp(size_t n) { return (n + 15) & ~(size_t)15; }
    static size_t offGas(int npart) {
        return alignUp((size_t)npart*sizeof(GravityParticle));
    }
    static size_t offStar(int npart, int ngas) {
        return offGas(npart) + alignUp((size_t)ngas*sizeof(extraSPHData));
    }
    /// Size of the owned data buffer; never zero so that it is always a
    /// valid buffer to send or post.
    static size_t dataBytes(int npart, int ngas, int nstar) {
        size_t n = offStar(npart, ngas)
            + alignUp((size_t)nstar*sizeof(extraStarData));
        return n > 0 ? n : 16;
    }
    /// Chunks of at most NODE_SHUFFLE_CHUNK_BYTES that carry `data`
    /// (the zero-copy API and InfiniBand messages are limited to 2 GiB)
    int nChunks() const {
        return (int)((nBytes + NODE_SHUFFLE_CHUNK_BYTES - 1)
                     / NODE_SHUFFLE_CHUNK_BYTES);
    }

    /// Inter-process holder (send or receive side)
    NodeShuffleBuf(int srcnode, int nbins, int npart, int ngas, int nstar,
                   int nloads)
        : srcNode(srcnode), nBins(nbins), nPart(npart), nGas(ngas),
          nStar(nstar), nLoads(nloads), nPending(0), nChunksPending(0) {
        bins = new ShuffleBin[nbins > 0 ? nbins : 1];
        loads = new double[nloads > 0 ? nloads : 1];
        parts_per_phase = new unsigned int[nloads > 0 ? nloads : 1];
        nBytes = dataBytes(npart, ngas, nstar);
        data = new char[nBytes];
        particles = (GravityParticle *)data;
        pGas = (extraSPHData *)(data + offGas(npart));
        pStar = (extraStarData *)(data + offStar(npart, ngas));
    }
    /// Intra-process holder: bins and loads only; particle arrays come
    /// from the nsources local pieces by handoff.
    NodeShuffleBuf(int srcnode, int nbins, int nloads, int nsources)
        : srcNode(srcnode), nBins(nbins), nPart(0), nGas(0), nStar(0),
          nLoads(nloads), nPending(0), data(NULL), nBytes(0),
          nChunksPending(0), particles(NULL), pGas(NULL), pStar(NULL) {
        bins = new ShuffleBin[nbins > 0 ? nbins : 1];
        loads = new double[nloads > 0 ? nloads : 1];
        parts_per_phase = new unsigned int[nloads > 0 ? nloads : 1];
        SelfSource none = {NULL, NULL, NULL};
        selfSources.assign(nsources > 0 ? nsources : 1, none);
    }
    ~NodeShuffleBuf() {
        delete[] bins;
        delete[] loads;
        delete[] parts_per_phase;
        delete[] data;
        for(size_t i = 0; i < selfSources.size(); i++) {
            delete[] selfSources[i].particles;
            delete[] selfSources[i].pGas;
            delete[] selfSources[i].pStar;
        }
    }
};

#ifdef PUSH_GRAVITY
/// @brief An active bucket sent for push gravity: the geometry the
/// opening criterion needs, and its particle range in the sent data.
/// Plain data only (no tree node with its vtable), so it can cross
/// processes.
struct PushBucket {
  OrientedBox<cosmoType> boundingBox;
  Vector3D<cosmoType> center;
  cosmoType soft;
#ifdef HEXADECAPOLE
  cosmoType softMin;            ///< smallest particle softening
#endif
  int firstParticle, lastParticle;
};
#endif

#ifdef CUDA
struct fillGPUMsg: public CMessage_fillGPUMsg {
  int partIndex;
  int nParts;
  int activeIndex;   ///< this piece's first entry in the active list
};
#endif

/// Class to count added and deleted particles
class CountSetPart 
{
 public:
    int index;			/* chare index */
    int nAddGas;
    int nDelGas;
    int nAddDark;
    int nDelDark;
    int nAddStar;
    int nDelStar;

    void pup(PUP::er& p) {
	p | index;
	p | nAddGas;
	p | nDelGas;
	p | nAddDark;
	p | nDelDark;
	p | nAddStar;
	p | nDelStar;
	}
    };

/*
 * Multistepping routines
 *
 * Each major timestep can have MAXSUBSTEPS substeps where MAXSUBSTEPS
 * is a large power of 2 that can fit in an integer: 1 << MAXRUNG,
 * with MAXRUNG something like 30.
 * A given particle is on a "Rung" such that it takes 1 << Rung
 * substeps per major timestep.  That is, it's force is updated every
 * 1 << (MAXRUNG - Rung) smallest substeps.
 *
 * Needed routines:
 * DtToRung(): take an ideal timestep, the major timestep and
 * determine a rung.
 */

const int MAXRUNG = 30;
const int MAXSUBSTEPS = 1 << MAXRUNG;
const double MAXSUBSTEPS_INV = 1 / (double)MAXSUBSTEPS;

#ifdef CORRPARTITION
/// CORRPARTITION ball radius fBall (= 2h) of a gas particle: the sphere
/// that holds nSmooth times its mass at its density fDensity.
inline double corrPartitionBall(double mass, double fDensity, int nSmooth)
{
    const double Rkern = 2.0;
    const double hfact3 = 3.0*nSmooth*M_1_PI/(Rkern*Rkern*Rkern*4.0);
    return 2.0*cbrt(mass*hfact3/fDensity);
}

/// CORRPARTITION evolves the density by continuity, so the SPH step needs no
/// density pass: the actives' neighbours are marked from positions and balls
/// alone, and the pre-force pass gives the partition iteration and div v.
/// The entropy cleaning and the Cullen-Dehnen alpha read the density pass,
/// so they keep it.
#if !defined(CORRPARTITION_ENTROPY_CLEANING) && !defined(CULLENALPHA)
#define CORR_NO_DENSITY_PASS
#endif
#endif

#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
/// The density after dt of drho/dt = -rhoDivv (fDivv_PdV, rho div v):
/// linear, or, where that would leave no density, the exponential decay at
/// the starting div v (as uPred backs out of negative energies).
inline double densityStep(double rho, double rhoDivv, double dt)
{
    const double rhoNew = rho - rhoDivv*dt;
    if (rhoNew > 0.0 || rho <= 0.0) return rhoNew;
    return rho*exp(-rhoDivv*dt/rho);
}
#endif

/// @brief Arguments of a kick (TreePiece::kickParticles)
struct KickArgs {
    int iKickRung;
    int bClosing;
    int bNeedVPred;
    int bGasIsothermal;
    double dKickFac[MAXRUNG+1];
    double duKick[MAXRUNG+1];
    double dMaxEnergy;
    double gammam1;
    double dThermalCondSatCoeff;
    double dMultiPhaseMaxTime;
    double dMultiPhaseMinTemp;
    double dEvapCoeff;
    int nSmooth;
};
PUPbytes(KickArgs);

/// @brief Arguments of an update of uDot (TreePiece::updateuDotParticles);
/// activeRung < 0: no update
struct UDotArgs {
    int activeRung;
    int bCool;
    int bUpdateState;
    int bAll;
    int bCkLoop;
    double duDelta[MAXRUNG+1];
    double dStartTime[MAXRUNG+1];
    double gammam1;
    double dResolveJeans;
};
PUPbytes(UDotArgs);

/// @brief Arguments of a drift (TreePiece::drift)
/// @brief Arguments of the gas pressure (TreePiece::gasPressureRange()):
/// those of getAdiabaticGasPressure() and getCoolingGasPressure()
struct GasPressureArgs {
    int bCooling;       ///< the equation of state of the cooling
    double gamma;
    double gammam1;
    double dTuFac;
    double dThermalCondCoeff;
    double dThermalCond2Coeff;
    double dThermalCondSatCoeff;
    double dThermalCond2SatCoeff;
    double dEvapMinTemp;
    double dtFacCourant;
    double dResolveJeans;
};
PUPbytes(GasPressureArgs);

struct DriftArgs {
    double dDelta;
    double dvDelta;
    double duDelta;
    double dMaxEnergy;
    int bNeedVPred;
    int bGasIsothermal;
    int nGrowMass;
    /// > 0 (CORR_NO_DENSITY_PASS, the sweep over all particles of a
    /// substep, with dBallMaxFac): the sweep also does the all-gas part of
    /// corrStartSph() for the SPH step that follows, with this nSmooth
    int nSmoothCorr;
    /// > 0 (CORR_NO_DENSITY_PASS, the sweep over all particles of a
    /// substep): the sweep first ends the last SPH step for the gas that
    /// was no centre of its passes, fBallMax = dBallMaxFac*fBall, and
    /// clears the flags of the centres
    double dBallMaxFac;
    /// With nSmoothCorr: the sweep also sets the gas pressure of the SPH
    /// step that follows (getGasPressure())
    int bPressure;
    GasPressureArgs press;
    /// A periodic box: the particles that cross its edge stay where the
    /// drift puts them, up to a quarter period beyond it, so that they
    /// stay in the buckets of the keys the substep may keep
    /// (staleKeysOK()); assignKeysBox() wraps them
    int bDeferWrap;
};
PUPbytes(DriftArgs);

/// @brief Arguments of TreePiece::adjust
struct AdjustArgs {
    int iKickRung;
    int bEpsAccStep;
    int bEpsAccH;
    int bGravStep;
    int bSphStep;
    int bDoGas;
    double dEta;
    double dEtaCourant;
    double dEtauDot;
    double dDiffCoeff;
    double dEtaDiffusion;
    double dDelta;
    double dAccFac;
    double dCosmoFac;
    double dhMinOverSoft;
    double dResolveJeans;
    double dFDMDtFac;
};
PUPbytes(AdjustArgs);

/// @brief The cooling time an entry sets (DataManager::coolingSetTimeGen;
/// iGen 0: none)
struct CoolTimeArgs {
    int iGen;
    double z;
    double dTime;
};
PUPbytes(CoolTimeArgs);

/// @brief Given a rung, return the number of substeps in one big step.
inline int RungToSubsteps(int iRung) {
  CkAssert(iRung <= MAXRUNG);
  return 1 << (MAXRUNG - iRung);
}

/// @brief Given the size of the big step, and a desired timestep,
/// return the rung of the largest timestep less than dTideal.
inline int DtToRung(double dDelta, double dTideal) {
  int iSteps = (int) ceil(dDelta/dTideal);

  int iRung = 0;
  iSteps--;
  while(iSteps > 0) {
    iRung++;
    iSteps >>= 1;
  }
  return iRung;
}

/// @brief Given the size of the big step, and a rung, return the
/// corresponding timestep size.
inline double RungToDt(double dDelta, int iRung) {
  return dDelta*RungToSubsteps(iRung)*MAXSUBSTEPS_INV;
}

/// @brief slot in MultistepLB to hold feedback phase load information
const int PHASE_FEEDBACK = MAXRUNG + 1;

/// @brief Pressure floor to force Jeans length to be larger than the
/// spatial resolution.

inline double PoverRhoFloorJeans(double dResolveJeans, GravityParticle *p)
{
    /*
     * Add pressure floor to keep Jeans Mass
     * resolved.  In comparison with Agertz et
     * al. 2009, dResolveJeans should be 3.0:
     * P_min = 3*G*max(h,eps)^2*rho^2
     * Note that G = 1 in our code
     */
#ifdef JEANSSOFTONLY
    double l2 = p->soft*p->soft;
#else
    double l2 = 0.25*p->fBall*p->fBall;
#ifdef JEANSSOFT
    double e2 = p->soft*p->soft; 
    if (l2 < e2) l2 = e2; /* Jeans scale can't be smaller than softening */
#endif
#endif
    return l2*dResolveJeans*p->fDensity;
}

/// @brief Adiabatic index of the Jeans pressure floor, dlnP/dlnrho of
/// P = l^2 rho^2 (PoverRhoFloorJeans): 2 when the softening sets l (fixed),
/// 4/3 when h ~ rho^(-1/3) does.
inline double gammaJeans(GravityParticle *p)
{
#ifdef JEANSSOFTONLY
    return 2.0;
#else
#ifdef JEANSSOFT
    if (0.25*p->fBall*p->fBall < p->soft*p->soft) return 2.0;
#endif
    return 4.0/3.0;
#endif
}
const double GAMMA_NONCOOL = 5.0/3.0;

#include "physconst.h"

/// @brief Set a minimum thermal energy to avoid problems with cooling
inline double U_FLOOR(const COOL *Cool) {
#ifdef COOLING_NONE
    return 0.0;
#else
    const double T_FLOOR = 2.0; // Temperature floor in Kelvin
    const double MOL_WEIGHT = 2.0; // Assume molecular hydrogen for
                                   // molecular weight
    return KBOLTZ*T_FLOOR/(MOL_WEIGHT*MHYDR*(Cool->dErgPerGmUnit));
#endif
}

/// Sums reduced by TreePiece::calcEnergy(), as in gasoline's pkdCalcEandL.
enum EnergySum {
    ES_T, ES_U, ES_EVIR, ES_ETH, ES_EMAG, ES_ECLEAN, ES_S, ES_SE,
    ES_LX, ES_LY, ES_LZ, ES_LLINX, ES_LLINY, ES_LLINZ,
    ES_CMX, ES_CMY, ES_CMZ, ES_MWX, ES_MWY, ES_MWZ, ES_RSX, ES_RSY, ES_RSZ,
    ES_MASS, ES_VDIVB, ES_VSYS, ES_HCROSS, ES_DIVBERR, ES_ALPHA, ES_BETA,
    ES_B2, ES_RMSMACH, ES_VRMS, ES_RHOGAS, ES_Q1, ES_Q2, ES_E0, ES_Q4,
    ES_LERRX, ES_LERRY, ES_LERRZ,
#ifdef MHD_ENERGYDEBUG
    ES_EDEBUG,	///< debug: energy the divergence cleaning removed (E + EDebug is conserved)
#endif
    ES_NSUM
};
/// Maxima reduced by TreePiece::calcMaxVals().
enum EnergyMax {
    EM_DIVBERR, EM_ALPHA, EM_BETA, EM_RHOGAS, EM_Q1, EM_Q2, EM_E0, EM_Q4,
    EM_NMAX
};

#ifdef CUDA
/// @brief CPU or GPU gravity for each substep, from the measured time of
/// the gravity phase (gravity and the SPH that overlaps it) on each rung.
///
/// A rung runs on its faster path.  The other path is tried again after
/// nTryMin calls on the rung, then after twice as many calls each time it
/// stays slower, up to nTryMax; only if it took less than 1.5 times as
/// long, or the actives changed by more than a factor 2 since its sample.
/// A path that lost on a rung where both ran is not tried on rungs with at
/// least twice (CPU) or at most half (GPU) those actives.  The CPU is first
/// tried on a rung only if the GPU took at most tCpuTryMax there, or the
/// CPU was faster on a rung with at least half its actives: with many
/// actives the CPU can be far slower (merger, all active: 225 s against
/// 14 s on the GPU), and one try costs that once.
struct GravPathChoice {
    static const int nTryMin = 4;
    static const int nTryMax = 64;
    /// Longest GPU phase time (s) on a rung for a first try of the CPU
    static constexpr double tCpuTryMax = 1.0;
    /// Mean phase time per rung and path (0: CPU, 1: GPU); 0: no sample
    double tMean[MAXRUNG + 1][2] = {};
    /// Actives of the last sample per rung and path
    int64_t nAct[MAXRUNG + 1][2] = {};
    /// Actives of the current call
    int64_t nActCur = 0;
    /// The path each rung runs on
    int iPath[MAXRUNG + 1];
    /// Calls on the rung since the other path was last tried
    int nSinceTry[MAXRUNG + 1] = {};
    /// Calls between tries of the other path
    int nTry[MAXRUNG + 1];
    /// The current call tries the other path
    bool bTry = false;
    GravPathChoice() {
        for(int r = 0; r <= MAXRUNG; r++) {
            iPath[r] = 1;
            nTry[r] = nTryMin;
        }
    }
    int choose(int iRung, int64_t nActive);
    void record(int iRung, int iPathUsed, double t);
    bool lostElsewhere(int iPathTest, int64_t nActive) const;
    bool cpuWonWith(int64_t nActive) const;
};
#endif

/// @brief Overall flow control of the simulation.
///
/// As well as controlling the overall flow of the simulation, the
/// constructors are the main entry points into the program.
/// The sequence of tasks is: read the simulation parameters (Main()),
/// read in the initial conditions (setupICs()), calculate the initial
/// forces (initialForces()), then iterate across timesteps and write
/// the final output (doSimulation()).
///
class Main : public CBase_Main {
	CkArgMsg *args;
	std::string basefilename;
        /// Save parameters for output
        OutputParams *pOutput;
        // NChilada file names used to generate the XML description
        std::vector<std::string> NCgasNames;
        std::vector<std::string> NCdarkNames;
        std::vector<std::string> NCstarNames;
	/// globally finished IO
	CkCallback cbIO;
        /// Save file token for CkIO
        Ck::IO::File fIOFile;
	CProxy_Sorter sorter;
	int64_t nTotalParticles;
	int64_t nTotalSPH;
	int64_t nTotalDark;
	int64_t nTotalStar;
	/// Total Sink Particles
	int64_t nSink;
	int64_t nMaxOrderGas;  /* Maximum iOrders */
	int64_t nMaxOrderDark;
	int64_t nMaxOrder;
	
	double dTime;		/* Simulation time */
	double dTime0;		///< Simulation time at dStep = 0
	/// Generation, redshift and time of the last cooling time given to
	/// the processes (coolingTimeGen)
	int iCoolTimeGen;
	double dCoolTimeZ;
	double dCoolTimeT;
	double dEcosmo;		/* variables for integrating
				   Lazer-Irvine eq. */
	double dUOld;
	double dWexpOld;	/* expansion work at dTimeOld (gasoline) */
	double dTimeOld;
	PRM prm;		/* parameter parsing info */
	Parameters param; /* actual parameters */
	CkVec<double> vdOutTime; // Desired output times
	int iOut;
	/*
	 ** Tracking for frame dumping function
	 */
	int bDumpFrame;
	struct DumpFrameContext **df;
	int bIsRestarting;
	/// B was loaded from file in physical units and still needs
	/// converting to the evolved variable (see MHDVariable.h).
	int bBFieldFromFile;
	/// The initial doSph() from initSph() is running (static divB cleaning).
	int bSphStepZero;
	/// Global steps since the last static divB cleaning (bDivBClean = 2).
	int iDivBCleanStepCount;
	/// Smallest cleaning sub-step found by the last static divB cleaning.
	double dDivBCleanDtMin;
	/// bMHDFluxCorrect: the net flux sum V B at the first correction, and its time
	Vector3D<double> vFluxTarget0;
	double dFluxTargetTime0;
	int bFluxTargetSet;
        /// SPH Alpha has been read in.
        int bHaveAlpha;
#ifdef OUTURBDRIVER
	/// Ornstein-Uhlenbeck turbulence driving sequence (outurb.h)
	OUTurb *outurb;
#endif
	int bChkFirst;		/* alternate between 0 and 1 for checkpoint */
	double dSimStartTime;   // Start time for entire simulation
	int iStop;		/* indicate we're stopping the
				   simulation early */
	int64_t nActiveGrav;
	int64_t nActiveSPH;

#ifdef CUDA
          double localNodesPerReqDouble;
          double remoteNodesPerReqDouble;
          double remoteResumeNodesPerReqDouble;
          double localPartsPerReqDouble;
          double remotePartsPerReqDouble;
          double remoteResumePartsPerReqDouble;
#endif

#ifdef CHECK_TIME_WITHIN_BIGSTEP
       double wallTimeStart;
#endif

       /// @brief Hold wall clock timings of calculation phases for a
       /// given rung.
       class timing_fields {
       public:
           int count;           ///< number of times on this rung
           double tGrav;        ///< Gravity time
           double tColl;        ///< Collision detection
           double tuDot;        ///< Energy integration
           double tDD;          ///< Domain Decomposition
           double tLoadB;       ///< Load Balancing
           double tTBuild;      ///< Tree Building
           double tAdjust;      ///< Timestep adjustment
           double tEmergAdjust; ///< Emergency Timestep adjustment
           double tKick;        ///< Kick time
           double tDrift;       ///< Drift time
           double tCache;       ///< Cache teardown
       public:
           ///@brief Zero out fields
           void clear() {
               count = 0;
               tGrav = tColl = tuDot = tDD = tLoadB = tTBuild = tAdjust
                   = tEmergAdjust = tKick = tDrift = tCache = 0.0;
               }
           };
       
       CkVec<timing_fields> timings;  ///< One element for each rung.
       void writeTimings(int iStep);

#ifdef SELECTIVE_TRACING
       int monitorRung;
       int monitorStart;
       int numTraceIterations;
       int numSkipIterations;
       int numMaxTrace;
       int traceIteration;
       int traceState;
       bool projectionsOn;

       void turnProjectionsOn(int activeRung);
       void turnProjectionsOff();
#endif


public:

	Main(CkArgMsg* m);
	Main(CkMigrateMessage *m);

	void niceExit();
	void setupICs();
	void initialForces();
	void doSimulation();
	void restart(CkCheckpointStatusMsg *msg);
	void waitForGravity(const CkCallback &cb, double startTime,
            int activeRung);
        void advanceBigStep(int);
        void domainDecomp(int iPhase, bool bKeepDomains = false,
                          int iMaxRung = MAXRUNG);
        void dropEmptyDomains();
        void loadBalance(int iPhase);
        void buildTree(int iPhase, bool bReplicas = true);
        void startGravity(const CkCallback& cbGravity, int iActiveRung,
            double *startTime) ;
        void externalForce(int iActiveRung);
        int coolingTimeGen(double z, double dTimeCool);
        void coolingSetTime(double z, double dTimeCool);
        CoolTimeArgs coolTimeArgs();
        void uDotArgs(int iActiveRung, const double duKick[],
            const double dStartTime[], int bUpdateState, int bAll,
            UDotArgs &u);
        void kickArgs(bool bClosing, int iActiveRung, int nextMaxRung,
            KickArgs &k, double dStartTime[]);
        void driftArgs(double dTimeSub, DriftArgs &d);
        void adjustArgs(int iKickRung, AdjustArgs &a);
        int adjustResult(int iKickRung, CkReductionMsg *msg, int &iTruncRung);
        bool fusedSubsteps();
        void openSubstepFused(int activeRung, int nextMaxRung,
            int iTruncRung, int &currentStep, int64_t nActive[2],
            CkReductionMsg *&msgBox);
        bool staleKeysOK(int activeRung, int64_t nActive);
#ifdef PUSH_GRAVITY
        double pushThreshold() const;
#endif
        void keepKeys(int iPhase);
        /// Substeps in a row that kept the keys and order (staleKeysOK())
        int nStaleKeys = 0;
        /// Gravity-active count of the last substep on each rung (-1: none
        /// yet), to guess whether the next substep keeps the keys
        std::vector<int64_t> nActiveGravLast = std::vector<int64_t>(MAXRUNG + 1, -1);
#ifdef CUDA
        GravPathChoice gravPath;
        /// Path of the gravity call in flight, for waitForGravity() to
        /// record (-1: not a sample)
        int iGravPathPending = -1;
#endif
        /// The last doSph() density passes set fBall only for the active
        /// gas and its flagged neighbours (TreePiece::ballMaxChanged())
        bool bDensityActivesOnly = false;
        /// The last sweep of the drift did the all-gas part of
        /// corrStartSph() (DriftArgs::nSmoothCorr), and nothing has changed
        /// the gas since
        bool bCorrStartDrifted = false;
        /// The last doSph() left fBallMax of the gas outside its actives to
        /// the next drift (DriftArgs::nSmoothCorr)
        bool bCorrBallMaxPending = false;
        /// The last sweep of the drift set the gas pressure
        /// (DriftArgs::bPressure), and nothing has changed the gas since
        bool bGasPressureDrifted = false;
        void gasPressureArgs(double dTimePres, GasPressureArgs &a);
        int closeSubstepFused(int activeRung, int nextMaxRung,
            const CkCallback &cbGravity, double gravStartTime,
            int bBallMax, int &iTruncRung);
        void updateuDot(int iActiveRung, const double duKick[],
            const double dStartTime[], int bUpdateState, int bAll,
            int iListRung = -1, double dBallMaxFac = 0.0);
        void kick(bool bClosing, int iActiveRung, int nextMaxRung,
            const CkCallback &cbGravity, double gravStartTime);
        void advanceBigCollStep(int);
	int adjust(int iKickRung);
	void rungStats();
	void countActive(int activeRung, bool bPrint = true);
        void emergencyAdjust(int iRung);
        void limitInitialRungs(int nMaxRung);
	void starCenterOfMass();
	void logCollision(double, ColliderInfo*, int);
        void writeCollLog(const char *);
	void calcEnergy(double, double, const char *);
	void getStartTime();
	void getOutTimes();
	int bOutTime();
        void reOrder();
	void writeOutput(int iStep) ;
        void outputBinary(OutputParams& params, int bParaWrite,
                          const CkCallback& cb);
        void cbOpen(Ck::IO::FileReadyMsg *msg);
        void cbIOReady(Ck::IO::SessionReadyMsg *msg);
        void cbIOComplete(CkMessage *msg);
        void cbIOClosed(CkMessage *msg);
        std::string getNCNextOutput(OutputParams& params);
    void writeNCXML(std::string filename);
    void NCXMLattrib(ofstream *desc, std::vector<std::string>& names,
                     std::string family);
	void updateSoft();
	void growMass(double dTime, double dDelta);
	void initSph();
	void initCooling();
    void initBField();
#ifdef OUTURBDRIVER
	void initOuturb();
	OUTurbSums outurbPass(int iOperation, int iActiveRung, int bUpdateCached,
			      const Vector3D<double> &vMean,
			      const Vector3D<double> &aMean);
	void outurbBeginStep(int bUpdateCached);
	void outurbAccel(int iActiveRung);
	void outurbCorrectBulkMotion();
#endif
    void initLWData();
	void initStarLog();
	void initHMStarLog();
	void initMemLog();
	void initCpuMemLog();
	int ReadASCII(char *extension, int nDataPerLine, double *dDataOut);
        void restartGas();
        SmoothParams *prepareSmoothParams(SmoothParams *params, int nSmooth = 0);
        int ballSmoothMin(SmoothParams *params, double dfBall2OverSoft2);
        void ballQueryGate(SmoothParams *params);
        void markNeighbours(int activeRung, int bGather);
#ifdef CORR_NO_DENSITY_PASS
        int markGrownBalls(int activeRung, SmoothParams *pPreForce);
#endif
	void doSph(int activeRung, int bNeedDensity = 1, int bBallMax = 1);
	void getGasPressure();
	void divBClean();
	void fluxCorrect();
	void AGORAfeedbackPreCheck(double dTime, double dDelta, double dTimeToSF);
#ifdef COLLISION
    void doCollisions(double dTime, double dDelta, int activeRung, int iStep, double dCentMass);
    void doNearCollisions(double dTime, double dDelta, int activeRung);
#endif
	void FormStars(double dTime, double dDelta);
	void StellarFeedback(double dTime, double dDelta);
#ifdef SUPERBUBBLE
	/// Set by StellarFeedback(): doSph() of this substep promotes and
	/// shares hot gas (promoteHotGas()).
	bool bPromotePending = false;
	/// The markHotFeedback() counts of this substep, for promoteHotGas().
	std::vector<long> nPromoteHot;
	void markHotGas();
	void promoteHotGas(int activeRung);
#endif
	void outputBlackHoles(double dTime);
	void SetSink();
	void FormSinks(double dTime, double dDelta, int iKickRung);
	void doSinks(double dTime, double dDelta, int iKickRung);
	int DumpFrameInit(double dTime, double dStep, int bRestart);
	void DumpFrame(double dTime, double dStep);
	int nextMaxRungIncDF(int nextMaxRung);
	void addDelParticles();
	void memoryStats();
	void memoryStatsCache();
	void pup(PUP::er& p);
	void liveVizImagePrep(liveVizRequestMsg *msg);
        void doSIDM(double dTime,double dDelta, int activeRung); /* SIDM */
        void restartNSIDM();
#ifdef FDM
        void doFDM(int activeRung, int bDensityDone = 0); /* FDM quantum pressure, FDM.cpp */
        void fdmDensity(int activeRung);
        void fdmDensitySoftH(int activeRung); /* bFDMSoftH */
#endif
};

// jetley
class MissRecord;
class State;
struct SmoothFrontierItem;
struct BallQueryState;
/// Kind of the current smooth walk
enum SmoothWalkKind { SMOOTH_KNN, SMOOTH_RE, SMOOTH_MARK };

///Remote Cell interaction lists for all tree levels
typedef struct OffsetNodeStruct
{
      GenericTreeNode *node;
      int offsetID;
}OffsetNode;

#if INTERLIST_VER > 0
/// @brief Queue of nodes to check for interactions.
typedef CkQ<OffsetNode> CheckList;
/// @brief Vector of nodes that are undecided at this level.
typedef CkVec<OffsetNode> UndecidedList;
/// @brief Vector of undecided lists, one for each level.
typedef CkVec<UndecidedList> UndecidedLists;
#endif

/// @brief Remote particles in an interaction list.
typedef struct particlesInfoR{
    ExternalGravityParticle* particles;
    int numParticles;
    Vector3D<cosmoType> offset;
#if defined CHANGA_REFACTOR_PRINT_INTERACTIONS || defined CHANGA_REFACTOR_WALKCHECK_INTERLIST || defined CUDA
    NodeKey key;
#endif
#if COSMO_DEBUG > 1
    GenericTreeNode *nd;
#endif
} RemotePartInfo;

/// @brief Local particles in an interaction list.
typedef struct particlesInfoL{
    GravityParticle* particles;
    int numParticles;
    Vector3D<cosmoType> offset;
#if defined CHANGA_REFACTOR_PRINT_INTERACTIONS || defined CHANGA_REFACTOR_WALKCHECK_INTERLIST || defined CUDA
    NodeKey key;
#endif
#if COSMO_DEBUG > 1 || defined CUDA
    GenericTreeNode *nd;
#endif
} LocalPartInfo;

/** @brief Data needed for the CkLoop intranode parallelization.
 *
 * This structure holds the data that needs to be passed to a free
 * processor so that it can calculate the gravity interactions.
 * Each attribute is a list so that multiple buckets can be operated on.
 */
typedef struct LoopParDataStruct {
  CkVec<GenericTreeNode*> lowNodes;  ///< Lowest node containing the
                                     ///  buckets to interact
  CkVec<int> bucketids;              ///< startBucket number
  CkVec<int> chunkids;               ///< remote walk chunk number
  CkVec<CkVec<OffsetNode> > clists;  ///< Cell interactions
  CkVec<CkVec<RemotePartInfo> > rpilists;  ///< Remote particle interactions
  CkVec<CkVec<LocalPartInfo> > lpilists;   ///< Local particle interactions
  TreePiece* tp;                           ///< Treepiece that owns this data
} LoopParData;



#ifdef CUDA
struct BucketActiveInfo{
  int start;
  int size;
};
#endif

class SmoothCompute;
class SavedNbrLists;
#include "Compute.h"

#if INTERLIST_VER > 0 && defined CUDA
template<typename T> class GenericList;
#endif

/// @brief client that has requested a moment.
struct NonLocalMomentsClient {
  TreePiece *clientTreePiece;
  GenericTreeNode *clientNode;

  NonLocalMomentsClient() :
    clientTreePiece(NULL),
    clientNode(NULL)
  {}

  NonLocalMomentsClient(TreePiece *tp, GenericTreeNode *node) : 
    clientTreePiece(tp),
    clientNode(node)
  {}
};

/// @brief List of clients needing a particular moment
struct NonLocalMomentsClientList {
  GenericTreeNode *targetNode;
  CkVec<NonLocalMomentsClient> clients;

  NonLocalMomentsClientList() : 
    targetNode(NULL)
  {}

  NonLocalMomentsClientList(GenericTreeNode *node) :
    targetNode(node)
  {}

  void addClient(const NonLocalMomentsClient &cli){
    clients.push_back(cli);
  }
};

/// Fundamental structure that holds particle and tree data.
class TreePiece : public CBase_TreePiece {
   /// the DataManager reads myShuffleBins for the node-aggregated exchange
   friend class DataManager;
   // jetley
   friend class PrefetchCompute;
   friend class GravityCompute;
#ifdef PUSH_GRAVITY
  friend class PushGravityMgr;
#endif
   friend class SmoothCompute;
   friend class KNearestSmoothCompute;
   friend class ReSmoothCompute;
   friend class MarkSmoothCompute;
   friend class ListCompute;
   friend class NearNeighborState;
   friend class ReNearNeighborState;
   friend class MarkNeighborState;
   friend class BottomUpTreeWalk;
#if INTERLIST_VER > 0 && defined CUDA
   friend class DataManager;
   template<typename T> friend class GenericList;
#endif

   friend class RemoteTreeBuilder; 
   friend class LocalTreeBuilder; 
	 friend class TreePieceReplica;

   /// @brief Walk for gravity prefetch
   TreeWalk *sTopDown;
   TreeWalk *twSmooth;
#if INTERLIST_VER > 0
   TreeWalk *sInterListWalk;
   // clearable, used for resumed walks
   State *sInterListStateRemoteResume;
#endif
   Compute *sGravity, *sPrefetch;
   SmoothCompute *sSmooth;
   /// neighbour lists saved by a ReSmooth walk (SmoothParams::iNbrs)
   SavedNbrLists *savedNbrs = NULL;
   /// wall time of this piece's particles in ReSmooths over saved lists
   /// that the PEs of the process shared, not yet in its load
   /// (divBCleanStep() adds it)
   double dSavedReplayLoad = 0.0;

   Opt *sLocal, *sRemote, *sPref;
   Opt *optSmooth;

   State *sPrefetchState;
   /// Keeps track of the gravity walks over the local tree.
   State *sLocalGravityState, *sRemoteGravityState, *sSmoothState;
   typedef std::map<KeyType, CkVec<int>* > SmPartRequestType;
   // buffer of requests for smoothParticles.
   SmPartRequestType smPartRequests;

   CkVec<ActiveWalk> activeWalks;
   int completedActiveWalks; // XXX this should be part of the gravity
			     // walk state.
   int nCacheAccesses; // keep track of outstanding cache accesses to
		       // know when writebacks complete.  XXX this
		       // should be part of the smooth state
   
   /// number of active particles on the last active rung for load balancing
   unsigned int nPrevActiveParts;
   /// The load of the phase since the last load balancing is saved
   /// (populateSavedPhaseData() at the DD); otherwise startlb() saves it.
   bool bPhaseLoadSaved = false;
   std::vector<double> savedPhaseLoad;
   std::vector<unsigned int> savedPhaseParticle;
   /// temporary accumulator for phase load information during domain decomposition
   std::vector<double> savedPhaseLoadTmp;
   /// temporary accumulator for phase particle counts during domain decomposition
   std::vector<unsigned int> savedPhaseParticleTmp;
   /// Work-weighted Oct decomposition (bWorkDD): ddWeightPrefix[k] is the
   /// summed work weight of myParticles[1..k] (computeDDWeights()).
   std::vector<int64_t> ddWeightPrefix;

   int memWithCache, memPostCache;  // store memory usage.
   int nNodeCacheEntries, nPartCacheEntries;  // store memory usage.

#ifdef PUSH_GRAVITY
   bool doMerge;
   /// Indices of the active particles sent, in the order they were sent
   std::vector<int> pushTargets;
#endif

 public:

#ifdef PUSH_GRAVITY
  void startPushGravity(int am, double myTheta, const CkCallback &cb);
  void recvPushSlice(double totalMass, double nContrib, int n, double *values);
#endif

#if COSMO_PRINT_BK > 1
  State *getSRemoteGravityState(){ return sRemoteGravityState; }
  State *getSLocalGravityState(){ return sLocalGravityState; }
#endif
  void memCacheStats(const CkCallback &cb);
  void addActiveWalk(int iAwi, TreeWalk *tw, Compute *c, Opt *o, State *s);

  /// @brief Called when walk on the current TreePiece is done.
  void markWalkDone();
  /// @brief Called when walk on all TreePieces is done.
  void finishWalk();
  /// @brief Called when smooth walk on the current TreePiece is done.
  void markSmoothWalkDone();
  /// @brief Called when smooth walk on all TreePieces is done.
  void finishSmoothWalk();

  int getIndex() {
    return thisIndex;
  }

  /// @brief accumulate node interaction count for statistics
  void addToNodeInterRemote(int chunk, int howmany){
    nodeInterRemote[chunk] += howmany;
  }

  /// @brief accumulate particle interaction count for statistics
  void addToParticleInterRemote(int chunk, int howmany){
    particleInterRemote[chunk] += howmany;
  }

  /// @brief accumulate node interaction count for statistics
  void addToNodeInterLocal(int howmany){
    nodeInterLocal += howmany;
  }

  /// @brief accumulate particle interaction count for statistics
  void addToParticleInterLocal(int howmany){
    particleInterLocal += howmany;
  }

  /// Start prefetching the specfied chunk; prefetch compute
  /// calls startRemoteChunk() once chunk prefetch is complete
  void initiatePrefetch(int chunk);
  /// Start a new remote computation upon prefetch finished
  void startRemoteChunk();

  /// Return the number of particles on this TreePiece.
  int getNumParticles(){
    return myNumParticles;
  }

  /// Return the pointer to the particles on this TreePiece.
  GravityParticle *getParticles(){return myParticles;}

    /// Access method for number of active particles on this TreePiece
    int getNumActiveParticles(){
        return myNumActiveParticles;
    }


#ifdef CUDA
        // this variable holds the number of buckets active at
        // the start of an iteration
        // it is used to ascertain how many buckets still need to 
        // be processed via the stateReady function with regard
        // to their local and remote-no-resume walks. 
        // if all numActiveBuckets
        // have been processed but we still have leftover nodes/particles
        // in the list of interations to the sent to the gpu, we flush
        // the list
        int numActiveBuckets; 
        /// Specifies that the Treepiece has filled the buffer with
        /// particle data to be sent to the GPU.  This implies that
        /// this TreePiece's buckets now know where their particles
        /// are in the GPU particle array.
        int bGPUBufferFilled;

	int getParentPE() { return CkMyPe(); }

        int getNumBuckets(){
        	return numBuckets;
        }

        int getActiveRung(){ return gravActiveRung; }
        // returns either all particles or only active particles,
        // depending on fraction of active particles to their
        // total count.
        int getDMNumParticles(){
          return myNumParticles;
        }

        void getDMParticles(CompactPartData *fillArray, int &fillIndex){
	  for(int b = 0; b < numBuckets; b++){
	    GenericTreeNode *bucket = bucketList[b];
	    int buckstart = bucket->firstParticle;
	    int buckend = bucket->lastParticle;
	    GravityParticle *buckparts = bucket->particlePointer;
	    bucket->bucketArrayIndex = fillIndex;
	    for(int i = buckstart; i <= buckend; i++){
	      fillArray[fillIndex] = buckparts[i-buckstart];
	      fillIndex++;
	    }
	  }
        }

        bool isActive(int partNum){
          return myParticles[partNum].rung >= gravActiveRung;
        }

        void clearMarkedBuckets(CkVec<GenericTreeNode *> &markedBuckets);
        void clearMarkedBucketsAll();

#ifdef HAPI_TRACE
        long long localNodeInteractions;
        long long localPartInteractions;
        long long remoteNodeInteractions;
        long long remotePartInteractions;
        long long remoteResumeNodeInteractions;
        long long remoteResumePartInteractions;
#endif

#endif

#ifdef CUDA
       void fillGPUBuffer(fillGPUMsg *msg);
        void updateParticles(intptr_t data, int partIndex);
        void flushInteractionsToGpu(intptr_t ptr_lc, intptr_t ptr_ds);
#endif
        void continueStartRemoteChunk(int chunk);
        void continueWrapUp();

#if INTERLIST_VER > 0
        void getBucketsBeneathBounds(GenericTreeNode *&node, int &start, int &end);
        void updateBucketState(int start, int end, int n, int chunk, State *state);
        void updateUnfinishedBucketState(int start, int end, int n, int chunk, State *state);
#endif

#if defined CHANGA_REFACTOR_WALKCHECK || defined CHANGA_REFACTOR_WALKCHECK_INTERLIST
        void addToBucketChecklist(int bucketIndex, NodeKey k){
          bucketcheckList[bucketIndex].insert(k);
          if(bucketIndex == TEST_BUCKET && thisIndex == TEST_TP)
            CkPrintf("[%d] add %ld\n", thisIndex, k);
        }
#endif

#if INTERLIST_VER > 0
        GenericTreeNode *getStartAncestor(int current, int previous, GenericTreeNode *dflt);
#endif
	/// \brief convert a key to a node using the nodeLookupTable
	inline GenericTreeNode *keyToNode(const Tree::NodeKey k){
          return nodeLookupTable.find(k);
        }

        GenericTreeNode *getBucket(int i){
          return bucketList[i];
        }

	/// Time read in from input file
	double dStartTime;

        Rand rndGen;            // Random number generator for star
                                // formation and other uses.
private:        
	// liveViz 
	liveVizRequestMsg * savedLiveVizMsg;

        LBStrategy foundLB;
        // jetley - saved first internal node
        Vector3D<float> savedCentroid;
        /// The phase for which we have just collected load balancing data.
        int iPrevRungLB;
        /// The phase for which we are about to do load balancing
        int iActiveRungLB;

	/// @brief Used to inform the mainchare that the requested operation has
	/// globally finished
	CkCallback callback;
	/// gravity globally finished
	CkCallback cbGravity;
	/// smooth globally finished
	CkCallback cbSmooth;
  CkCallback after_dd_callback;
	/// Total number of particles contained in this chare
	unsigned int myNumParticles;
        /// Number of particles on this TreePiece needing force calculations
        int myNumActiveParticles;

	/// Array with the particles in this chare
	GravityParticle* myParticles;
  int nbor_msgs_count_;
	/// Particles held when the last re-sort into the old domains began
	int nPartBeforeResort;
	/// Actual storage in the above array
	int nStore;
        /// Accelerations are initialized
        bool bBucketsInited;
        /// The rungs (and particle types) of the buckets in bucketList,
        /// from the tree build, still bound those of their particles:
        /// loops over particles on a rung and above may skip the buckets
        /// below it.  Set by the tree build, raised with the rungs by
        /// adjust() and emergencyAdjust(), cleared by deleteTree() and by
        /// anything else that raises rungs.
        bool bRungBounds;
        /// The particle types of the buckets are still those of the tree
        /// build: no smooth pass has set flags since.
        bool bBucketTypes;
        /// Upper bound of the rungs of all particles of this piece, -1 if
        /// unknown.  Set by drift() and by the tree build, raised like the
        /// bucket rungs, cleared by deleteTree().
        int iRungBound;
        /// Whether no particle of this piece can be on rung iRung or above.
        bool noRungAtOrAbove(int iRung) const {
            return iRungBound >= 0 && iRungBound < iRung;
        }
        /// Calls f(first, last, node) for the ranges of myParticles that
        /// may hold particles on rung iRung or above: while the bucket
        /// rungs are valid, the buckets (node) that reach iRung, else all
        /// particles (node NULL).
        template <typename F> void forRungRanges(int iRung, F f) {
            if(noRungAtOrAbove(iRung))
                return;
            if(!bRungBounds) {
                if(myNumParticles > 0)
                    f(1, (int)myNumParticles, (GenericTreeNode *)NULL);
                return;
            }
            for(unsigned int j = 0; j < numBuckets; ++j) {
                GenericTreeNode *node = bucketList[j];
                if(node->rungs >= iRung)
                    f(node->firstParticle, node->lastParticle, node);
            }
        }
        /// Calls f(first, last, node) for the ranges of myParticles that
        /// may hold gas: while the tree is valid, the buckets (node) with
        /// gas, else all particles (node NULL).
        template <typename F> void forGasRanges(F f) {
            if(!bRungBounds) {
                if(myNumParticles > 0)
                    f(1, (int)myNumParticles, (GenericTreeNode *)NULL);
                return;
            }
            for(unsigned int j = 0; j < numBuckets; ++j) {
                GenericTreeNode *node = bucketList[j];
                if(node->nSPH > 0)
                    f(node->firstParticle, node->lastParticle, node);
            }
        }
        /// After the rungs of the particles of a bucket changed: the
        /// bucket's rung bound and the piece's.
        void raiseRungBounds(GenericTreeNode *node, int iRung) {
            if(node != NULL && iRung > node->rungs)
                node->rungs = iRung;
            if(iRungBound >= 0 && iRung > iRungBound)
                iRungBound = iRung;
        }
        /// Something raised rungs without updating the bounds.
        void clearRungBounds() {
            bRungBounds = false;
            bBucketTypes = false;
            iRungBound = -1;
            bNbrFlagRecord = false;
            bGeoFlagRecord = false;
        }

  // Temporary location to hold the particles that have come from outside this
  // TreePiece. This is used in the case where we migrate the particles and
  // detect completion of migration using QD.
	std::vector<GravityParticle> myTmpShuffleParticle;
	std::vector<extraSPHData> myTmpShuffleSphParticle;
	std::vector<extraStarData> myTmpShuffleStarParticle;
  /// In that case the particles that stay in this TreePiece,
  /// myParticles[keepBegin, keepEnd), are not copied out and back:
  /// they and their gas and star data stay where they are (keepEnd ==
  /// 0: none stay).  keepNGas and keepNStar count their gas and star
  /// particles; keepLoads and keepPartsPerPhase are their share of the
  /// phase loads, as phaseLoadsOut() gives it.
  int keepBegin, keepEnd, keepNGas, keepNStar;
  std::vector<double> keepLoads;
  std::vector<unsigned int> keepPartsPerPhase;
	/// Number of particles in my tree.  Can be different from
	/// myNumParticles when particles are created.
	int myTreeParticles;
 public:
	/// Total Particles in the simulation
	int64_t nTotalParticles;
	/// Total Gas Particles
	int64_t nTotalSPH;
	/// Total Dark Particles
	int64_t nTotalDark;
	/// Total Star Particles
	int64_t nTotalStar;
 private:
	/// Total gas in this chare
	unsigned int myNumSPH;
	/// Array with SPH particle data
	extraSPHData *mySPHParticles;
	/// Actual storage in the above array
	int nStoreSPH;
	/// Total stars in this chare
	unsigned int myNumStar;
	/// Array with star particle data
	extraStarData *myStarParticles;
	/// Actual storage in the above array
	int nStoreStar;
	/// MaxIOrder for output
	int64_t nMaxOrder;
        /// Start particle for reading
        int64_t nStartRead;
	/// particle count for output
	int myIOParticles;

	/// List of all the node-buckets in this TreePiece
	std::vector<GenericTreeNode *> bucketList;

	/// Array with sorted particles for domain decomposition (ORB)
	std::vector<GravityParticle> mySortedParticles;
	/// Array with sorted SPH data for domain decomposition (ORB)
	std::vector<extraSPHData> mySortedParticlesSPH;
	/// Array with sorted Star data for domain decomposition (ORB)
	std::vector<extraStarData> mySortedParticlesStar;
        /// Array with incoming particles messages for domain decomposition
	std::vector<ParticleShuffleMsg*> incomingParticlesMsg;
        /// How many particles have already arrived during domain decomposition
        int incomingParticlesArrived;
        /// Flag to acknowledge that the current TreePiece has already
        /// contributed to itself, prevents that acceptSortedParticles will
        /// change the TreePiece particles before the one belonging to someone
        /// else have been sent out
        bool incomingParticlesSelf;
        /// Node-aggregated exchange (bNodeShuffle): my outgoing bins,
        /// one per destination TreePiece, computed in
        /// computeShuffleBins() and copied into the DataManager's node
        /// messages in fillNodeShuffle().
        std::vector<ShuffleBin> myShuffleBins;
        /// Per-phase loads of the outgoing bins (ShuffleBin::iLoad indexes it)
        std::vector<double> myShuffleLoads;
        /// Per-phase particle counts of the outgoing bins
        std::vector<unsigned int> myShuffleParts;
        /// Incoming bins: (node message, bin index), held until all
        /// my particles have arrived.
        std::vector<std::pair<NodeShuffleBuf *, int> > incomingNodeBins;

	/// holds the total mass of the current TreePiece
	double piecemass;


          // the index assigned by the CacheManager upon registration
          int localIndex;

	//unsigned int numSplitters;
        //SFC::Key* splitters;
	CProxy_TreePiece pieces;
	/// A proxy to the DataManager.
	//CProxy_DataManager dataManager; // unused...
	/// A local pointer to my DataManager.
	DataManager* dm;

	/// The counts of how many particles belonging to other
	/// TreePieces I currently hold
#ifndef REDUCTION_HELPER
	CkVec<int64_t> myBinCounts;
#endif
	std::vector<int> myBinCountsORB;
	/// My index in the responsibility array.
	int myPlace;
	/// The keys determined by the Sorter that separate me from my
	/// neighbors.
	SFC::Key leftSplitter, rightSplitter;

	std::string basefilename;
	// Bounding box of the entire simulation
	OrientedBox<float> boundingBox;
	unsigned iterationNo;
	/// The root of the global tree, always local to any chare
	GenericTreeNode* root;
	/// pool of memory to hold TreeNodes: makes allocation more efficient.
	NodePool *pTreeNodes;
	/// pool of the deleted tree, kept for the next tree build
	NodePool *pNodePoolSpare;

	typedef std::map<NodeKey, CkVec<int>* >   MomentRequestType;
	/// Keep track of the requests for remote moments not yet satisfied.
	/// Used only during the tree construction.  This is a map
	/// from NodeKey to a vector of treepieces that have requested it.
	MomentRequestType momentRequests;

	/// Opening angle
	//double theta; -- moved as readonly
	/// Opening angle - monopole
	//double thetaMono; -- moved as readonly
        /// The active rung of the smooth pass in flight
        int activeRung;
        /// The active rung of the gravity walk in flight.  Separate from
        /// activeRung: with bConcurrentSph the smooth passes overlap
        /// gravity, and some (the hot gas promotion) walk all rungs.
        int gravActiveRung;

	/// Whether the GPU or CPU is to be used on the current gravity substep
       int bUseCpu;

	/// Periodic Boundary stuff
	int bPeriodic;
	int bComove;
	/// Background density of the Universe
	double dRhoFac;
public:
	Vector3D<cosmoType> fPeriod;
	int nReplicas;
	int bEwald;		/* Perform Ewald */
	double fEwCut;
	double dEwhCut;

private:
	int bGasCooling;
	/// The gas the uDot updates of a fused substep can update: the gas with
	/// rung >= uDotCandRung when the closing uDot listed it (< 0: no list)
	std::vector<int> uDotCand;
	int uDotCandRung;
#ifndef COOLING_NONE
	clDerivsData *CoolData;
#endif
        /// indices of my newly formed particles in the starlog table
        std::vector<int> iSeTab;

	/// Map between Keys and TreeNodes, used to get a node from a key
	NodeKeyTable nodeLookupTable;
	/// Split points of the last tree build, replayed by the next build
	/// when the keys and order were kept (keepKeysNoSort()); not pupped
	SplitHints splitHints;
	/// keepKeysNoSort() ran since the last tree build
	bool bKeysKept = false;
	/// The drift of a substep that may keep its keys (openSubstep() with
	/// buildTree 2) waits for the tree build: the local tree builder
	/// drifts each bucket just before its box and moments, so one sweep
	/// reads the particles instead of two.  When Main assigns new keys
	/// instead, driftDeferred() runs it first.  Pupped: a piece may
	/// migrate before the build.
	bool bDriftPending = false;
	bool bDriftPendingFirst = false;
	DriftArgs driftPend, driftPendFirst;
	int iDriftPendHalfRung = -1;
	int nDriftPendDone = 0;   ///< particles the tree build drifted
	void setActiveBoxes(GenericTreeNode *node, int rung);

	/// Number of nodes still missing before starting the real computation
	//u_int64_t prefetchWaiting;
	/// Array of keys that will be the root of the prefetching chunks
	Tree::NodeKey *prefetchRoots;
        /// Bounding box to use for prefetching
        OrientedBox<cosmoType> prefetchReq;

	/// number of chunks in which the tree will be chopped for prefetching
	int numChunks;

#if COSMO_STATS > 0
	u_int64_t myNumMACChecks;
	u_int64_t nodesOpenedLocal;
	u_int64_t nodesOpenedRemote;
	u_int64_t numOpenCriterionCalls;
#endif
	/// node interaction count for statistics
	u_int64_t nodeInterLocal;
	/// node interaction count for statistics
	u_int64_t *nodeInterRemote;
	/// particle interaction count for statistics
	u_int64_t particleInterLocal;
	/// particle interaction count for statistics
	u_int64_t *particleInterRemote;

	int nActive;		// number of particles that are active

	/// Size of bucketList, total number of buckets present
	unsigned int numBuckets;
#if INTERLIST_VER > 0
	/// Completed buckets, remote gravity walk
	int prevRemoteBucket;
	/// Completed buckets, local gravity walk
	int prevBucket;
#endif
	/// Used to start the Ewald computation for all buckets, one after the other
	unsigned int ewaldCurrentBucket;
	/// @brief Used as a placeholder while traversing the tree and computing
	/// forces. This should not exist in the cache version since all its
	/// information is duplicate from the correspondent TreeNode (in
	/// bucketList), and myParticles.
	/// @todo Eliminate the usage of this in the cache walk
	BucketGravityRequest *bucketReqs;

	/// Pointer to the instance of the local cache
        //CacheManager *localCache;

	// Entries used for the CacheManager
	EntryTypeGravityParticle gravityParticleEntry;
	EntryTypeSmoothParticle smoothParticleEntry;
	EntryTypeGravityNode gravityNodeEntry;

#if COSMO_DEBUG > 1 || defined CHANGA_REFACTOR_WALKCHECK || defined CHANGA_REFACTOR_WALKCHECK_INTERLIST
  ///A set for each bucket to check the correctness of the treewalk
  typedef std::vector< std::multiset<Tree::NodeKey> > DebugList;
  DebugList bucketcheckList;
#endif

  ///Variables added for ORB decomposition

  ///Used to denote the first call to evaluateParticleCounts within each phase
  bool firstTime;

  ///Temporary variable for the particle counts in each ORB box
  std::vector<int> tempBinCounts;

  ///Particles defining boundaries for ORB boxes
  std::list<GravityParticle *> orbBoundaries;

  ///Expected number of particles for each TreePiece after ORB decomposition
  int myExpectedCount;
  ///Expected number of SPH particles for each TreePiece after ORB
  ///decomposition
  int myExpectedCountSPH;
  ///Expected number of Star particles for each TreePiece after ORB
  ///decomposition
  int myExpectedCountStar;

  ///Level after which the local subtrees of all the TreePieces start
  unsigned int chunkRootLevel;

  ///Keeps track of the bounding boxes and dimensions along which they are splitted, starting from
  ///root to chunkRootLevel
  OrientedBox<float>* boxes;
  char* splitDims;

  ///Phase of ORB decomposition: the number of boxes double in each phase till they are equal to the number
  ///of TreePieces
  int phase;

  double myTotalMass;
	CkCallback cbrepl;
	int acks_count;


 #if INTERLIST_VER > 0


 public:
#endif
  // called when a chunk has been used completely (chunkRemaining[chunk] == 0)
  void finishedChunk(int chunk);

  ///Array of comparison function pointers
  bool (*compFuncPtr[3])(GravityParticle,GravityParticle);
  double tmpTime;
  double totalTime;
 public:

#if COSMO_DEBUG > 1 || defined CHANGA_REFACTOR_WALKCHECK || defined CHANGA_REFACTOR_WALKCHECK_INTERLIST
  ///This function checks the correctness of the treewalk
  void checkWalkCorrectness();
  void combineKeys(Tree::NodeKey key,int bucket);
#endif

  /* DEBUGGING */
  void quiescence();
  /*END DEBUGGING */

  NodeKeyTable &getNodeLookupTable() {
	  return nodeLookupTable;
  }

  int getNumNodes() {
	  return nodeLookupTable.size();
  }

  /// The node pool for a new tree: the one of the last deleted tree if any
  NodePool *takeNodePool() {
    NodePool *pool = pNodePoolSpare;
    pNodePoolSpare = NULL;
    return pool != NULL ? pool : new NodePool;
  }

  /// delete treenodes if allocated
  void deleteTree() {
    clearRungBounds();
    if(pTreeNodes != NULL) {
        pTreeNodes->reset();
        delete pNodePoolSpare;
        pNodePoolSpare = pTreeNodes;
        pTreeNodes = NULL;
        root = NULL;
        nodeLookupTable.clear();
        }
    else {
        if (root != NULL) {
            root->fullyDelete();
            delete root;
            root = NULL;
            nodeLookupTable.clear();
            }
        }
    }

	/// Compute all the moments for the nodes that are NonLocal, so that
	/// during the tree traversal, they contain useful information to decide
	/// whether to open or not.
	void calculateRemoteMoments(GenericTreeNode* node);

	/// Checks that every particle is indeed included in its bucket node
	/// (may not be true due to truncation of the last two bits while
	/// generating the 63 bit keys.
	void checkTree(GenericTreeNode* node);

	/// Given a node, check who is the first owner and the last owner of it.
	/// It assumes that there are splitters, and that there is an ordering
	/// of them across chares. It works for SFC ordering.
	bool nodeOwnership(const Tree::NodeKey nkey, int &firstOwner, int &lastOwner);


	/// Initialize all the buckets for the tree walk
	int initBuckets();
	template <class Tsmooth>
	void initBucketsSmooth(Tsmooth tSmooth);
	void smoothNextBucket();
	/// True if the bucket has a particle active in the current smooth
	bool bucketSmoothActive(int iBucket);
	/// The range of particle indices of the buckets with particles
	/// active in the current smooth (iLast < iFirst if none)
	void smoothActiveRange(int &iFirst, int &iLast);
	bool smoothReachesRemote(SmoothParams *params);
	int smoothWalkPriority(SmoothParams *params);
	/// Particles active in the current smooth, per bucket; counted by
	/// initBucketsSmooth() so that inactive buckets cost no particle loops
	std::vector<int> bucketNSmoothActive;
	/// Per bucket, whether it may hold a particle flagged TYPE_NbrOfACTIVE:
	/// recorded by the set-up of a smooth whose params bNbrFlagActive(),
	/// valid (bNbrFlagRecord) until a smooth of other params starts or
	/// clearRungBounds()
	std::vector<char> bucketNbrFlagged;
	bool bNbrFlagRecord;
	/// Per bucket, whether markActivesLocal() found it within reach of an
	/// active (its box meets an active's ball, or it got an inverse mark):
	/// a superset of the buckets that the actives pass and the marking
	/// flagged.  The next recording smooth set-up uses it in place of the
	/// scan of every particle (bGeoFlagRecord), once.
	std::vector<char> bucketGeoFlagged;
	bool bGeoFlagRecord = false;
	void reSmoothNextBucket();
	void reSmoothBucketSetup(int iBucket);
	void markSmoothNextBucket();
	void smoothBucketComputation();
	void smoothWalkBucket(TreeWalk *tw, State *state, int iBucket);
	/// Kind of the current smooth walk (SmoothWalkKind)
	int iSmoothKind;
	/// SmoothParams::iCountTypeAfter() of the running re-smooth.
	int iSmoothCountType = 0;
	/// The particles of iSmoothCountType are flagged TYPE_NbrOfACTIVE
	bool bSmoothCountFlagged = false;
	void contributeSmoothDone(const CkCallback &cb);
	bool smoothShareBatch(int iKind);
	/// The ball query of the current ReSmooth pass (ballQueryStart());
	/// NULL if this piece sent none
	BallQueryState *bq = NULL;
	/// Ball queries this piece has sent
	int iBallQuerySeq = 0;
	void ballQueryStart();
	bool ballQueryRemote(GenericTreeNode *node, int reqID,
			     std::vector<int> &nodes);
	void ballQuerySend(const int *nodes, int n, int iStat);
	void ballQueryDone();
	bool ballQueryCheck(int iBucket);
	bool ballQueryWriteback();
	void smoothBucketShared(int iKind, int iBucket,
				std::vector<SmoothFrontierItem> *frontier);
	template <class TCompute, class TWalk>
	void smoothBucketSharedT(int iBucket,
				 std::vector<SmoothFrontierItem> *frontier,
				 bool bWalkDone);
	void smoothFrontierResume(const SmoothFrontierItem &f);
	void smoothFinishBucket(int iKind, int iBucket);
	void smoothSetupBarrier();
	void smoothSetupDone();
	void smoothIdleDone();
	/** @brief Start the treewalk for the next bucket among those belonging
	 * to me. The buckets are simply ordered in a vector.
	 */
	void startNextBucket();
	/** @brief Start a full step of bucket computation, it sends a message
	 * to trigger nextBucket() which will loop over all the buckets.
	 */
	void doAllBuckets();
	void cudaFinishAllBuckets(int fromEwald);
	void cudaFinishAffectedBuckets(int *affectedBuckets, int numBuckets, int bRemote);
	void reconstructNodeLookup(GenericTreeNode *node);
	//void rebuildSFCTree(GenericTreeNode *node,GenericTreeNode *parent,int *);

public:
 TreePiece() : pieces(thisArrayID), root(0),
            iPrevRungLB (-1), sTopDown(0), sGravity(0),
            sPrefetch(0), sLocal(0), sRemote(0), sPref(0), sSmooth(0), 
            nPrevActiveParts(0) {
	  dm = NULL;
	  foundLB = Null; 
	  iterationNo=0;
	  activeRung = 0;
	  gravActiveRung = 0;
	  usesAtSync = true;
	  pTreeNodes = NULL;
	  pNodePoolSpare = NULL;
	  bucketReqs=NULL;
	  nCacheAccesses = 0;
	  memWithCache = 0;
	  memPostCache = 0;
	  nNodeCacheEntries = 0;
	  nPartCacheEntries = 0;
	  completedActiveWalks = 0;
	  myPlace = -1;
    //openingDiffCount=0;
    chunkRootLevel=0;
    //splitters = NULL;
#if COSMO_STATS > 0
	  nodesOpenedLocal = 0;
	  nodesOpenedRemote = 0;
	  nodeInterLocal = 0;
	  particleInterLocal = 0;

	  numOpenCriterionCalls=0;

	  piecemass = 0.0;
#endif
	  particleInterRemote = NULL;
	  nodeInterRemote = NULL;

#if INTERLIST_VER > 0
	  sInterListWalk = NULL;
#endif
          bUseCpu = 1;
#ifdef CUDA
          numActiveBuckets = -1;
#ifdef HAPI_TRACE
          localNodeInteractions = 0;
          localPartInteractions = 0;
          remoteNodeInteractions = 0;
          remotePartInteractions = 0;
          remoteResumeNodeInteractions = 0;
          remoteResumePartInteractions = 0;
#endif
#endif

	  tmpTime=0.0;
	  totalTime=0.0;
	  // temporarely set to -1, it will updated after the tree is built
	  numChunks=-1;
	  prefetchRoots = NULL;

          incomingParticlesMsg.clear();
          incomingParticlesArrived = 0;
          incomingParticlesSelf = false;
          keepBegin = keepEnd = keepNGas = keepNStar = 0;
          incomingNodeBins.clear();

          myParticles = NULL;
          mySPHParticles = NULL;
          myStarParticles = NULL;
	  myNumParticles = myNumSPH = myNumStar = 0;
          myNumActiveParticles = 0;
          numBuckets = 0;
	  nStore = nStoreSPH = nStoreStar = 0;
          bBucketsInited = false;
          clearRungBounds();
	  myTreeParticles = -1;
	  orbBoundaries.clear();
	  boxes = NULL;
	  splitDims = NULL;
	  bGasCooling = 0;
	  uDotCandRung = -1;

          localTreeBuildComplete = false;
          bProcMoments = false;
	}

    TreePiece(CkMigrateMessage* m): pieces(thisArrayID) {

	  usesAtSync = true;
	  //localCache = NULL;
	  dm = NULL;
	  bucketReqs = NULL;
	  numChunks=-1;
	  nCacheAccesses = 0;
	  memWithCache = 0;
	  memPostCache = 0;
	  nNodeCacheEntries = 0;
	  nPartCacheEntries = 0;
	  completedActiveWalks = 0;
	  prefetchRoots = NULL;
	  root = NULL;
	  pTreeNodes = NULL;
	  pNodePoolSpare = NULL;

      sTopDown = 0;
	  sGravity = NULL;
	  sPrefetch = NULL;
	  sSmooth = NULL;
#if INTERLIST_VER > 0
	  sInterListWalk = NULL;
#endif

          incomingParticlesMsg.clear();
          incomingParticlesArrived = 0;
          incomingParticlesSelf = false;
          keepBegin = keepEnd = keepNGas = keepNStar = 0;
          incomingNodeBins.clear();

	  nodeInterRemote = NULL;
          particleInterRemote = NULL;
	  uDotCandRung = -1;

	  orbBoundaries.clear();
	  boxes = NULL;
	  splitDims = NULL;
          bBucketsInited = false;
          clearRungBounds();
	  myTreeParticles = -1;


          localTreeBuildComplete = false;
          bProcMoments = false;
	}

        private:
        void freeWalkObjects();
	void allocateStars() {
	    nStoreStar = (int) (myNumStar*(1.0 + dExtraStore));
	    // Stars tend to form out of gas, so make sure there is
	    // enough room.
	    nStoreStar += 12 + (int) (myNumSPH*dExtraStore);
	    myStarParticles = new extraStarData[nStoreStar];
	    }

        public:
	~TreePiece() {
	  if (verbosity>1) ckout <<"Deallocating treepiece "<<thisIndex<<endl;
	  if(nStore > 0) delete[] myParticles;
	  if(nStoreSPH > 0) delete[] mySPHParticles;
	  if(nStoreStar > 0) delete[] myStarParticles;
	  delete[] nodeInterRemote;
	  delete[] particleInterRemote;
	  delete[] bucketReqs;

	  deleteTree();
	  delete pNodePoolSpare;

	  if(boxes!= NULL ) delete[] boxes;
	  if(splitDims != NULL) delete[] splitDims;

#ifndef COOLING_NONE
	  if(bGasCooling)
	      CoolDerivsFinalize(CoolData);
#endif
          if (verbosity>1) ckout <<"Finished deallocation of treepiece "<<thisIndex<<endl;
	}

	void setPeriodic(int nReplicas, Vector3D<cosmoType> fPeriod, int bEwald,
			 double fEwCut, double fEwhCut, int bPeriod,
                         int bComove, double dRhoFac);
	void BucketEwald(GenericTreeNode *req, int nReps,double fEwCut);
       void calculateEwald(dummyMsg *msg);
       void calculateEwaldUsingCkLoop(int yield_num);
  void callBucketEwald(int id);
  void doParallelNextBucketWork(int id, LoopParData* lpdata);
	void initCoolingData(const CkCallback& cb);
    void initLWData(const CkCallback& cb);
	// Scale velocities (needed to convert to canonical momenta for
	// comoving coordinates.)
	void velScale(double dScale, const CkCallback& cb);

	/// @brief Load I.C. from NChilada file
        /// @param dTuFac conversion factor from temperature to
        /// internal energy
        void loadNChilada(const std::string& filename, const double dTuFac,
                          const CkCallback& cb);
        void readFloatBinary(OutputParams& params, int bParaRead,
            const CkCallback& cb);
	/// @brief Load I.C. from Tipsy file
        /// @param filename tipsy file
        /// @param dTuFac conversion factor from temperature to
        /// internal energy
        /// @param bDoublePos Positions are in double precision
        /// @param bDoubleVel Velocities are in double precision
	void loadTipsy(const std::string& filename, const double dTuFac,
                       const bool bDoublePos,
                       const bool bDoubleVel,
		       const CkCallback& cb);
        /// @brief read a tipsy array file (binary or ascii)
        void readTipsyArray(OutputParams& params, const CkCallback& cb);
        void resetMetals(const CkCallback& cb);
        void getMaxIOrds(const CkCallback& cb);
        void RestartEnergy(double dTuFac, const CkCallback& cb);
        void findTotalMass(const CkCallback &cb);
        void recvTotalMass(CkReductionMsg *msg);

        void fillWriters(int64_t _nMaxOrder);
        /// @brief Set the load balancing data after a restart from
        /// checkpoint.
        void resetObjectLoad(const CkCallback& cb);
	// Assign keys after loading tipsy file and finding Bounding box
	void assignKeys(CkReductionMsg* m);
	void assignKeysBox(const OrientedBox<float> &box, const CkCallback &cb);
	void wrapDeferred();
	/// @brief r into the periodic box, by at most one period per dimension
	void wrapIntoBox(Vector3D<cosmoType> &r) {
	    for(int j = 0; j < 3; j++) {
	        if(r[j] >= 0.5*fPeriod[j]) {
	            r[j] -= fPeriod[j];
	        }
	        if(r[j] < -0.5*fPeriod[j]) {
	            r[j] += fPeriod[j];
	        }
	    }
	}
	void keepKeysNoSort(const CkCallback &cb);
	void sortParticlesByKey();
	void evaluateBoundaries(SFC::Key* keys, const int n, int isRefine, int maxRung, const CkCallback& cb);
	void unshuffleParticles(CkReductionMsg* m);
	void acceptSortedParticles(ParticleShuffleMsg *);
	void computeShuffleBins();
	void fillNodeShuffle();
	void acceptNodeShuffleBin(intptr_t bufAddr, int iBin);
	void checkNodeShuffleComplete();
	void finishSortedParticles();
  void shuffleAfterQD();
  void unshuffleParticlesWoDD(const CkCallback& cb);
  void updatePlace(const CkCallback& cb);
  void acceptSortedParticlesFromOther(ParticleShuffleMsg *);
  void setNumExpectedNeighborMsgs();

  /*****ORB Decomposition*******/
  void initORBPieces(const CkCallback& cb);
  void initBeforeORBSend(unsigned int myCount, unsigned int myCountGas,
			 unsigned int myCountStar,
			 const CkCallback& cb, const CkCallback& cback);
  void sendORBParticles();
  void acceptORBParticles(const GravityParticle* particles, const int n);
  void acceptORBParticles(const GravityParticle* particles, const int n,
			  const extraSPHData *pGas, const int nGasIn,
			  const extraStarData *pStar, const int nStarIn);
  void finalizeBoundaries(ORBSplittersMsg *splittersMsg);
  void evaluateParticleCounts(ORBSplittersMsg *splittersMsg);
  /*****************************/

  void kick(int iKickRung, double dDelta[MAXRUNG+1], int bClosing,
	    int bNeedVPred, int bGasIsothermal, double dMaxEnergy, double duDelta[MAXRUNG+1],
        double gammam1, double dThermalCondSatCoeff,
        double dMultiPhaseMaxTime, double dMultiPhaseMinTemp, double dEvapCoeff,
        int nSmooth, const CkCallback& cb);
  void kickParticles(int iKickRung, const double dDelta[MAXRUNG+1],
        int bClosing, int bNeedVPred, int bGasIsothermal, double dMaxEnergy,
        const double duDelta[MAXRUNG+1], double gammam1,
        double dThermalCondSatCoeff, double dMultiPhaseMaxTime,
        double dMultiPhaseMinTemp, double dEvapCoeff, int nSmooth);
  void drift(double dDelta, int bNeedVPred, int bGasIsothermal, double dvDelta,
             double duDelta, int nGrowMass, bool buildTree, double dMaxEnergy,
	     const CkCallback& cb);
  void closeSubstep(const KickArgs &kickA, const UDotArgs &uDotA,
                    const CoolTimeArgs &cool, int iEmergRung,
                    double dEmergDelta, double dEmergThresh,
                    const AdjustArgs &adjA, const CkCallback &cbAdjust,
                    const CkCallback &cbEmerg);
  void driftParticle(GravityParticle *p, const DriftArgs &d);
  void driftRange(int iFirst, int iLast, const DriftArgs &d,
                  const DriftArgs *dFirst, int iHalfRung,
                  OrientedBox<float> &box, int &iMaxRung);
  void driftAll(const DriftArgs &d, const DriftArgs *dFirst, int iHalfRung,
                int buildTree, const CkCallback& cb);
  void driftSweep(const DriftArgs &d, const DriftArgs *dFirst, int iHalfRung,
                  OrientedBox<float> &box, int &iMaxRung);
  void driftDeferred(const CkCallback &cb);
  void driftPendingBucket(int iFirst, int iLast);
  void driftPendingDone();
  void driftHalfGas(const DriftArgs &d, int iHalfRung);
  void openSubstep(int iTruncRung, const CoolTimeArgs &cool,
                   const UDotArgs &uDotA, int bKick, const KickArgs &kickA,
                   const DriftArgs &driftA, int iHalf, int iHalfRung,
                   const DriftArgs &driftB, int bBuildTree, int iCountRung,
                   const CkCallback &cb, const CkCallback &cbCount);
  void initAccel(int iKickRung, const CkCallback& cb);
#ifdef COOLING_MOLECULARH
  void distribLymanWerner(const CkCallback& cb);
#endif /*COOLING_MOLECULARH*/

  void applyFrameAcc(int iKickRung, Vector3D<double> frameAcc, const CkCallback& cb);
/**
 * @brief Apply an external force
 * @param activeRung The rung to apply the force.
 * @param exForce The external force object
 * @param cb Callback function
 */
  void externalForce(int activeRung, const ExternalForce& exForce, int bKepStep,
                       const CkCallback& cb);
#ifdef OUTURBDRIVER
/**
 * @brief One turbulence driving pass over the gas (outurb.cpp)
 * @param iOperation OUTURB_OP_* operation
 * @param forcing Driving field at the current OU update
 * @param iActiveRung Rung (and higher) of the force calculation
 * @param bUpdateCached Swap the stored sample in the accelerations
 * @param vMean, aMean Velocity and acceleration to subtract
 * @param cb Callback for the OUTurbSums reduction
 */
  void outurbPass(int iOperation, const OUTurbForcing& forcing,
                  int iActiveRung, int bUpdateCached,
                  Vector3D<double> vMean, Vector3D<double> aMean,
                  const CkCallback& cb);
#endif

/**
 * Adjust timesteps of active particles.
 * @param iKickRung The rung we are on.
 * @param bEpsAccStep Use sqrt(eps/acc) timestepping
 * @param bEpsAccH Gas: use h alone instead of min(h, eps) in it
 * @param bGravStep Use sqrt(r^3/GM) timestepping
 * @param bKepStep Use stepping based on peri distance to central star
 * @param bSphStep Use Courant condition
 * @param dEta Factor to use in determing timestep
 * @param dEtaCourant Courant factor to use in determing timestep
 * @param dEtauDot Factor to use in uDot based timestep
 * @param dDiffCoeff Diffusion coefficent
 * @param dEtaDiffusion Factor to use in diffusion based timestep
 * @param dDelta Base timestep
 * @param dAccFac Acceleration scaling for cosmology
 * @param dCosmoFac Cosmo scaling for Courant
 * @param dhMinOverSoft minimum smoothing parameter.
 * @param dResolveJeans multiple of Jeans length to be resolved.
 * @param bDoGas We are calculating gas forces.
 * @param cb Callback function reduces currrent maximum rung
 */
#ifdef COLLISION
  void adjust(int iKickRung, int bCollStep, int bEpsAccStep, int bEpsAccH,
          int bGravStep, int bKepStep, int bSphStep,
          double dEta, double dEtaCourant,
          double dEtauDot, double dDiffCoeff, double dEtaDiffusion,
          double dDelta, double dAccFac,
          double dCosmoFac, double dhMinOverSoft,
                  double dResolveJeans,
	      double dFDMDtFac,
	      int bDoGas,
	      const CkCallback& cb);
#else
  void adjust(int iKickRung, int bEpsAccStep, int bEpsAccH,
          int bGravStep, int bSphStep,
          double dEta, double dEtaCourant,
          double dEtauDot, double dDiffCoeff, double dEtaDiffusion,
          double dDelta, double dAccFac,
          double dCosmoFac, double dhMinOverSoft,
                  double dResolveJeans,
	      double dFDMDtFac,
	      int bDoGas,
	      const CkCallback& cb);
#endif
  /**
   * @brief Truncate the highest rung
   * @param iCurrMaxRung new maximum rung.
   * @param cb callback.
   */
  void truncateRung(int iCurrMaxRung, const CkCallback& cb);
  void truncateRungParticles(int iCurrMaxRung);
  void SingleStep(int iCurrMaxRung, int iKickRung, const CkCallback &cb);
  void rungStats(const CkCallback& cb);
  void countActive(int activeRung, const CkCallback& cb);
  void countActiveParticles(int activeRung, int64_t nActive[2]);
  /// @brief count total number of particles of given type
  void countType(int iType, const CkCallback& cb);
  void outputBlackHoles(const std::string& pszFileName, double dvFac,
                        long lFPos, const CkCallback &cb);
  /// @brief set sink type based on formation time.
  void SetSink(double dSinkMassMin, const CkCallback &cb);
  /// @brief set sink timesteps.
  void SinkStep(int iCurrSinkRung, int iKickRung, const CkCallback &cb);
  void formSinks(int bJeans, double dJConst2, int bDensity,
		 double dDensityCut, double dTime, int iKickRung, int bSimple,
		 const CkCallback &cb);
  void emergencyAdjust(int iRung, double dDelta, double dDeltaThresh,
		       const CkCallback &cb);
  int emergencyAdjustParticles(int iRung, double dDelta, double dDeltaThresh);
  void assignDomain(const CkCallback& cb);
  void starCenterOfMass(const CkCallback& cb);
  void calcMaxVals(const CkCallback& cb);
  void calcMinVals(const CkCallback& cb);
  void calcEnergy(const CkCallback& cb);
  /// add new particle
  void newParticle(GravityParticle *p);
  void adjustTreePointers(GenericTreeNode *node, GravityParticle *newParts);
  /// Count add/deleted particles, and compact main particle storage.
  void colNParts(const CkCallback &cb);
  /// Assign iOrders to recently added particles.
  void newOrder(const NewMaxOrder *nStarts, const int n, int bUseStoch, const CkCallback &cb) ;
  
  /// Update total particle numbers
  void setNParts(int64_t _nTotalSPH, int64_t _nTotalDark,
		 int64_t _nTotalStar, const CkCallback &cb);
  /// @brief Set the gravitational softening on all particles
  void setSoft(const double dSoft, const CkCallback &cb);
	void physicalSoft(const double dSoftMax, const double dFac,
			  const int bSoftMaxMul, const CkCallback& cb);
	void growMass(int nGrowMass, double dDeltaM, const CkCallback& cb);
	void InitEnergy(double dTuFac, double z, double dTime, double gammam1,
			const CkCallback& cb);
    void InitBFieldOverRho(const CkCallback& cb);
    void updatefBall(int nSmooth, double gamma, int bStarting, int bFlagged, const CkCallback& cb);
    void updatefDensityQ(const CkCallback& cb);
    void restoreCorrDensity(int nSmooth, const CkCallback& cb);
    void corrStartSph(int nSmooth, int activeRung, int bActivesOnly, double dBallMaxFac, int bDrifted, const CkCallback& cb);
    void divBCleanStep(int activeRung, double dt, int iWhat, const CkCallback& cb);
    void divBCleanStepLocal(int activeRung, double dt, int iWhat);
    void divBCleanStats(int activeRung, double dtFacCourant, int iWhat,
                        double dArg, const CkCallback& cb);
#ifdef FDM
    void fdmHPrep(int bAll, double dFac, const CkCallback& cb);
    void fdmSoftH(const CkCallback& cb);
#endif
#ifdef CORRPARTITION_ENTROPY_CLEANING
    void entropyMeanContrib(const CkCallback& cb);
    void applyEntropyMean(double mean, const CkCallback& cb);
#endif
#ifdef MHD
    void fluxSumContrib(const CkCallback& cb);
    void applyFluxShift(double dBx, double dBy, double dBz, int iWeight, const CkCallback& cb);
#endif
	void updateuDot(int activeRung, double duDelta[MAXRUNG+1],
			double dStartTime[MAXRUNG+1], int iCoolGen, double dCoolZ,
			double dCoolTime, int bCool, int bAll,
			int bUpdateState, double gammam1, double dResolveJeans,
			int bCkLoop, int iListRung, double dBallMaxFac,
			const CkCallback& cb);
	bool updateuDotParticles(int activeRung, const double duDelta[MAXRUNG+1],
			const double dStartTime[MAXRUNG+1], int bCool,
			int bUpdateState, int bAll, double gammam1,
			double dResolveJeans, int bCkLoop, int iListRung,
			const std::function<void()> &rest);
	void ballMax(int activeRung, double dFac, const CkCallback& cb);
	void ballMaxParticles(double dhFac);
	void ballMaxChanged(double dhFac, int iActiveRung);
    void adiabaticGasPressureRange(int iFirst, int iLast, double gamma, double gammam1, double dTuFac, double dThermalCondCoeff,
        double dThermalCond2Coeff, double dThermalCondSatCoeff, double dThermalCond2SatCoeff,
        double dEvapMinTemp, double dtFacCourant, double dResolveJeans);
    void gasPressureRange(int iFirst, int iLast, const GasPressureArgs &a);
#ifdef CORR_LIST_CHECK
    /// The drift set the gas pressure: the next pressure call compares
    bool bPressureDriftCheck = false;
#endif
    void getAdiabaticGasPressure(double gamma, double gammam1, double dTuFac, double dThermalCondCoeff,
        double dThermalCond2Coeff, double dThermalCondSatCoeff, double dThermalCond2SatCoeff,
        double dEvapMinTemp, double dDtCourantFac, double dResolveJeans,
        const CkCallback &cb);
    void getCoolingGasPressure(double gamma, double gammam1, double dThermalCondCoeff,
        double dThermalCond2Coeff, double dThermalCondSatCoeff, double dThermalCond2SatCoeff,
        double dEvapMinTemp, double dDtCourantFac, double dResolveJeans,
        const CkCallback &cb);
#ifdef SPLITGAS
	void SplitGas(double dInitGasMass, const CkCallback& cb);
#endif
#ifdef SUPERBUBBLE
	void markHotFeedback(double dEvapMinTemp, double dTime, const CkCallback& cb);
#endif
	inline COOL* Cool() {return dm->Cool;}
    inline LWDATA* LWData() {return dm->LWData;}
	/// @brief initialize random seed for star formation
	void initRand(int iRand, const CkCallback &cb);
	void FormStars(Stfm param, double dTime, double dDelta, double dCosmoFac,
		       const CkCallback& cb);
	void flushStarLog(const CkCallback& cb);
	void flushHMStarLog(const CkCallback& cb);
    void Feedback(const Fdbk &fb, double dTime, double dDelta,
               int bCkLoop, const CkCallback& cb);
	void massMetalsEnergyCheck(int bPreDist, const CkCallback& cb);
#ifdef COLLISION
    void delEjected(double dDelDist, const CkCallback& cb);
    void getNearCollPartners(const CkCallback& cb);
    void getCollInfo(const CkCallback& cb);
    void getCollInfo(int64_t iOrder, const CkCallback& cb);
    void logOverlaps(const CkCallback& cb);
    void resolveCollision(Collision coll, const ColliderInfo &c1, const ColliderInfo &c2,
                          double baseStep, double timeNow, double dCentMass, const CkCallback& cb);
    void sameHigherRung(int64_t iord1, int rung1, int64_t iord2, int rung2, const CkCallback& cb);
    void resolveWallCollision(Collision coll, const ColliderInfo &c1, const CkCallback& cb);
    void unKickCollStep(int iKickRung, double dDeltaBase, const CkCallback& cb);
    void placeOnCollRung(int64_t iOrder, int collStepRung, const CkCallback& cb);
    void resetRungs(const CkCallback& cb);
    void getNeedCollStep(int collStepRung, const CkCallback& cb);
#endif
	void SetTypeFromFileSweep(int iSetMask, char *file,
	   struct SortStruct *ss, int nss, int *pniOrder, int *pnSet);
	void setTypeFromFile(int iSetMask, char *file, const CkCallback& cb);
	void getCOM(const CkCallback& cb, int bLiveViz);
	void getCOMByType(int iType, const CkCallback& cb, int bLiveViz);
	void DumpFrame(InDumpFrame in, const CkCallback& cb, int liveVizDump) ;
	void liveVizDumpFrameInit(liveVizRequestMsg *msg);
	void setProjections(int bOn);

	/// \brief Charm entry point to build the tree (called by Main).
#ifdef PUSH_GRAVITY
	void buildTree(int bucketSize, const CkCallback& cb, bool merge);
#else
	void buildTree(int bucketSize, const CkCallback& cb);
#endif

	/// \brief Real tree build, independent of other TreePieces.
	void startOctTreeBuild(CkReductionMsg* m);
  void recvBoundary(SFC::Key key, NborDir dir);
	void recvdBoundaries(CkReductionMsg* m);

  /********ORB Tree**********/
  //void receiveBoundingBoxes(BoundingBoxes *msg);
  void startORBTreeBuild(CkReductionMsg* m);
  OrientedBox<float> constructBoundingBox(GenericTreeNode *node,int level, int numChild);
  void buildORBTree(GenericTreeNode * node, int level);
  /**************************/

  /// When the node is found to be NULL, forward the request
	bool sendFillReqNodeWhenNull(CkCacheRequestMsg<KeyType> *msg);
	/// Request the moments for this node.
	void requestRemoteMoments(const Tree::NodeKey key, int sender);
	bool serveRemoteMomentsShared(const Tree::NodeKey key, int sender);
	void receiveRemoteMoments(const Tree::NodeKey key, Tree::NodeType type,
    int firstParticle, int numParticles, int remIdx, int remNode,
    const MultipoleMoments& moments, const OrientedBox<double>& box,
            const OrientedBox<double>& boxBall,
            const unsigned int iParticleTypes, const int64_t nSPH);

	/// Entry point for the local computation: for each bucket compute the
	/// force that its particles see due to the other particles hosted in
	/// this TreePiece. The opening angle theta has already been passed
	/// through startGravity().  This function just calls doAllBuckets().
	void calculateGravityLocal();
	/// Do some minor preparation for the local walk then
	/// calculateGravityLocal().

	void commenceCalculateGravityLocal();

	/// Entry point for the remote computation: for each bucket compute the
	/// force that its particles see due to the other particles NOT hosted
	/// by this TreePiece, and belonging to a subset of the global tree
	/// (specified by chunkNum).
	void calculateGravityRemote(ComputeChunkMsg *msg);
  void executeCkLoopParallelization(LoopParData *lpdata, int startbucket,
      int yield_num, int chunkNum, State* gravityState);
  int doBookKeepingForTargetActive(int curbucket, int end, int chunkNum, bool
    updatestate, State* gravityState);
  int doBookKeepingForTargetInactive(int chunkNum, bool updatestate,
    State* gravityState);

	/// As above but for the Smooth operation
	void calculateSmoothLocal();
	void calculateReSmoothLocal();
	void calculateMarkSmoothLocal();
	void nextBucketSmooth(dummyMsg *msg);
	void nextBucketReSmooth(dummyMsg *msg);
	void nextBucketMarkSmooth(dummyMsg *msg);
#if INTERLIST_VER > 0
#if 0
  void calculateForceRemoteBucket(int bucketIndex, int chunk);
  void calculateForceLocalBucket(int bucketIndex);
#endif
#endif

  /// @brief Start a tree based gravity computation.
  /// @param am the active rung for the computation
  /// @param theta the opening angle
  /// @param bUseCpu_ whether the cpu or gpu is being used
  /// @param cb the callback to use after all the computation has finished
  void startGravity(int am, int bUseCpu_, double myTheta, const CkCallback& cb);
  /// Setup utility function for all the smooths.  Initializes caches.
  void setupSmooth();
  /// Start a tree based smooth computation.
  /// @param p parameters, including the type, of the smooth.
  /// @param iLowhFix true if a minimum h/softening is used.
  /// @param nSmooth Number of particles to smooth over.
  /// @param dfBall2OverSoft2 square of minimum ratio of h to softening.
  /// @param cb the callback to use after all the computation has finished
  /// @reference SmoothParams
  void startSmooth(SmoothParams *p, int iLowhFix, int nSmooth,
		   double dfBall2OverSoft2, const CkCallback &cb);
  void startReSmooth(SmoothParams *p, const CkCallback& cb);
  void reSmoothSaved(SmoothParams *p, const CkCallback& cb);
  void reSmoothSavedInit(SmoothParams *p);
  static void reSmoothSavedNode(SmoothParams *p,
                                std::vector<std::pair<int, TreePiece *> > &pieces);
  static void forPiecesNode(std::vector<std::pair<int, TreePiece *> > &pieces,
                            const std::function<void(TreePiece *)> &f,
                            bool bSmoothProf);
  void reSmoothSavedRange(SmoothParams *p, int iFirst, int iLast);
  void savedReplayShare(SmoothParams *p,
                        std::vector<std::pair<int, TreePiece *> > &pieces);
  void startMarkSmooth(SmoothParams *p, const CkCallback& cb);
  void gatherMarkActives(int activeRung, int nSmoothGrown,
                         const CkCallback& cb);
  void markActivesLocal(int iGen, int bGather, int n, double *data,
                        const CkCallback& cb);

  void finishNodeCache(const CkCallback& cb);
  void finishNodeCacheLocal();

    /// @brief Retrieve the remote node, goes through the cache if present
    /// parent/which: the slot the walker read as empty; the SMP node
    /// cache starts there (NULL: look the key up from the root, as for
    /// prefetch chunk roots). CkCacheManager ignores them.
    GenericTreeNode* requestNode(int remoteIndex, Tree::NodeKey lookupKey,
                                 int chunk, int reqID, int awi, void *source,
                                 GenericTreeNode *parent = NULL, int which = -1);
	/// @brief Receive a request for Nodes from a remote processor, copy the
	/// data into it, and send back a message.
	void fillRequestNode(CkCacheRequestMsg<KeyType> *msg);
	/** @brief Receive the node from the cache as following a previous
	 * request which returned NULL, and continue the treewalk of the bucket
	 * which requested it with this new node.
	*/
#if 0
	void receiveNode(GenericTreeNode &node, int chunk, unsigned int reqID);
#endif
	/// @brief Find the key in the KeyTable, and copy the node over the passed pointer
	const GenericTreeNode* lookupNode(Tree::NodeKey key);
	/// Find the particles starting at "begin", and return a pointer to it
	const GravityParticle* lookupParticles(int begin);

	/// @brief Check if we have done with the treewalk on a specific bucket,
	/// and if we have, check also if we are done with all buckets
	void finishBucket(int iBucket);

	void replicateTreePieces(const CkCallback& cb);

  void recvAck();

	/** @brief Routine which does the tree walk on non-local nodes. It is
	 * called back for every incoming node (which are those requested to the
	 * cache during previous treewalks), and continue the treewalk from
	 * where it had been interrupted. It will possibly made other remote
	 * requests.
	 */
	void cachedWalkBucketTree(GenericTreeNode* node, int chunk, int reqID);

#if INTERLIST_VER > 0
	void calculateForcesNode(OffsetNode node, GenericTreeNode *myNode,
				 int level,int chunk);
	void calculateForces(OffsetNode node, GenericTreeNode *myNode,
			     int level,int chunk);
#endif

    ExternalGravityParticle *requestParticles(Tree::NodeKey key,int chunk,
                                              int remoteIndex,int begin,
                                              int end,int reqID, int awi,
                                              void *source);
    GravityParticle *requestSmoothParticles(Tree::NodeKey key, int chunk,
                                            int remoteIndex, int begin,int end,
                                            int reqID, int awi, void *source);
	void fillRequestParticles(CkCacheRequestMsg<KeyType> *msg);
	void fillRequestSmoothParticles(CkCacheRequestMsg<KeyType> *msg);
	void flushSmoothParticles(CkCacheFillMsg<KeyType> *msg);
	void ballQueryReply(int n, const char *data);
	void ballQueryAck(int iSeq);
	void processReqSmoothParticles();

    void startlb(const CkCallback &cb, int activeRung, bool bDoLB);
  void setTreePieceLoad(int activeRung);
  void populateSavedPhaseData(int phase, double tpload, unsigned int activeparts);
  bool havePhaseData(int phase);
  void computeDDWeights(int maxRung);
  void savePhaseData(std::vector<double> &loads, std::vector<unsigned int>
    &parts_per_phase, double* shuffleloads, unsigned int *shuffleparts,
    int shufflelen);
	void ResumeFromSync();

	void outputStatistics(const CkCallback& cb);
	/// Collect the total statistics from the various chares
        void collectStatistics(const CkCallback &cb);

        /** @brief Entry method used to split the processing of all the buckets
         * in small pieces. It calls startNextBucket() _yieldPeriod number of
         * times, and then it returns to the scheduler after enqueuing a message
         * for itself.  After each startNextBucket() call, the state
         * is checked for completed walks (and forces calculated, and
         * finishBucket() is called to clean up.
	 */
        void nextBucket(dummyMsg *m);
  void nextBucketUsingCkLoop(dummyMsg *m);

	void report();
	void printTreeViz(GenericTreeNode* node, std::ostream& os);
	void printTree(GenericTreeNode* node, std::ostream& os);
	void pup(PUP::er& p);

        // jetley
        // need this in TreeWalk
        GenericTreeNode *getRoot() {return root;}
        // need this in Compute
	inline Vector3D<cosmoType> decodeOffset(int reqID) {
	    int offsetcode = reqID >> 22;
	    int x = (offsetcode & 0x7) - 3;
	    int y = ((offsetcode >> 3) & 0x7) - 3;
	    int z = ((offsetcode >> 6) & 0x7) - 3;

	    Vector3D<cosmoType> offset(x*fPeriod.x, y*fPeriod.y, z*fPeriod.z);

	    return offset;
	    }

        void receiveNodeCallback(GenericTreeNode *node, int chunk, int reqID, int awi, void *source);
        void receiveParticlesCallback(ExternalGravityParticle *egp, int num, int chunk, int reqID, Tree::NodeKey &remoteBucket, int awi, void *source);
        void receiveParticlesFullCallback(GravityParticle *egp, int num, int chunk, int reqID, Tree::NodeKey &remoteBucket, int awi, void *source);

        void balanceBeforeInitialForces(const CkCallback &cb);

        // For merging of remote moment requests
        // before sending messages during tree building
        public:
        void sendRequestForNonLocalMoments(GenericTreeNode *pickedNode);
        void mergeNonLocalRequestsDone();
        //void addTreeBuildMomentsClient(GenericTreeNode *targetNode, TreePiece *client, GenericTreeNode *clientNode);
        std::map<NodeKey,NonLocalMomentsClientList>::iterator createTreeBuildMomentsEntry(GenericTreeNode *pickedNode);


        private:
        // XXX - hashtable instead of map
        std::map<NodeKey,NonLocalMomentsClientList> nonLocalMomentsClients;
        bool localTreeBuildComplete;
        /// Remote nodes whose moments this piece requested for its process
        std::set<NodeKey> procMomentsAsked;
        /// This piece is counted in DataManager::nProcMomentsPieces
        bool bProcMoments;
        int getResponsibleIndex(int first, int last);
        

        GenericTreeNode *boundaryParentReady(GenericTreeNode *parent);
        void accumulateMomentsFromChild(GenericTreeNode *parent, GenericTreeNode *child);

        void deliverMomentsToClients(GenericTreeNode *);
        void deliverMomentsToClients(const std::map<NodeKey,NonLocalMomentsClientList>::iterator &it);
        void treeBuildComplete();
        void processRemoteRequestsForMoments();
        void phaseLoadsOut(GravityParticle *binBegin, GravityParticle *binEnd,
                           unsigned int *parts_per_phase, double *loads);
        void sendParticlesDuringDD(bool withqd);
        void mergeKeptParticlesAndSaveCentroid();
        bool otherIdlePesAvail();
        /// Particle sweeps (drift, gas pressure) this piece has started;
        /// every piece starts the same sweeps, so the count names a sweep.
        int iSweepGen = 0;
        /// This piece starts a particle sweep: its PE is no idle helper
        /// until all its pieces have finished the sweep.
        void sweepBegin();
        void sweepDone();
        /// The number of other PEs of the process that have no work left.
        int nOtherIdlePes();
        /// This piece has local buckets left in the current smooth pass, so
        /// its PE is no idle helper for the CkLoop sharing.
        bool bSmoothLocalBusy = false;
        void smoothLocalBegin();
        void smoothLocalDone();

};

/// @brief Class for shadow arrays to avoid reduction conflicts in
/// overlapping liveViz, SPH and gravity.
class LvArray : public CBase_LvArray {
 public:
    LvArray() {}
    LvArray(CkMigrateMessage* m) {}
    } ;

/// @brief The cooling integrator of each PE, for the particles of any piece
/// of its process (the cooling CkLoop in TreePiece::updateuDotParticles()).
class CoolingMgr : public CBase_CoolingMgr {
#ifndef COOLING_NONE
    clDerivsData *CoolData = NULL;
#endif
#ifdef CUDACOOL
    bool bGpuLaunch = false;    ///< a gpuLaunch() is on its way
#endif
 public:
    CoolingMgr() {}
    CoolingMgr(CkMigrateMessage *m) : CBase_CoolingMgr(m) {}
#ifndef COOLING_NONE
    /// This PE's cooling integrator, for particles of any piece
    clDerivsData *coolData(COOL *cl) {
        if(CoolData == NULL) CoolData = CoolDerivsInit(cl);
        return CoolData;
        }
#endif
#ifdef CUDACOOL
    void gpuFilled(const CoolGpu::Slots &s, std::function<void()> &&done);
    void gpuLaunch();
    void gpuDone();
    void gpuFinish(int iBatch);
#endif
};

#ifdef PUSH_GRAVITY
/// @brief Push gravity per process: each PE walks a share of the pushed
/// buckets over the merged tree of its process (see TreePiece.cpp).
class PushGravityMgr : public CBase_PushGravityMgr {
    /// Pieces of this process with pushed particles (rank 0 only): index,
    /// first particle in the gathered data, number of particles
    std::vector<int> ownerPiece, ownerOffset, ownerCount;
    /// One pushed bucket of this PE's share: its geometry, its particles in
    /// pushParts and the position of its first particle in pushResult
    struct PushItem {
        PushBucket b;
        int firstPart, n, resultOffset;
    };
    /// This PE's share of the pushed buckets, walked in time slices
    /// (pushSlice) so that SPH work and requests from other processes run
    /// in between
    std::vector<PushItem> pushItems;
    std::vector<ExternalGravityParticle> pushParts;
    std::vector<double> pushResult;
    std::vector<char> pushLocalPiece;
    unsigned int iPushItem = 0;
    int pushMaxBucket = 0;
    void pushSlice();
 public:
    PushGravityMgr() {}
    PushGravityMgr(CkMigrateMessage *m) : CBase_PushGravityMgr(m) {}
    void pushBuckets(CkReductionMsg *msg);
    void pushContinue();
    void pushResults(CkReductionMsg *msg);
};
#endif

int decodeReqID(int);
int encodeOffset(int reqID, int x, int y, int z);
bool bIsReplica(int reqID);
void printGenericTree(GenericTreeNode* node, std::ostream& os) ;
//bool compBucket(GenericTreeNode *ln,GenericTreeNode *rn);

#ifdef REDUCTION_HELPER

class TreePieceCounter : public CkLocIterator { 
  public:
    TreePieceCounter() { reset(); }
    void addLocation(CkLocation &loc);
    void reset();

  public:
    CkVec<TreePiece *> presentTreePieces;
};



class ReductionHelper : public CBase_ReductionHelper {
  public:
  ReductionHelper();
  ReductionHelper(CkMigrateMessage *);
  void pup(PUP::er &p);

  void countTreePieces(const CkCallback &cb);
  int64_t *binCountsFor(int nBins);
  void reduceBinCounts(int nBins, const CkCallback &cb);
  void evaluateBoundaries(SFC::Key *keys, const int n, int isRefine, int maxRung, const CkCallback& cb);
  void evaluateBoundaries(const CkBitVector &binsToSplit, const CkCallback& cb);

  private:
  void senseLocalTreePieces();

  private:

  CkVec<int64_t> myBinCounts;
  int numTreePiecesCheckedIn;

  TreePieceCounter localTreePieces;
  std::vector<SFC::Key> splitters;
};
#endif

/// @brief Used to count non-empty treepieces on the local processor.
class NonEmptyTreePieceCounter : public CkLocIterator {            
  public:
    NonEmptyTreePieceCounter() { reset(); }
    void addLocation(CkLocation &loc);
    void reset();

  public:
    int count;
};

#endif //PARALLELGRAVITY_H
