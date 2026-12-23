/// @file CacheInterface.cpp
///
/// Implementation of the interfaces used by the CacheManager.
///
#include "CacheInterface.h"
#include "ParallelGravity.h"
#include "TreePieceReplica.h"
#include "Opt.h"
#include "smooth.h"
#include "Compute.h"
#include "TreeWalk.h"

EntryTypeGravityParticle::EntryTypeGravityParticle() {
  CkCacheFillMsg<KeyType> msg(0);
}

/// @param idx Index of the TreePiece
/// @param key Key of the requested bucket.
///
/// Calls TreePiece::fillRequestParticles() to fullfill the request.
void * EntryTypeGravityParticle::request(CkArrayIndexMax& idx, KeyType key) {
  if(_gravPartShare) {
      // Another PE of this process may hold the particles already, or have
      // a request in flight whose reply will be copied to this PE.
      bool bSend;
      void *data = ((DataManager *) CkLocalNodeBranch(dataManagerID))->partShareRequest(key, bSend);
      if(!bSend) return data;
      }
  CkCacheRequestMsg<KeyType> *msg = new (32) CkCacheRequestMsg<KeyType>(key, CkMyPe());

  // This is a high priority message
  *(int*)CkPriorityPtr(msg) = -100000000;
  CkSetQueueing(msg, CK_QUEUEING_IFIFO);
  treeProxy[*idx.data()].fillRequestParticles(msg);
  return NULL;
}

/// @param msg Message containing requested data.
/// @param chunk chunk of cache
/// @param from Index of TreePiece which supplied the data
/// @return pointer to cached data
void * EntryTypeGravityParticle::unpack(CkCacheFillMsg<KeyType> *msg, int chunk, CkArrayIndexMax &from) {
  CacheParticle *data = (CacheParticle*) msg->data;
  data->msg = msg;
  std::vector<int> waiters;
  if(_gravPartShare
     && ((DataManager *) CkLocalNodeBranch(dataManagerID))->partShareArrived(msg, waiters))
      for(int pe : waiters)
          cacheGravPart[pe].recvData((CkCacheFillMsg<KeyType> *) CkCopyMsg((void **) &msg));
  return (void*) data;
}

void EntryTypeGravityParticle::writeback(CkArrayIndexMax& idx, KeyType k, void *data) { }

void EntryTypeGravityParticle::free(void *data) {
  // NULL for particles another PE fetched (DataManager::partShareClear())
  if(((CacheParticle*)data)->msg != NULL)
      CkFreeMsg(((CacheParticle*)data)->msg);
}

int EntryTypeGravityParticle::size(void * data) {
  CacheParticle *p = (CacheParticle *) data;
  return sizeof(CacheParticle) + (p->end - p->begin) * sizeof(ExternalGravityParticle);
}

/// @param requestorID ID of TreePiece CkArray
/// @param requestorIdx Index of requesting TreePiece
/// @param key Key of bucket requested
/// @param userData Encodes which bucket and which walk requested this
/// data.
/// @param data Pointer to the cached data
/// @param chunk Which chunk is this for.
void EntryTypeGravityParticle::callback(CkArrayID requestorID, CkArrayIndexMax &requestorIdx, KeyType key, CkCacheUserData &userData, void *data, int chunk) {
  CkArrayIndex1D idx(requestorIdx.data()[0]);
  CProxyElement_TreePiece elem(requestorID, idx);
  CacheParticle *cp = (CacheParticle *)data;
  int reqID = (int)(userData.d0 & 0xFFFFFFFF);
  int awi = userData.d0 >> 32;
  void *source = (void *)userData.d1;

  elem.receiveParticlesCallback(cp->part, cp->end - cp->begin + 1, chunk, reqID, key, awi, source);
}


void TreePiece::fillRequestParticles(CkCacheRequestMsg<KeyType> *msg) {
  // the key used in the cache is shifted to the left of 1, this makes
  // a clear distinction between nodes and particles
  const GenericTreeNode *bucket = lookupNode(msg->key >> 1);
  CkAssert(bucket != NULL);
  int total = sizeof(CacheParticle) + (bucket->lastParticle - bucket->firstParticle) * sizeof(ExternalGravityParticle);
  CkCacheFillMsg<KeyType> *reply = new (total) CkCacheFillMsg<KeyType>(msg->key);
  CkAssert(reply != NULL);
  CacheParticle *data = (CacheParticle*)reply->data;
  CkAssert(data != NULL);
  data->begin = bucket->firstParticle;
  data->end = bucket->lastParticle;
  
  for (unsigned int i=0; i<bucket->particleCount; ++i) {
    data->part[i] = *((ExternalGravityParticle*)&myParticles[i+bucket->firstParticle]);
  }
  
  cacheGravPart[msg->replyTo].recvData(reply);
  
  delete msg;
}

/// A compact fill record (SR_CLEAN) from a particle at bucket offset off
static void packCompactFill(CompactSmoothFill &r, GravityParticle &p, int off)
{
    r.iBucketOff = off;
    r.iType = p.iType;
    r.rung = p.rung;
    r.position[0] = p.position.x;
    r.position[1] = p.position.y;
    r.position[2] = p.position.z;
    r.mass = p.mass;
    r.fDensity = p.fDensity;
#ifdef MHD
    r.BPred[0] = p.BPred().x;
    r.BPred[1] = p.BPred().y;
    r.BPred[2] = p.BPred().z;
    r.BCleanPred = p.BCleanPred();
#endif
#ifdef CORRPARTITION
    r.fDivvCGradH = p.fDivvCGradH();
#endif
}

/// Fill a cached copy (extraData already set) from a compact record
static void unpackCompactFill(const CompactSmoothFill &r, GravityParticle *p)
{
    p->iType = r.iType;
    p->rung = r.rung;
    p->position = Vector3D<cosmoType>(r.position[0], r.position[1], r.position[2]);
    p->mass = r.mass;
    p->fDensity = r.fDensity;
#ifdef MHD
    p->BPred() = Vector3D<double>(r.BPred[0], r.BPred[1], r.BPred[2]);
    p->BCleanPred() = r.BCleanPred;
#endif
#ifdef CORRPARTITION
    p->fDivvCGradH() = r.fDivvCGradH;
#endif
}

/// The vectors of the records, as three doubles
template <class V> static inline void vecOut(double *a, const V &v)
{
    a[0] = v.x; a[1] = v.y; a[2] = v.z;
}
template <class V> static inline void vecIn(V &v, const double *a)
{
    v.x = a[0]; v.y = a[1]; v.z = a[2];
}

static void packPreForceFill(PreForceFill &r, GravityParticle &p, int off)
{
    r.iBucketOff = off;
    r.iType = p.iType;
    r.rung = p.rung;
    vecOut(r.position, p.position);
    r.mass = p.mass;
    r.fDensity = p.fDensity;
    vecOut(r.vPred, p.vPred());
    r.uPred = p.uPred();
#ifdef CORRPARTITION
    r.fDensityQ = p.fDensityQ();
#endif
#ifdef MHD
    vecOut(r.BPred, p.BPred());
#endif
}

static void unpackPreForceFill(const PreForceFill &r, GravityParticle *p)
{
    p->iType = r.iType;
    p->rung = r.rung;
    vecIn(p->position, r.position);
    p->mass = r.mass;
    p->fDensity = r.fDensity;
    vecIn(p->vPred(), r.vPred);
    p->uPred() = r.uPred;
#ifdef CORRPARTITION
    p->fDensityQ() = r.fDensityQ;
#endif
#ifdef MHD
    vecIn(p->BPred(), r.BPred);
#endif
}

static void packPressureFill(PressureFill &r, GravityParticle &p, int off)
{
    r.iBucketOff = off;
    r.iType = p.iType;
    r.rung = p.rung;
    vecOut(r.position, p.position);
    r.fBall = p.fBall;
    r.mass = p.mass;
    r.fDensity = p.fDensity;
    vecOut(r.vPred, p.vPred());
#ifdef NEED_DT
    r.dt = p.dt;
#endif
#ifdef DTADJUST
    r.dtNew = p.dtNew();
#endif
    r.vSig = p.vSig();
    r.PoverRho2 = p.PoverRho2();
    r.uPred = p.uPred();
    r.fMetals = p.fMetals();
    r.fMFracOxygen = p.fMFracOxygen();
    r.fMFracIron = p.fMFracIron();
#ifdef DIFFUSION
    r.diff = p.diff();
#endif
#ifdef SUPERBUBBLE
    r.fThermalCond = p.fThermalCond();
#endif
#ifdef HYPCOND
    r.c = p.c();
    vecOut(r.QCondPred, p.QCondPred());
#endif
#ifdef ISPH
    vecOut(r.IgrD, p.IgrD());
    vecOut(r.IgrOD, p.IgrOD());
#endif
#ifdef CORRPARTITION
    r.fDensityQ = p.fDensityQ();
    r.fDivvCGradH = p.fDivvCGradH();
    r.faceNorm = p.faceNorm();
#endif
#ifdef CORRPARTITION_AV
    r.CullenAlpha = p.CullenAlpha();
#endif
#ifdef MHD
    vecOut(r.BPred, p.BPred());
    r.BCleanPred = p.BCleanPred();
#endif
#ifdef RECONSTRUCTION
    vecOut(r.dvdxD, p.dvdxD());
    vecOut(r.dvdxOD, p.dvdxOD());
#ifdef MHD
    vecOut(r.dBdxD, p.dBdxD());
    vecOut(r.dBdxUOD, p.dBdxUOD());
    vecOut(r.dBdxLOD, p.dBdxLOD());
#endif
#endif
}

static void unpackPressureFill(const PressureFill &r, GravityParticle *p)
{
    p->iType = r.iType;
    p->rung = r.rung;
    vecIn(p->position, r.position);
    p->fBall = r.fBall;
    p->mass = r.mass;
    p->fDensity = r.fDensity;
    vecIn(p->vPred(), r.vPred);
#ifdef NEED_DT
    p->dt = r.dt;
#endif
#ifdef DTADJUST
    p->dtNew() = r.dtNew;
#endif
    p->vSig() = r.vSig;
    p->PoverRho2() = r.PoverRho2;
    p->uPred() = r.uPred;
    p->fMetals() = r.fMetals;
    p->fMFracOxygen() = r.fMFracOxygen;
    p->fMFracIron() = r.fMFracIron;
#ifdef DIFFUSION
    p->diff() = r.diff;
#endif
#ifdef SUPERBUBBLE
    p->fThermalCond() = r.fThermalCond;
#endif
#ifdef HYPCOND
    p->c() = r.c;
    vecIn(p->QCondPred(), r.QCondPred);
#endif
#ifdef ISPH
    vecIn(p->IgrD(), r.IgrD);
    vecIn(p->IgrOD(), r.IgrOD);
#endif
#ifdef CORRPARTITION
    p->fDensityQ() = r.fDensityQ;
    p->fDivvCGradH() = r.fDivvCGradH;
    p->faceNorm() = r.faceNorm;
#endif
#ifdef CORRPARTITION_AV
    p->CullenAlpha() = r.CullenAlpha;
#endif
#ifdef MHD
    vecIn(p->BPred(), r.BPred);
    p->BCleanPred() = r.BCleanPred;
#endif
#ifdef RECONSTRUCTION
    vecIn(p->dvdxD(), r.dvdxD);
    vecIn(p->dvdxOD(), r.dvdxOD);
#ifdef MHD
    vecIn(p->dBdxD(), r.dBdxD);
    vecIn(p->dBdxUOD(), r.dBdxUOD);
    vecIn(p->dBdxLOD(), r.dBdxLOD);
#endif
#endif
}

/// Bytes of one particle record of a fill of kind iRecord (SmoothRecord)
size_t fillRecordSize(int iRecord)
{
    switch(iRecord) {
    case SR_CLEAN: return sizeof(CompactSmoothFill);
    case SR_PREFORCE: return sizeof(PreForceFill);
    case SR_PRESSURE: return sizeof(PressureFill);
    default: return sizeof(ExternalSmoothParticle);
    }
}

/// Record j of a fill of kind iRecord, from p at bucket offset off
void packFill(int iRecord, char *rec, int j, GravityParticle &p, int off)
{
    switch(iRecord) {
    case SR_CLEAN:
        packCompactFill(((CompactSmoothFill *)rec)[j], p, off);
        break;
    case SR_PREFORCE:
        packPreForceFill(((PreForceFill *)rec)[j], p, off);
        break;
    case SR_PRESSURE:
        packPressureFill(((PressureFill *)rec)[j], p, off);
        break;
    default: {
        ExternalSmoothParticle *e = (ExternalSmoothParticle *)rec + j;
        *e = p.getExternalSmoothParticle();
        e->iBucketOff = off;
        }
    }
}

/// The bucket offset of record j of a fill of kind iRecord
static int fillRecordOffset(int iRecord, const char *rec, int j)
{
    switch(iRecord) {
    case SR_CLEAN: return ((const CompactSmoothFill *)rec)[j].iBucketOff;
    case SR_PREFORCE: return ((const PreForceFill *)rec)[j].iBucketOff;
    case SR_PRESSURE: return ((const PressureFill *)rec)[j].iBucketOff;
    default: return ((const ExternalSmoothParticle *)rec)[j].iBucketOff;
    }
}

/// A cached copy p (extraData set) from record j of a fill of kind iRecord
void unpackFill(int iRecord, const char *rec, int j, GravityParticle *p)
{
    switch(iRecord) {
    case SR_CLEAN:
        unpackCompactFill(((const CompactSmoothFill *)rec)[j], p);
        break;
    case SR_PREFORCE:
        unpackPreForceFill(((const PreForceFill *)rec)[j], p);
        break;
    case SR_PRESSURE:
        unpackPressureFill(((const PressureFill *)rec)[j], p);
        break;
    default:
        ((const ExternalSmoothParticle *)rec)[j].getParticle(p);
    }
}

/// Bytes of one particle record of a writeback of kind iRecord
static size_t wbRecordSize(int iRecord)
{
    switch(iRecord) {
#ifdef MHD
    case SR_CLEAN: return sizeof(CompactSmoothWriteback);
#endif
    case SR_PRESSURE: return sizeof(PressureWriteback);
#ifdef DTADJUST
    case SR_DTNEW: return sizeof(DtNewWriteback);
#endif
    default: return sizeof(ExternalSmoothParticle);
    }
}

/// Record j of a writeback of kind iRecord, from the cached copy p at
/// bucket offset off
static void packWriteback(int iRecord, char *rec, int j, GravityParticle &p,
                          int off)
{
    switch(iRecord) {
#ifdef MHD
    case SR_CLEAN: {
        CompactSmoothWriteback &r = ((CompactSmoothWriteback *)rec)[j];
        r.iBucketOff = off;
        vecOut(r.BDot, p.BDot());
        r.BCleanDot = p.BCleanDot();
        r.divB = p.divB();
        break;
        }
#endif
    case SR_PRESSURE: {
        PressureWriteback &r = ((PressureWriteback *)rec)[j];
        r.iBucketOff = off;
        vecOut(r.treeAcceleration, p.treeAcceleration);
        r.PdV = p.PdV();
        r.uDotPdV = p.uDotPdV();
        r.uDotDiff = p.uDotDiff();
        r.uDotAV = p.uDotAV();
        r.mumax = p.mumax();
#ifdef DTADJUST
        r.dtNew = p.dtNew();
#endif
#ifdef DIFFUSION
        r.fMetalsDot = p.fMetalsDot();
        r.fMFracOxygenDot = p.fMFracOxygenDot();
        r.fMFracIronDot = p.fMFracIronDot();
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
        r.fDivv_PdV = p.fDivv_PdV();
#endif
#ifdef MHD
        vecOut(r.BDot, p.BDot());
        r.divB = p.divB();
        vecOut(r.curlB, p.curlB());
        r.BCleanDot = p.BCleanDot();
#endif
        break;
        }
#ifdef DTADJUST
    case SR_DTNEW: {
        DtNewWriteback &r = ((DtNewWriteback *)rec)[j];
        r.iBucketOff = off;
        r.dtNew = p.dtNew();
        break;
        }
#endif
    default: {
        ExternalSmoothParticle *e = (ExternalSmoothParticle *)rec + j;
        *e = p.getExternalSmoothParticle();
        e->iBucketOff = off;
        }
    }
}

/// Record j of a writeback of kind iRecord (not SR_FULL) as the particle
/// the combine reads.  The fields the record does not carry are zero, as
/// initSmoothCache() left them in the cached copies.  Returns the record's
/// bucket offset.
static int unpackWriteback(int iRecord, const char *rec, int j,
                           ExternalSmoothParticle &e)
{
    memset((void *)&e, 0, sizeof(e));
    switch(iRecord) {
#ifdef MHD
    case SR_CLEAN: {
        const CompactSmoothWriteback &r = ((const CompactSmoothWriteback *)rec)[j];
        vecIn(e.BDot, r.BDot);
        e.BCleanDot = r.BCleanDot;
        e.divB = r.divB;
        return r.iBucketOff;
        }
#endif
    case SR_PRESSURE: {
        const PressureWriteback &r = ((const PressureWriteback *)rec)[j];
        vecIn(e.treeAcceleration, r.treeAcceleration);
        e.PdV = r.PdV;
        e.uDotPdV = r.uDotPdV;
        e.uDotDiff = r.uDotDiff;
        e.uDotAV = r.uDotAV;
        e.mumax = r.mumax;
#ifdef DTADJUST
        e.dtNew = r.dtNew;
#endif
#ifdef DIFFUSION
        e.fMetalsDot = r.fMetalsDot;
        e.fMFracOxygenDot = r.fMFracOxygenDot;
        e.fMFracIronDot = r.fMFracIronDot;
#endif
#if defined(CORRPARTITION) || defined(DRIFTDENSITY)
        e.fDivv_PdV = r.fDivv_PdV;
#endif
#ifdef MHD
        vecIn(e.BDot, r.BDot);
        e.divB = r.divB;
        vecIn(e.curlB, r.curlB);
        e.BCleanDot = r.BCleanDot;
#endif
        return r.iBucketOff;
        }
#ifdef DTADJUST
    case SR_DTNEW: {
        const DtNewWriteback &r = ((const DtNewWriteback *)rec)[j];
        e.dtNew = r.dtNew;
        return r.iBucketOff;
        }
#endif
    }
    CkAbort("unpackWriteback: unknown record %d\n", iRecord);
    return 0;
}

// Methods for "combiner" cache

EntryTypeSmoothParticle::EntryTypeSmoothParticle() {
}

void * EntryTypeSmoothParticle::request(CkArrayIndexMax& idx, KeyType key) {
  CkCacheRequestMsg<KeyType> *msg = new (32) CkCacheRequestMsg<KeyType>(key, CkMyPe());
  *(int*)CkPriorityPtr(msg) = -100000000;
  CkSetQueueing(msg, CK_QUEUEING_IFIFO);
  treeProxy[*idx.data()].fillRequestSmoothParticles(msg);
  return NULL;
}

void * EntryTypeSmoothParticle::unpack(CkCacheFillMsg<KeyType> *msg, int chunk, CkArrayIndexMax &from) {
    SmoothProfTimer prof(SP_UNPACK);
    // incoming data
    CacheSmoothParticle *cPartsIn = (CacheSmoothParticle*) msg->data;
    // Cached copy
    CacheSmoothParticle *cParts = new CacheSmoothParticle;
    
    cParts->begin = cPartsIn->begin;
    cParts->end = cPartsIn->end;
    cParts->key = msg->key;
    cParts->nActual = cPartsIn->nActual;
    cParts->bWriteback = cPartsIn->bWriteback;
    cParts->iWbRecord = cPartsIn->iWbRecord;
    cParts->iFillRecord = cPartsIn->iFillRecord;
    cParts->bKeep = cPartsIn->bKeep;
    cParts->iOwnerNode = cPartsIn->iOwnerNode;
    // Recorded here, not in free(): the cache frees a pass's copies when its
    // PE has finished the pass, which may be after the next phase started.
    if(cParts->bKeep)
        ((DataManager *) CkLocalNodeBranch(dataManagerID))->ghosts.addCopy(
            CkMyRank(), {msg->key, cParts->iOwnerNode, cParts});
    int nTotal = 1 + cParts->end - cParts->begin;
    const int iRecord = cPartsIn->iFillRecord;
    cParts->partCached = new GravityParticle[nTotal];
    //  There is a kludge in that we aren't accounting for different
    //  particle types in the cache storage.  It works if the
    //  following is true.
    CkAssert(sizeof(extraSPHData) > sizeof(extraStarData));
    if(iRecord == SR_FULL)
        cParts->extraSPHCached = new extraSPHData[cParts->nActual];
    else {
        // A record sets only some fields: the others start at zero, so that
        // nothing reads or writes back undefined values.
        memset((void *)cParts->partCached, 0, nTotal*sizeof(GravityParticle));
        cParts->extraSPHCached = new extraSPHData[cParts->nActual]();
        }
    const char *rec = (const char *)cPartsIn + CacheSmoothParticleHeader;
    // Expand the records to full particles in cache
    int j = 0;
    for(int i = 0; i < nTotal; i++) {
        if(j < cParts->nActual && i == fillRecordOffset(iRecord, rec, j)) {
            GravityParticle *p = &cParts->partCached[i];
            p->extraData = &cParts->extraSPHCached[j];
            unpackFill(iRecord, rec, j, p);
            CkAssert(TYPETest(p, globalSmoothParams->iType));
            globalSmoothParams->initSmoothCache(p);	// Clear cached copy
            j++;
            }
        else {
            cParts->partCached[i].iType = 0;   // Invalid type
            }
	}
    CkFreeMsg(msg);
    return (void*) cParts;
}

/// Send the message back to the original TreePiece.
void EntryTypeSmoothParticle::writeback(CkArrayIndexMax& idx, KeyType k, void *data) {
    SmoothProfTimer prof(SP_WRITEBACK);
    CacheSmoothParticle *cPart = (CacheSmoothParticle *)data;
    // Nothing was written to the cached copies; the owner expects no flush.
    if (!cPart->bWriteback)
        return;
    const int iRecord = cPart->iWbRecord;
    int total = CacheSmoothParticleHeader
        + cPart->nActual*wbRecordSize(iRecord);
    CkCacheFillMsg<KeyType> *reply = new (total, 8*sizeof(int)) CkCacheFillMsg<KeyType>(cPart->key);
    CacheSmoothParticle *rdata = (CacheSmoothParticle*)reply->data;
    rdata->begin = cPart->begin;
    rdata->end = cPart->end;
    rdata->nActual = cPart->nActual;
    rdata->iWbRecord = iRecord;
    char *rec = (char *)rdata + CacheSmoothParticleHeader;

    int j = 0;
    for (int i=0; i < 1 + cPart->end - cPart->begin; ++i) {
        if(cPart->partCached[i].iType != 0) {
            packWriteback(iRecord, rec, j, cPart->partCached[i], i);
            j++;
            }
	}
    CkAssert(j == cPart->nActual);
    *(int*)CkPriorityPtr(reply) = -10000000;
    CkSetQueueing(reply, CK_QUEUEING_IFIFO);
    treeProxy[*idx.data()].flushSmoothParticles(reply);
}

void EntryTypeSmoothParticle::free(void *data) {
    CacheSmoothParticle *cPart = (CacheSmoothParticle *)data;
    if (cPart->bKeep)  // a ghost: DataManager::ghosts deletes it
        return;
    deleteSmoothCopy(cPart);
}

void deleteSmoothCopy(CacheSmoothParticle *cPart) {
    delete[] cPart->partCached;
    delete[] cPart->extraSPHCached;
    delete cPart;
}

int EntryTypeSmoothParticle::size(void * data) {
    CacheSmoothParticle *cPart = (CacheSmoothParticle *)data;
    return sizeof(CacheSmoothParticle)
	+ (cPart->nActual - 1)*sizeof(ExternalSmoothParticle);
}

void EntryTypeSmoothParticle::callback(CkArrayID requestorID, CkArrayIndexMax &requestorIdx, KeyType key, CkCacheUserData &userData, void *data, int chunk) {
  CkArrayIndex1D idx(requestorIdx.data()[0]);
  CProxyElement_TreePiece elem(requestorID, idx);
  int reqID = (int)(userData.d0 & 0xFFFFFFFF);
  int awi = userData.d0 >> 32;
  void *source = (void *)userData.d1;
  CacheSmoothParticle *cPart = (CacheSmoothParticle *)data;

  elem.receiveParticlesFullCallback(cPart->partCached,
				cPart->end - cPart->begin + 1, chunk, reqID,
				key, awi, source);
}

// satisfy buffered requests

void TreePiece::processReqSmoothParticles() {
    for(SmPartRequestType::iterator iter = smPartRequests.begin();
	iter != smPartRequests.end();) {
	KeyType bucketKey = iter->first;
	const GenericTreeNode *bucket = lookupNode(bucketKey >> 1);
        int nBucket = 0;
        for (unsigned int i=0; i<bucket->particleCount; ++i) {
            if(TYPETest(&myParticles[i+bucket->firstParticle],
                  sSmooth->params->iType))
                nBucket++;
            }
        CkMustAssert(nBucket != 0, "Why did we ask for this bucket with no particles?");
  
        const int iRecord = sSmooth->params->iFillRecord();
        int total = CacheSmoothParticleHeader + nBucket*fillRecordSize(iRecord);

	CkVec<int> *vRec = iter->second;

	iter++;  // The current request gets deleted below, so
		 // increment first.
	CkCacheFillMsg<KeyType> *reply = new (total, 8*sizeof(int)) CkCacheFillMsg<KeyType>(bucketKey);
	CacheSmoothParticle *data = (CacheSmoothParticle*)reply->data;
	data->begin = bucket->firstParticle;
	data->end = bucket->lastParticle;
        data->nActual = nBucket;
        data->bWriteback = sSmooth->params->bScatter();
        data->iWbRecord = sSmooth->params->iWritebackRecord();
        data->iFillRecord = iRecord;
        data->bKeep = sSmooth->params->iNbrs == 1;
        data->iOwnerNode = CkMyNode();
        char *rec = (char *)data + CacheSmoothParticleHeader;
        int j = 0;
	for (unsigned int ip=0; ip<bucket->particleCount; ++ip) {
            if(TYPETest(&myParticles[ip+bucket->firstParticle],
                        sSmooth->params->iType)) {
                packFill(iRecord, rec, j, myParticles[ip+bucket->firstParticle], ip);
                j++;
                }
            }

	*(int*)CkPriorityPtr(reply) = -10000000;
	CkSetQueueing(reply, CK_QUEUEING_IFIFO);
	for(unsigned int i = 0; i < vRec->length(); ++i) {
	    if(data->bWriteback)
		nCacheAccesses++;  // a flush will come back
	    if(data->bKeep)  // the requester keeps its copy: a ghost
		dm->ghosts.addSub(CkMyRank(), {bucketKey, CkNodeOf((*vRec)[i]),
		    (int)bucket->particleCount,
		    (unsigned int)sSmooth->params->iType,
		    &myParticles[bucket->firstParticle]});
	    if(i < vRec->length() - 1) { // Copy message if there is
					 // more than one outstanding request.
		CkCacheFillMsg<KeyType> *replyCopy = (CkCacheFillMsg<KeyType> *) CkCopyMsg((void **) &reply);
		*(int*)CkPriorityPtr(replyCopy) = -10000000;
		CkSetQueueing(replyCopy, CK_QUEUEING_IFIFO);
		cacheSmoothPart[(*vRec)[i]].recvData(replyCopy);
		}
	    else
		cacheSmoothPart[(*vRec)[i]].recvData(reply);
	    }
	delete vRec;
	smPartRequests.erase(bucketKey);
	}
    }

void TreePiece::fillRequestSmoothParticles(CkCacheRequestMsg<KeyType> *msg) {
    SmoothProfTimer prof(SP_FILL);
    // buffer request if we are not ready for it.
    if(sSmooth == NULL) {
	CkVec<int> *vReq = smPartRequests[msg->key];
	if(vReq == NULL) {
	    vReq = new CkVec<int>();
	    smPartRequests[msg->key] = vReq;
	    }
	vReq->push_back(msg->replyTo);
	delete msg;
	return;
	}

  CkAssert(msg->replyTo != CkMyPe());
  
  // the key used in the cache is shifted to the left of 1, this makes
  // a clear distinction between nodes and particles
  const GenericTreeNode *bucket = lookupNode(msg->key >> 1);
  
  int nBucket = 0;
  for (unsigned int i=0; i<bucket->particleCount; ++i) {
      if(TYPETest(&myParticles[i+bucket->firstParticle],
                  sSmooth->params->iType))
          nBucket++;
  }
  CkMustAssert(nBucket != 0, "Why did we ask for this bucket with no particles?");
  
  const int iRecord = sSmooth->params->iFillRecord();
  int total = CacheSmoothParticleHeader + nBucket*fillRecordSize(iRecord);
  CkCacheFillMsg<KeyType> *reply = new (total, 8*sizeof(int)) CkCacheFillMsg<KeyType>(msg->key);
  CacheSmoothParticle *data = (CacheSmoothParticle*)reply->data;
  data->begin = bucket->firstParticle;
  data->end = bucket->lastParticle;
  data->nActual = nBucket;
  data->bWriteback = sSmooth->params->bScatter();
  data->iWbRecord = sSmooth->params->iWritebackRecord();
  data->iFillRecord = iRecord;
  data->bKeep = sSmooth->params->iNbrs == 1;
  data->iOwnerNode = CkMyNode();
  char *rec = (char *)data + CacheSmoothParticleHeader;

  int j = 0;
  for (unsigned int i=0; i<bucket->particleCount; ++i) {
      if(TYPETest(&myParticles[i+bucket->firstParticle],
                  sSmooth->params->iType)) {
          packFill(iRecord, rec, j, myParticles[i+bucket->firstParticle], i);
          j++;
          }
  }
  
  if(data->bWriteback)
      nCacheAccesses++;  // a flush will come back
  if(data->bKeep)  // the requester keeps its copy: a ghost
      dm->ghosts.addSub(CkMyRank(), {msg->key, CkNodeOf(msg->replyTo),
          (int)bucket->particleCount, (unsigned int)sSmooth->params->iType,
          &myParticles[bucket->firstParticle]});

  *(int*)CkPriorityPtr(reply) = -10000000;
  CkSetQueueing(reply, CK_QUEUEING_IFIFO);
  cacheSmoothPart[msg->replyTo].recvData(reply);
  
  delete msg;
}

/// Combine cached copies with the originals on the treepiece.
/// This function also decrements the count of outstanding cache
/// accesses and does a check to see if the smooth walk is finished.
void TreePiece::flushSmoothParticles(CkCacheFillMsg<KeyType> *msg) {
  SmoothProfTimer prof(SP_FLUSH);

  CacheSmoothParticle *data = (CacheSmoothParticle*)msg->data;
  SmoothCompute *sc = sSmooth;
  
  CkAssert(sc != NULL);
  CkAssert(nCacheAccesses > 0);
  
  int j = 0;
  if(data->iWbRecord != SR_FULL) {
      const char *rec = (const char *)data + CacheSmoothParticleHeader;
      for(; j < data->nActual; j++) {
          ExternalSmoothParticle e;   // the combine reads only these fields
          const int i = data->begin
              + unpackWriteback(data->iWbRecord, rec, j, e);
          if(sc->params->iType & (TYPE_DARK|TYPE_GAS|TYPE_STAR))
              CkAssert(TYPETest(&myParticles[i], sc->params->iType));
          sc->params->combSmoothCache(&myParticles[i], &e);
          }
      }
  for(int i = data->begin; j < data->nActual && i <= data->end; i++) {
      while(data->partExt[j].iBucketOff > i - data->begin)
          i++;
      // Only do the type check if we are smoothing over a "base"
      // type.  Other types (e.g. DELETED) can change over the smaooth
      // operation.
      if(sc->params->iType & (TYPE_DARK|TYPE_GAS|TYPE_STAR))
          CkAssert(TYPETest(&myParticles[i], sc->params->iType));
      sc->params->combSmoothCache(&myParticles[i], &data->partExt[j]);
      j++;
  }
  
  nCacheAccesses--;
  delete msg;

  if(sSmoothState->bWalkDonePending)
      finishSmoothWalk();
}

// Node Cache methods

EntryTypeGravityNode::EntryTypeGravityNode() {
  BinaryTreeNode node;
  // save the virtual function table pointer; the unpack methods below
  // write it into every node received from another process.
  // Note that this is compiler dependent.
  memcpy((void *)&vptr, (void *)&node, sizeof(void*));
}

void * EntryTypeGravityNode::request(CkArrayIndexMax& idx, KeyType key) {
  CkCacheRequestMsg<KeyType> *msg = new (32) CkCacheRequestMsg<KeyType>(key, CkMyPe());
  *(int*)CkPriorityPtr(msg) = -110000000;
  CkSetQueueing(msg, CK_QUEUEING_IFIFO);

	// If replication set to off, or active nr is below threshold, request directly from the owning TreePiece.
	if (_nTPReplicas == 0 || !tpReplicaProxy.ckLocalBranch()->bActive) {
		treeProxy[*idx.data()].fillRequestNode(msg);
		return NULL;
	}

	// Round-robin requests with a different starting offset on each PE.
	static thread_local unsigned int ctr = CkMyPe();
	int hash_pe = replicaPe(*idx.data(), (ctr++) % _nTPReplicas);
	tpReplicaProxy[hash_pe].fillRequestNodeFromReplica(msg);

	return NULL;
}

void * EntryTypeGravityNode::unpack(CkCacheFillMsg<KeyType> *msg, int chunk, CkArrayIndexMax &from) {
  // recreate the entire tree inside this message
  Tree::BinaryTreeNode *node = (Tree::BinaryTreeNode *) (((char*)msg->data) + PAD_reply);
  node->unpackNodes();
#if CHANGA_SMPCACHE
  // Retype the nodes of this message; linking them into the process-shared
  // tree (parent, cut children, publication) is CkTreeCacheManager's job,
  // and it frees the message once per line, so no per-node references.
  unpackSingle(msg, node, chunk, from, true);
#else
  // recursively add all the nodes in this message to the cache
  // and link the leaves of this message to nodes in the cache (if present)
  unpackSingle(msg, node, chunk, from, true);
  
  // link node to its parent if present in the cache
  KeyType ckey(node->getParentKey());
  Tree::BinaryTreeNode *parent = (Tree::BinaryTreeNode *) cacheNode.ckLocalBranch()->requestDataNoFetch(ckey, chunk);
  if (parent != NULL) {
    node->parent = parent;
    parent->setChildren(parent->whichChild(node->getKey()), node);
  }
#endif

  return (void *) node;
}

void EntryTypeGravityNode::unpackSingle(CkCacheFillMsg<KeyType> *msg, Tree::BinaryTreeNode *node, int chunk, CkArrayIndexMax &from, bool isRoot) {

  // Store pointer to message in front of node storage so it can be
  // freed when we are done.  See free() method below.

  *(CkCacheFillMsg<KeyType> **) (((char*)node)-PAD_reply) = msg;

  // Restore the virtual function table pointer: the nodes arrive as raw
  // bytes from another process, and where processes map the executable
  // at different addresses (position-independent executables under
  // address-space randomization, e.g. macOS) the sender's pointer is not
  // valid here. Harmless where the addresses agree.

  memcpy(node, &vptr, sizeof(void*));

#if !CHANGA_SMPCACHE
  if (!isRoot) CmiReference(UsrToEnv(msg));
#endif
  for (int i=0; i < 2; ++i) {
    if (node->children[i] != NULL) {
      unpackSingle(msg, node->children[i], chunk, from, false);
#if !CHANGA_SMPCACHE
    } else {
      KeyType ckey = node->getChildKey(i);
      Tree::BinaryTreeNode *child = (Tree::BinaryTreeNode *) cacheNode.ckLocalBranch()->requestDataNoFetch(ckey, chunk);
      if (child != NULL) {
        child->parent = node;
        node->setChildren(node->whichChild(child->getKey()), child);
      }
#endif
    }
  }
  switch (node->getType()) {
  case Tree::Bucket:
  case Tree::NonLocalBucket:
    node->setType(Tree::CachedBucket);
    break;
  case Tree::Empty:
    node->setType(Tree::CachedEmpty);
    break;
  case Tree::Invalid:
    break;
  default:
    node->setType(Tree::Cached);
  }
#if CHANGA_SMPCACHE
}

Tree::BinaryTreeNode *GravityNodeTraits::root() {
  return (Tree::BinaryTreeNode *) dMProxy.ckLocalBranch()->getRoot();
}
#else
  KeyType ckey(node->getKey());
  if (!isRoot) cacheNode.ckLocalBranch()->recvData(ckey, from, (EntryTypeGravityNode*)this, chunk, (void*)node);
}
#endif

void EntryTypeGravityNode::writeback(CkArrayIndexMax& idx, KeyType k, void *data) { }

void EntryTypeGravityNode::free(void *data) {
    // msg pointer is stored in front of the node data.
  CkFreeMsg(*(void **)(((char*)data)-PAD_reply));
}

int EntryTypeGravityNode::size(void * data) {
  return sizeof(Tree::BinaryTreeNode);
}

void EntryTypeGravityNode::callback(CkArrayID requestorID, CkArrayIndexMax &requestorIdx, KeyType key, CkCacheUserData &userData, void *data, int chunk) {
  CkArrayIndex1D idx(requestorIdx.data()[0]);
  CProxyElement_TreePiece elem(requestorID, idx);
  int reqID = (int)(userData.d0 & 0xFFFFFFFF);
  int awi = userData.d0 >> 32;
  void *source = (void *)userData.d1;
  elem.receiveNodeCallback((Tree::GenericTreeNode*)data, chunk, reqID, awi, source);
}


void TreePiece::fillRequestNode(CkCacheRequestMsg<KeyType> *msg) {
  const Tree::GenericTreeNode* node = lookupNode(msg->key);
  //GenericTreeNode tmp;
  if(node != NULL) {
    if(_cache) {
#if 1 || defined CACHE_BUFFER_MSGS
      int count = ((Tree::BinaryTreeNode*)node)->countDepth(_cacheLineDepth);
      // Extra bytes are allocated to store the msg pointer at the
      // beginning of the buffer.  See the free() and the
      // unpackSingle() method above.
      CkAssert(sizeof(msg) <= PAD_reply);  // be sure there is enough rooom
      //CkCacheFillMsg<KeyType> *reply = new (count * (sizeof(Tree::BinaryTreeNode)+PAD_reply), 8*sizeof(int)) CkCacheFillMsg<KeyType>(msg->key);
      CkCacheFillMsg<KeyType> *reply = new (count * ALIGN_DEFAULT(sizeof(Tree::BinaryTreeNode)+PAD_reply), 8*sizeof(int)) CkCacheFillMsg<KeyType>(msg->key);
      ((Tree::BinaryTreeNode*)node)->packNodes((Tree::BinaryTreeNode*)(reply->data+PAD_reply), _cacheLineDepth, PAD_reply);
#else
      PUP::sizer p1;
      node->pup(p1, msg->depth);
      FillNodeMsg *reply = new (p1.size(), 0) FillNodeMsg(thisIndex);

      /// @TODO: check that at destination of "remoteIndex" are correct
      PUP::toMem p2((void*)reply->nodes);
      node->pup(p2, msg->depth);
      //int count = node->copyTo(reply->nodes, msg->depth);
#endif
      *(int*)CkPriorityPtr(reply) = -10000000;
      CkSetQueueing(reply, CK_QUEUEING_IFIFO);
      cacheNode[msg->replyTo].recvData(reply);
    } else {
      CkAbort("Non cached version not anymore supported, feel free to fix it!");
      //copySFCTreeNode(tmp,node);
      //streamingProxy[retIndex].receiveNode(tmp,msg->reqID);
    }
    delete msg;
  }
  else {	// Handle NULL nodes
      CkMustAssert(sendFillReqNodeWhenNull(msg), "Ok, before it handled this, but why do we have a null pointer in the tree?!?");
  }
}
