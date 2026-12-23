#include "ParallelGravity.h"

#include "IntraNodeLBManager.h"

CpvDeclare(int, tpGravDone);
/// Pieces of this PE that still have local buckets to walk in the current
/// smooth pass.
CpvDeclare(int, nSmoothBusy);
/// Pieces of this PE that have not finished the current particle sweep
/// (drift, gas pressure), and the generation of that sweep.
CpvDeclare(int, nSweepLeft);
CpvDeclare(int, iSweepGen);

IntraNodeLBManager::IntraNodeLBManager(CkMigrateMessage *m) :
  CBase_IntraNodeLBManager(m) {
  total_tps_ = 0;
  tps_done_ = 0;
  CpvInitialize(int, tpGravDone );
  CpvAccess(tpGravDone) = 1;
  CpvInitialize(int, nSmoothBusy);
  CpvAccess(nSmoothBusy) = 0;
  CpvInitialize(int, nSweepLeft);
  CpvAccess(nSweepLeft) = 0;
  CpvInitialize(int, iSweepGen);
  CpvAccess(iSweepGen) = 0;
}

IntraNodeLBManager::IntraNodeLBManager(int dummy, CkGroupID gid) : 
    total_tps_(0), tps_done_(0), num_loc_mgr_(1) {
  loc_mgr_ = new CkGroupID[1];
  loc_mgr_[0] = gid;
  CpvInitialize(int, tpGravDone );
  CpvAccess(tpGravDone) = 1;
  CpvInitialize(int, nSmoothBusy);
  CpvAccess(nSmoothBusy) = 0;
  CpvInitialize(int, nSweepLeft);
  CpvAccess(nSweepLeft) = 0;
  CpvInitialize(int, iSweepGen);
  CpvAccess(iSweepGen) = 0;
}


void IntraNodeLBManager::registerTP() {
  if (total_tps_ > 0) {
    return;
  }

  tps_done_ = 0;
  CkCacheArrayCounter local_chares;
  for (int i = 0; i < num_loc_mgr_; ++i) {
    CkLocMgr *mgr = (CkLocMgr *)CkLocalBranch(loc_mgr_[i]);
    mgr->iterate(local_chares);
  }
  total_tps_ = local_chares.count;
  CpvAccess(tpGravDone) = 0;
}

void IntraNodeLBManager::finishedTPWork() {
  tps_done_++;

  // All the work for the TPs in this PE is done so reset the counters for the
  // next iteration
  if (tps_done_ == total_tps_) {
    total_tps_ = 0;
    tps_done_ = 0;
    CpvAccess(tpGravDone) = 1;
  }
}

void IntraNodeLBManager::smoothPieceBegin() {
  CpvAccess(nSmoothBusy)++;
}

void IntraNodeLBManager::smoothPieceDone() {
  CpvAccess(nSmoothBusy)--;
}

/// A piece starts sweep iGen (each piece counts its sweeps, so all pieces
/// give the same iGen for the same broadcast): the first piece of the PE
/// to start it sets the number of pieces that have it to do.
void IntraNodeLBManager::sweepBegin(int iGen) {
  if (iGen > CpvAccess(iSweepGen)) {
    CpvAccess(iSweepGen) = iGen;
    CkCacheArrayCounter local_chares;
    for (int i = 0; i < num_loc_mgr_; ++i) {
      CkLocMgr *mgr = (CkLocMgr *)CkLocalBranch(loc_mgr_[i]);
      mgr->iterate(local_chares);
    }
    CpvAccess(nSweepLeft) = local_chares.count;
  }
}

void IntraNodeLBManager::sweepDone() {
  if (CpvAccess(nSweepLeft) > 0)
    CpvAccess(nSweepLeft)--;
}

/// The other PEs of the node that have no work of their own: their pieces
/// have finished the gravity walk, have no local buckets left in the
/// current smooth pass and have finished the current particle sweep.
vector<int> IntraNodeLBManager::getOtherIdlePes() {
  vector<int> idlepes;
  int nsize = CkNodeSize(CkMyNode());
  for (int i = 0; i < nsize; i++) {
    if (CpvAccessOther(tpGravDone, i) == 1 &&
        CpvAccessOther(nSmoothBusy, i) == 0 &&
        CpvAccessOther(nSweepLeft, i) == 0 &&
        (CkNodeFirst(CkMyNode()) + i)!=CkMyPe()) {
      idlepes.push_back(CkNodeFirst(CkMyNode()) + i);
    }
  }

  return idlepes;
}

/// This PE has no work of its own (the test of getOtherIdlePes()).
bool IntraNodeLBManager::myPeIdle() {
  return CpvAccess(tpGravDone) == 1 && CpvAccess(nSmoothBusy) == 0
    && CpvAccess(nSweepLeft) == 0;
}

void IntraNodeLBManager::pup(PUP::er &p) {
  CBase_IntraNodeLBManager::pup(p);
  p | num_loc_mgr_;
  if (p.isUnpacking()) {
    loc_mgr_ = new CkGroupID[num_loc_mgr_];
  }
  PUParray(p, loc_mgr_, num_loc_mgr_);
}
