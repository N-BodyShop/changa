#ifndef INTRA_NODE_LB_MANAGER_H
#define INTRA_NODE_LB_MANAGER_H

#include <vector>

using std::vector;

/// @brief Manage intranode work for ckLoop intra node work sharing.
class IntraNodeLBManager : public CBase_IntraNodeLBManager {

 public:
  IntraNodeLBManager(int dummy, CkGroupID gid);

  IntraNodeLBManager(CkMigrateMessage *m);

  void pup(PUP::er &p);
 
  void registerTP();
  void finishedTPWork();
  void smoothPieceBegin();
  void smoothPieceDone();
  void sweepBegin(int iGen);
  void sweepDone();

  vector<int> getOtherIdlePes();
  static bool myPeIdle();

 private:
  int total_tps_;
  int tps_done_;
  int num_loc_mgr_;
  CkGroupID *loc_mgr_;
};
#endif
