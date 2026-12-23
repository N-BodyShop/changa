#ifndef _MULTISTEPLB_SFC_H_
#define _MULTISTEPLB_SFC_H_

#include "MultistepLB_SFC.decl.h"
#include "Vector3D.h"
#include "cosmoType.h"
#include "SFC.h"
#include "CentralLB.h"

void Orb_PrintLBStats(BaseLB::LDStats *stats, int numobjs);
void write_LB_particles(BaseLB::LDStats* stats, const char *achFileName, bool bFrom);

/// @brief Multistep load balancer using Space Filling Curve
///
/// This balancer recognizes different "phases" (called rungs in other
/// parts of the code), and uses loads based on measurements of the
/// previous calculation at the same phase.  For large phases, (i.e.,
/// when many particles are active, the TreePieces are divided among
/// the processors using a Space Filling Curve based on the centroids
/// of the TreePieces.
///

class MultistepLB_SFC : public CBase_MultistepLB_SFC {
private:
    void init();
    bool QueryBalanceNow(int step);

    /// total computational cost to be balanced
    double dTotalLoad;
    /// Only the pieces with active particles migrate in this call
    bool bActiveOnly;
    /// The pieces per PE are capped in this call (SFCPlace::capPieces)
    bool bCap;
    /// phases (rungs) balanced before: their loads are measured
    std::vector<bool> phaseSeen;

public:
    MultistepLB_SFC(const CkLBOptions &);
    MultistepLB_SFC(CkMigrateMessage *m) : CBase_MultistepLB_SFC(m) {
        init();
    }

    void work(BaseLB::LDStats* stats);
    void work2(BaseLB::LDStats* stats);
    void pup(PUP::er &p);
};


#endif /* _MultistepLB_notopo */
