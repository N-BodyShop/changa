#include <charm++.h>
#include "MultistepLB_SFC.h"
#include <algorithm>
#include "ParallelGravity.h"
#include "Vector3D.h"
#include "formatted_string.h"
#include "MultistepLB_SFC_place.h"
#include <queue>

CkpvExtern(int, _lb_obj_index);
using namespace std;

#if CHARM_VERSION > 61002
static void lbinit()
{
    LBRegisterBalancer<MultistepLB_SFC>("MultistepLB_SFC",
      "Works best with multistepped runs; uses SFC distribution");
}
#else
CreateLBFunc_Def(MultistepLB_SFC,
                 "Works best with multistepped runs; uses SFC distribution");
#endif

void MultistepLB_SFC::init() {
    lbname = "MultistepLB_SFC";
    if (CkpvAccess(_lb_obj_index) == -1)
        CkpvAccess(_lb_obj_index) = LBRegisterObjUserData(sizeof(TaggedVector3D));
    phaseSeen.assign(PHASE_FEEDBACK + 1, false);
}


MultistepLB_SFC::MultistepLB_SFC(const CkLBOptions &opt): CBase_MultistepLB_SFC(opt)
{
    init();
    if (CkMyPe() == 0){
        CkPrintf("[%d] MultistepLB_SFC created\n",CkMyPe());
    }
}

bool MultistepLB_SFC::QueryBalanceNow(int step){
    if(CkMyPe() == 0) CkPrintf("LB_SFC: Step %d\n", step);
    return true;
}

/// @brief Implement load balancing: store loads and determine active
/// processors and objects, sort by SFC, then divide up among processors.
/// @param stats The Load Balancer statistics object.
void MultistepLB_SFC::work(BaseLB::LDStats* stats)
{
#if CMK_LBDB_ON
    // find active objects - mark the inactive ones as non-migratable
    const auto num_objs = stats->objData.size();

    if(_lb_args.debug() >= 2 && step() > 0) {
        // Write out "particle file" of measured load balance information
        auto achFileName = make_formatted_string("lb_a.%d.sim", step()-1);
        write_LB_particles(stats, achFileName.c_str(), true);
    }

    int numActiveObjects = 0;
    int numInactiveObjects = 0;
    int minActiveProc = INT_MAX;
    int maxActiveProc = 0;
    int phase = 0;   // the phase (rung) of every object is the same
    std::vector<int> nOnProc(stats->nprocs(), 0);   // pieces with particles

    for(int i = 0; i < num_objs; i++){
        stats->to_proc[i] = stats->from_proc[i];
    }

    for(int i = 0; i < num_objs; i++){
        if (!stats->objData[i].migratable) continue;

        LDObjData &odata = stats->objData[i];
        TaggedVector3D* udata = (TaggedVector3D *)odata.getUserData(CkpvAccess(_lb_obj_index));

        if(udata->myNumParticles == 0){ // ignore pieces with no particles
            stats->objData[i].migratable = 0;
            stats->n_migrateobjs--;
            continue;
        }
        phase = udata->activeRung;
        nOnProc[stats->from_proc[i]]++;
        if(udata->numActiveParticles == 0){
            numInactiveObjects++;
        }
        else{
            numActiveObjects++;
            if(minActiveProc > stats->from_proc[i])
                minActiveProc = stats->from_proc[i];
            if(maxActiveProc < stats->from_proc[i])
                maxActiveProc = stats->from_proc[i];
        }
    }
    CkPrintf("numActiveObjects: %d, numInactiveObjects: %d\n", numActiveObjects,
             numInactiveObjects);
    CkPrintf("active PROC range: %d to %d\n", minActiveProc, maxActiveProc);
    const bool bMeasured = phase < PHASE_FEEDBACK && phaseSeen[phase];
    phaseSeen[phase] = true;
    bCap = SFCPlace::capPieces(dLBActiveCap, numActiveObjects,
                               numInactiveObjects, bMeasured);
    bActiveOnly = false;
    if(numActiveObjects < 0.1*numInactiveObjects) {
        bActiveOnly = true;
        // only a small number of active objects, only migrate them, and
        // the inactive ones of PEs above the cap (releasePiles)
        const long nCap = SFCPlace::capCount(dLBActiveCap,
            numActiveObjects + numInactiveObjects, stats->nprocs());
        for(int i = 0; i < stats->objData.size(); i++){
            if (!stats->objData[i].migratable) continue;

            LDObjData &odata = stats->objData[i];
            TaggedVector3D* udata =
              (TaggedVector3D *)odata.getUserData(CkpvAccess(_lb_obj_index));
            if(udata->numActiveParticles == 0
               && !(bCap && nOnProc[stats->from_proc[i]] > nCap)) {
                stats->objData[i].migratable = 0;
                stats->n_migrateobjs--;
            }
        }
    }
    else {
        CkPrintf("Migrating all: numActiveObjects: %d, numInactiveObjects: %d\n",
                 numActiveObjects, numInactiveObjects);
    }

    // let the strategy take over on this modified instrumented data and processor information
    work2(stats);
#endif //CMK_LDB_ON
}


/// @brief SFC load balance.
void MultistepLB_SFC::work2(BaseLB::LDStats *stats){
    const int numobjs = stats->objData.size();
    const int nmig = stats->n_migrateobjs;

    // the migratable pieces, in the form the placement takes
    std::vector<SFCPlace::Piece> tp_array;
    tp_array.resize(nmig);

    if (_lb_args.debug()>=2) {
        CkPrintf("[work2] ready tp_array data structure\n");
    }

    int numProcessed = 0;

    double dBgLoad = 0.0;
    for(int i = 0; i < stats->nprocs(); i++){
        dBgLoad += stats->procs[i].bg_walltime;
    }
    dBgLoad /= numobjs;

    dTotalLoad = 0.0;
    for(int i = 0; i < numobjs; i++){
        if(!stats->objData[i].migratable) continue;

        float load;
        LDObjData &odata = stats->objData[i];
        TaggedVector3D* udata = (TaggedVector3D *)odata.getUserData(CkpvAccess(_lb_obj_index));
        if(step() == 0){ // no load information, balance by particle numbers
            load = udata->myNumParticles;
        }
        else{
            // give each piece a portion of the background load
            load = stats->objData[i].wallTime + dBgLoad;
        }

        SFCPlace::Piece &o = tp_array[numProcessed];
        o.id = i;
        o.tp = udata->tp;
        o.from = stats->from_proc[i];
        o.active = udata->numActiveParticles > 0;
        o.centroid = udata->vec;
        o.load = load;
        numProcessed++;
        dTotalLoad += load;
    }

    if(verbosity > 0)
        CkPrintf("Avg active load %g; Avg bg load %g\n", dTotalLoad/numobjs,
                 dBgLoad);

    CkAssert(numProcessed==nmig);

    SFCPlace::PELayout layout;
    layout.nPE = stats->nprocs();
    layout.nNodes = CkNumNodes();
    for(int p = 0; p < layout.nPE; p++) {
        layout.nodeOf.push_back(CkNodeOf(p));
        layout.rankOf.push_back(CkRankOf(p));
        layout.physOf.push_back(CmiPhysicalNodeID(p));
        layout.avail.push_back(stats->procs[p].available);
    }
    CkPrintf("[LB_SFC] sorting\n");
    SFCPlace::sortAlongCurve(tp_array);
    // The pieces that do not move stay where they are, so their load is
    // put on their PE first.
    std::vector<double> peLoad(layout.nPE, 0.0);
    std::vector<int> nStay(layout.nPE, 0);
    for(int i = 0; i < numobjs; i++) {
        if(stats->objData[i].migratable) continue;
        TaggedVector3D *u = (TaggedVector3D *)stats->objData[i].getUserData(CkpvAccess(_lb_obj_index));
        if(u->myNumParticles == 0) continue;
        peLoad[stats->from_proc[i]] += stats->objData[i].wallTime + dBgLoad;
        nStay[stats->from_proc[i]]++;
    }
    if(bActiveOnly)
        SFCPlace::activePlace(tp_array, peLoad, layout);
    else
        SFCPlace::twoClassPartition(tp_array, layout, 1, SFCPlace::SerialFor(),
                                    bCap ? dLBActiveCap : 0.0);
    const SFCPlace::MoveStats mst
        = SFCPlace::keepUnlessWorthMoving(tp_array, peLoad, dLBMoveCost);
    CkPrintf("LB stats: moves per PE max out %d in %d; maxLoad now %f new %f%s\n",
             mst.maxOut, mst.maxIn, mst.maxNow, mst.maxNew,
             mst.bKept ? " (gain below the cost of the moves: kept)" : "");
    if(bCap) {
        const SFCPlace::ReleaseStats rst
            = SFCPlace::releasePiles(tp_array, nStay, layout, dLBActiveCap);
        if(rst.nReleased > 0)
            CkPrintf("LB stats: released %ld pieces from PEs above the cap, %ld to another process, %ld to another physical node\n",
                     rst.nReleased, rst.nOffProc, rst.nOffHost);
    }
    for(const SFCPlace::Piece &o : tp_array)
        stats->to_proc[o.id] = o.to;

    // refine(stats, numobjs);
    Orb_PrintLBStats(stats, numobjs);

    if(_lb_args.debug() >= 2) {
        // Write out "particle file" of load balance information
        auto achFileName = make_formatted_string("lb.%d.sim", step());
        write_LB_particles(stats, achFileName.c_str(), false);
    }
}

void MultistepLB_SFC::pup(PUP::er &p){
    CBase_MultistepLB_SFC::pup(p);
}

#include "MultistepLB_SFC.def.h"
