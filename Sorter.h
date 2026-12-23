/** \file Sorter.h
 This class manages a parallel sort of particles using a DataManager to hold
 suggested splitter keys.
 \author Graeme Lufkin (gwl@u.washington.edu)
*/

#ifndef SORTER_H
#define SORTER_H

#include <list>
#include <vector>
#include <set>
#include <numeric>

#include "ParallelGravity.h"

/**
  \brief Class to hold the Oct decomposition tree
*/
struct OctDecompNode {
  static int maxNumChildren;
  static int lgMaxNumChildren;

  OctDecompNode() : children(NULL), nchildren(0), nparticles(0), nweight(0)
  {
  }

  NodeKey key;
  
  OctDecompNode *children;
  int nchildren;

  int64_t nparticles;
  /// work weight of the particles (bWorkDD)
  int64_t nweight;

  void makeSubTree(int refineLevel, CkVec<OctDecompNode*> *active);
  int64_t buildCounts();
  void deleteBeneath();
  void combine(int thresh, vector<NodeKey> &finalKeys, vector<uint64_t> &counts);
  /// Number of domains combine(thresh) makes below this node
  int64_t countDomains(int64_t thresh) const {
    if(nparticles < thresh || nchildren == 0) return 1;
    int64_t n = 0;
    for(int i = 0; i < nchildren; i++) n += children[i].countDomains(thresh);
    return n;
  }
  /// Domain of a work-weighted decomposition (Sorter::isWorkDomain())
  bool isWorkDomain(int64_t minSplit, int64_t maxCount, int64_t maxWeight) const {
    return nparticles < minSplit
        || (nparticles < maxCount && nweight < maxWeight);
  }
  /// Whether splitting this node would make a domain of fewer than
  /// minPiece particles (and more than none)
  bool hasSmallChild(int64_t minPiece) const {
    for(int i = 0; i < nchildren; i++)
      if(children[i].nparticles > 0 && children[i].nparticles < minPiece)
        return true;
    return false;
  }
  void combineWork(int64_t minSplit, int64_t maxCount, int64_t maxWeight,
                   vector<NodeKey> &finalKeys, vector<uint64_t> &counts,
                   vector<int64_t> &weights);
  void getLeafNodes(CkVec<OctDecompNode*> *activeNodes);
};

/**
   \brief Domain decomposition of particles via a parallel sort
*/
/** Domain decomposition is handled differently depending on the type
 of decomposition requested.  SFC (either Morton ordering or
 Peano-Hibert) or Oct (where domains are complete nodes within the
 tree) is described first.
 
 In the SFC and Oct case, the Sorter controls a parallel sorting of particles
 based on their keys.  The goal is to split the particles up into n
 pieces of roughly equal sizes.
 
 The Sorter generates a list of possible splitter keys, and broadcasts this
 list to the TreePieces. The TreePieces evaluate the list, determining
 how many particles they have between each splitter key.  These
 bin counts are then reduced back to the Sorter::collectEvaluations,
 which uses the information to create a new list.  When the
 last iteration of splitter keys is deemed satisfactory, counts for
 the final keys are evaluated, and the keys and counts are broadcast
 to DataManager::acceptFinalKeys(), which coordinates the
 shuffling of the particles to the correct owners.
 */
class Sorter : public CBase_Sorter {

        double decompTime;
	/// The total number of keys we're sorting.
	int64_t numKeys;
	/// The number of chares to sort into.
	int numChares;
	/// The indexes of the chares that are responsible for each segment of data.
	std::vector<int> chareIDs;
	/// Oct decomposition: the TreePiece of each domain of this decomposition
	std::vector<int> octChareIDs;
	/// Splitters and TreePieces of the domains of the last oct decomposition
	std::vector<SFC::Key> octPrevSplitters;
	std::vector<int> octPrevPieces;
	/// A list of chare elements to which nothing is assigned
	std::vector<int> availableChares;
	// Total size of the keys allocated (allows a margin to increase)
	//int keysSize;

	/// The percent tolerance to sort keys within.
	double tolerance;
	/// The number of particles on either side of a splitter that corresponds to the requested tolerance.
	int closeEnough;
	/// The number of iterations completed.
	int numIterations;
	/// A flag telling if we're done yet.
	bool sorted;

	std::vector<NodeKey> nodeKeys;
	/// The histogram of counts for the last round of splitter keys.
	std::vector<uint64_t> binCounts;
	std::vector<unsigned int> binCountsGas;
	std::vector<unsigned int> binCountsStar;
	/// The number of bins in the histogram.
	int numCounts;
	/// The keys I've decided on that divide the objects evenly (within the tolerance).
	std::vector<SFC::Key> keyBoundaries;
        std::vector<uint64_t> accumulatedBinCounts;
	/// The keys I'm sending out to be evaluated.
	std::vector<SFC::Key> splitters;

        CkBitVector binsToSplit;
	/// The list of object number splits not yet met.
	int64_t *goals;
        int numGoalsPending;
	
	/// The DataManager I broadcast candidate keys to.
	CProxy_DataManager dm;
	/// The callback for when the sort is complete.
	CkCallback sortingCallback;

	/// Variables to decide when to split or join a TreePiece in the Oct decomposition
	int joinThreshold, splitThreshold;
	/// Work-weighted Oct decomposition (bWorkDD).  A domain is a node
	/// with fewer than workMinSplit particles, or with fewer than
	/// workMaxCount particles and either less work than workJoin or a
	/// split that would leave a domain of fewer than workMinSplit/2
	/// particles (but some).  workJoin is workFactor times the share of
	/// joinThreshold particles of the total work (workMaxCount =
	/// 2*joinThreshold), or with dWorkDDCap workFactor*dWorkDDCap times
	/// the work per PE (workMaxCount = joinThreshold, the count rule);
	/// workFactor grows when there are too many domains.
	bool octWeighted;
	int nOctDD;
	double workFactor;
	int64_t workJoin, workMinSplit, workMaxCount;
	/// Top rung of the big step being decomposed
	int ddMaxRung;
	std::vector<int64_t> binWeights;
	/// Specify what is the level of refinement of nodes sent out
	/// for histogramming in Oct decomposition.
	int refineLevel;

        // root of the full tree of node keys for decomposition
        OctDecompNode *root;
        // node keys for the initial bins
        OctDecompNode *decompRoots;
        int numDecompRoots;
        CkVec<OctDecompNode*> *activeNodes;
        CkVec<OctDecompNode*> *tmpActiveNodes;
	
  ///Variables added for ORB decomposition
  typedef struct DivData{
    OrientedBox<float> boundingBox;
    double curLow;
    double curHigh;
    double curDivision;
    char curDim;
  } ORBData;

  /// Contains the split information for the domain decomposition.
  /// Splits are inserted into the list as the decomposition tree is
  /// built down from the top.
  std::list<ORBData> orbData;

	
        /// The weights for all the keys returned by the weightBalance routine
        CkVec<int> zeros;
        /// The list of nodes opened by the last invocation of weightBalance
        CkVec<NodeKey> nodesOpened;

	void adjustSplitters();
	void assignOctDomains();
	bool refineOctSplitting(int n, int64_t *count, int64_t *weight);
	
public:
	
	Sorter() {
          root = NULL;
          decompRoots = NULL;
          numDecompRoots = 0;
	  joinThreshold = 0;
	  octWeighted = false;
	  nOctDD = 0;
	  workFactor = 1.0;
	  workJoin = workMinSplit = workMaxCount = 0;
	  ddMaxRung = MAXRUNG;

          activeNodes = new CkVec<OctDecompNode*>;
          tmpActiveNodes = new CkVec<OctDecompNode*>;

          chareIDs.resize(numTreePieces, 1);
          chareIDs[0] = 0;
          partial_sum(chareIDs.begin(), chareIDs.end(), chareIDs.begin());
	};
	Sorter(CkMigrateMessage* m) : CBase_Sorter(m) {
          root = NULL;
          decompRoots = NULL;
          numDecompRoots = 0;
	  joinThreshold = 0;
	  octWeighted = false;
	  nOctDD = 0;
	  workFactor = 1.0;
	  workJoin = workMinSplit = workMaxCount = 0;
	  ddMaxRung = MAXRUNG;

          chareIDs.resize(numTreePieces, 1);
          chareIDs[0] = 0;
          partial_sum(chareIDs.begin(), chareIDs.end(), chareIDs.begin());
	};

	/** Sort the particles in an array of TreePieces using a histogram-probing method.
	 The the Sorter sends splitters to the TreePieces for them to evaluate.
	 The evaluation results in a histogram back to the Sorter,
	 which uses the information to generate new guesses for the splitter keys.
	 When all the splitter keys have been found (within the percent tolerance per chare)
	 the TreePieces move the data around to the proper sorted location.  The boundary
	 keys are shared between adjacent TreePieces, as these will be needed in the
	 tree building phase.
	 The callback will receive a CkReductionMsg containing no data.
	 */
	void startSorting(const CkGroupID& dataManagerID, const double toler, const CkCallback& cb, bool decompose, int maxRung);
	void convertNodesToSplitters();
	SFC::Key * convertNodesToSplittersRefine(int num, NodeKey* keys);
	//void convertNodesToSplittersNoZeros(int num, NodeKey* nodeKeys, CkVec<int> &zero);
        /// @brief Collect the counts of particles in each domain
	void collectEvaluations(CkReductionMsg* m);
	void collectEvaluationsSFC(CkReductionMsg* m);
	void collectEvaluationsOct(CkReductionMsg* m);

  //ORB Decomposition
  void doORBDecomposition(CkReductionMsg* m);
  void finishPhase(CkReductionMsg *m);
  void collectORBCounts(CkReductionMsg* m);
  void readytoSendORB(CkReductionMsg* m);
  //void sendBoundingBoxes(CkReductionMsg* m);
};

#endif //SORTER_H
