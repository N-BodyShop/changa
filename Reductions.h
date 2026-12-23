/** @file Reductions.h
 */

#include "Reductions.decl.h"
 
extern CkReduction::reducerType growOrientedBox_float;
extern CkReduction::reducerType growOrientedBox_double;

extern CkReduction::reducerType minmax_int;
extern CkReduction::reducerType minmax_long;
extern CkReduction::reducerType minmax_float;
extern CkReduction::reducerType minmax_double;
extern CkReduction::reducerType max_count;
extern CkReduction::reducerType callbackReduction;
extern CkReduction::reducerType boxReduction;
extern CkReduction::reducerType dfImageReduction;
extern CkReduction::reducerType soonestCollReduction;
extern CkReduction::reducerType findCollReduction;
/// The static divB cleaning's statistics: the first DIVB_STATS_NMAX entries by
/// max, the rest by sum, in one reduction
extern CkReduction::reducerType divBStatsReduction;
#ifndef DIVB_STATS_NMAX
#define DIVB_STATS_NMAX 3
#endif
#ifdef PUSH_GRAVITY
extern CkReduction::reducerType pushGravityReduction;
#endif
