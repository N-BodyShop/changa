#ifndef NODE_SHUFFLE_H
#define NODE_SHUFFLE_H
/// @file NodeShuffle.h
/// Bin record of the node-aggregated domain decomposition particle
/// exchange (bNodeShuffle).  Kept separate because the generated
/// ParallelGravity.decl.h names it in entry method signatures and is
/// included from DataManager.h before ParallelGravity.h defines the
/// message and holder classes.
#include <limits.h>
#include "pup.h"

/// @brief Largest data buffer (bytes) one node-to-node transfer
/// carries, unless a single bin is larger.
///
/// The particles one process sends to another are split, between bins,
/// into as many transfers as this needs.  Buffer sizes are ints here
/// and in Charm++'s zero-copy post API, so it must stay below 2 GiB.
/// Build with a small value to exercise the splitting in small tests.
#ifndef NODE_SHUFFLE_MAX_BYTES
#define NODE_SHUFFLE_MAX_BYTES (1 << 30)
#endif

/// @brief One destination TreePiece's share of a NodeShuffleBuf.
///
/// Offsets index the arrays of the NodeShuffleBuf that carries the
/// bin.  On the sending side, srcFirst is the index of the first
/// particle of the bin in the source TreePiece's myParticles.
struct ShuffleBin {
    int destPiece;      ///< destination TreePiece
    int destNode;       ///< node (process) of destPiece
    int iBuf;           ///< source-side: index of the holder in DataManager::outShuffleBufs
    int iBin;           ///< index of this record in the holder's bin table
    int srcFirst;       ///< source-side: first particle in myParticles
    int srcLoad;        ///< source-side: first entry in myShuffleLoads/Parts
    int srcIndex;       ///< source piece slot in an intra-process holder (NodeShuffleBuf::selfSources)
    int iPart, nPart;   ///< range in particles[]
    int iGas, nGas;     ///< range in pGas[]
    int iStar, nStar;   ///< range in pStar[]
    int iLoad, nLoads;  ///< range in loads[] and parts_per_phase[]
};
PUPbytes(ShuffleBin);

#endif
