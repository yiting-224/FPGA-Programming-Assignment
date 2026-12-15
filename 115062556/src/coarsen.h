// Multilevel coarsening by heavy-connection clustering.
#pragma once

#include <vector>

#include "hypergraph.h"
#include "util.h"

struct CoarsenParams {
    int maxW1 = 1;          // max type-1 resource inside one cluster
    int maxW2 = 1;          // max type-2 resource inside one cluster
    int maxPins = 128;      // hyperedges with more pins are ignored for rating
};

// Clusters the nodes of `fine` and builds the contracted hypergraph.
// If `groups` is non-null, only nodes with the same groups[] value are
// clustered together (used to keep an existing partition during V-cycles).
// map[v] = coarse node of fine node v.
void coarsen(const Hypergraph& fine, const std::vector<int>* groups, const CoarsenParams& prm,
             Rng& rng, Hypergraph& coarse, std::vector<int>& map);
