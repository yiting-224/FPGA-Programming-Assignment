// Core data structures: circuit hypergraph and multi-FPGA topology.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

// Cost used for a pair of FPGAs that has no direct link. A placement that
// needs such a pair is illegal, so the search treats it as a huge penalty.
static const long long kNoLink = 1000000000LL;

// Directed hypergraph: every hyperedge has one source node and >= 1 sinks.
// Sinks are deduplicated and never contain the source node.
struct Hypergraph {
    int n = 0;                 // number of nodes
    int m = 0;                 // number of hyperedges
    std::vector<int> w1, w2;   // per node: amount of type-1 / type-2 resource

    std::vector<int> ew;       // hyperedge weight
    std::vector<int> esrc;     // hyperedge source node
    std::vector<int> eptr;     // CSR offsets into esink (size m + 1)
    std::vector<int> esink;    // sink nodes

    std::vector<int> sptr, sedges;  // per node: hyperedges it drives
    std::vector<int> kptr, kedges;  // per node: hyperedges it is a sink of

    int numSinks(int e) const { return eptr[e + 1] - eptr[e]; }
    int numPins(int e) const { return numSinks(e) + 1; }

    // Builds sptr/sedges/kptr/kedges from the edge arrays.
    void buildIncidence();
};

struct Topology {
    int K = 0;
    std::vector<long long> ioLimit;
    std::vector<int> cap1, cap2;
    std::vector<long long> C;  // K*K link cost; 0 on the diagonal, kNoLink if unlinked

    long long cost(int a, int b) const { return C[(size_t)a * K + b]; }
    const long long* row(int a) const { return &C[(size_t)a * K]; }
};
