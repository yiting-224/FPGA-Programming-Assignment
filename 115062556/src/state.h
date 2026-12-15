// Incremental partition state: total link cost, FPGA loads and I/O usage.
#pragma once

#include <cstdint>
#include <vector>

#include "hypergraph.h"

class PartState {
public:
    PartState(const Hypergraph& H, const Topology& T);

    // Sets the assignment (entries may be -1 for "not placed yet") and
    // recomputes everything from scratch.
    void init(const std::vector<int>& part);

    // Moves node v to FPGA b (v may be unplaced) and updates all bookkeeping.
    void move(int v, int b);

    // delta[b] = change of the total link cost if v moved to b (delta[part[v]] = 0).
    void evalDeltas(int v, long long* __restrict delta);

    // True if moving v to b keeps capacities, and does not push any FPGA's
    // I/O usage above its limit (an FPGA already above the limit may not grow).
    bool feasible(int v, int b);

    // Only the I/O part of feasible().
    bool ioFeasible(int v, int b);

    // Like feasible() but returns the change of total overflow
    // (capacity overflow + I/O overflow) the move would cause.
    long long overflowChange(int v, int b);

    // True if some hyperedge of v has pins on more than one FPGA. Moving a
    // node that is not on the boundary can never lower the cost.
    bool isBoundary(int v) const;

    // Total capacity + I/O overflow over all FPGAs (0 for a legal state).
    long long overflow() const;

    // Number of (hyperedge, FPGA) pairs that use a missing link.
    long long missingLinks() const;

    const Hypergraph& H;
    const Topology& T;
    int K;

    std::vector<int> part;
    std::vector<int> load1, load2;
    std::vector<long long> io;
    long long total = 0;

private:
    void recomputeEdge(int e);
    void edgeIO(int e, int sign);
    void ioDelta(int v, int b);  // fills dio_/touched_
    void clearDelta();
    void touch(int f) {
        if (!mark_[f]) { mark_[f] = 1; touched_.push_back(f); }
    }

    // Sparse sink counts: FPGAs holding at least one sink of edge e are
    // occ_[occPtr_[e] .. occPtr_[e] + occN_[e]) with counts in occCnt_.
    int occFind(int e, int f) const {
        const int base = occPtr_[e];
        for (int i = base, end = base + occN_[e]; i < end; ++i)
            if (occ_[i] == f) return i;
        return -1;
    }
    int countOf(int e, int f) const {
        int i = occFind(e, f);
        return i < 0 ? 0 : occCnt_[i];
    }
    // Adds one sink of e on f; returns true if f was not occupied before.
    bool occInc(int e, int f) {
        int i = occFind(e, f);
        if (i >= 0) { ++occCnt_[i]; return false; }
        i = occPtr_[e] + occN_[e]++;
        occ_[i] = f;
        occCnt_[i] = 1;
        return true;
    }
    // Removes one sink of e from f; returns true if f is now empty.
    bool occDec(int e, int f) {
        int i = occFind(e, f);
        if (--occCnt_[i] > 0) return false;
        int last = occPtr_[e] + --occN_[e];
        occ_[i] = occ_[last];
        occCnt_[i] = occCnt_[last];
        return true;
    }

    std::vector<int> occPtr_, occ_, occCnt_, occN_;
    std::vector<int> rcnt_;         // |R(e)|: FPGAs != source FPGA holding sinks
    std::vector<long long> ecost_;  // current cost of edge e

    std::vector<long long> dio_;
    std::vector<int> touched_;
    std::vector<char> mark_;
    std::vector<long long> acc_;
    std::vector<int> accTouched_;
    std::vector<long long> corr_;  // evalDeltas: per-target corrections
    std::vector<int> corrTouched_;
    std::vector<uint32_t> c32_;    // link costs as 32-bit values (if they all fit)
    bool c32ok_ = false;
};
