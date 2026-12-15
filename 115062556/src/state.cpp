#include "state.h"

#include <algorithm>

PartState::PartState(const Hypergraph& h, const Topology& t) : H(h), T(t), K(t.K) {
    dio_.assign(K, 0);
    mark_.assign(K, 0);
    acc_.assign(K, 0);
    accTouched_.reserve(K);
    corr_.assign(K, 0);
    corrTouched_.reserve(K);
    c32ok_ = true;
    for (long long c : T.C)
        if (c < 0 || c > 0xFFFFFFFFLL) c32ok_ = false;
    if (c32ok_) c32_.assign(T.C.begin(), T.C.end());
    touched_.reserve(K);
    occPtr_.assign(H.m + 1, 0);
    for (int e = 0; e < H.m; ++e) occPtr_[e + 1] = occPtr_[e] + std::min(H.numSinks(e), K);
    occ_.assign(occPtr_[H.m], 0);
    occCnt_.assign(occPtr_[H.m], 0);
    occN_.assign(H.m, 0);
}

void PartState::init(const std::vector<int>& p) {
    part = p;
    rcnt_.assign(H.m, 0);
    ecost_.assign(H.m, 0);
    load1.assign(K, 0);
    load2.assign(K, 0);
    io.assign(K, 0);
    total = 0;
    for (int v = 0; v < H.n; ++v) {
        if (part[v] < 0) continue;
        load1[part[v]] += H.w1[v];
        load2[part[v]] += H.w2[v];
    }
    for (int e = 0; e < H.m; ++e) {
        occN_[e] = 0;
        for (int i = H.eptr[e]; i < H.eptr[e + 1]; ++i) {
            int f = part[H.esink[i]];
            if (f >= 0) occInc(e, f);
        }
        recomputeEdge(e);
        edgeIO(e, +1);
        total += ecost_[e];
    }
}

void PartState::recomputeEdge(int e) {
    int s = part[H.esrc[e]];
    int rc = 0;
    long long cost = 0;
    if (s >= 0) {
        const int* o = &occ_[occPtr_[e]];
        const long long* row = T.row(s);
        for (int i = 0, n = occN_[e]; i < n; ++i) {
            if (o[i] != s) {
                ++rc;
                cost += row[o[i]];
            }
        }
    }
    rcnt_[e] = rc;
    ecost_[e] = cost * H.ew[e];
}

void PartState::edgeIO(int e, int sign) {
    int s = part[H.esrc[e]];
    if (s < 0 || rcnt_[e] == 0) return;
    long long w = (long long)sign * H.ew[e];
    io[s] += w;
    const int* o = &occ_[occPtr_[e]];
    for (int i = 0, n = occN_[e]; i < n; ++i)
        if (o[i] != s) io[o[i]] += w;
}

void PartState::move(int v, int b) {
    int a = part[v];
    if (a == b) return;
    if (a >= 0) {
        load1[a] -= H.w1[v];
        load2[a] -= H.w2[v];
    }
    load1[b] += H.w1[v];
    load2[b] += H.w2[v];

    // Hyperedges where v is a sink: only the FPGAs a and b can change.
    for (int i = H.kptr[v]; i < H.kptr[v + 1]; ++i) {
        int e = H.kedges[i];
        int s = part[H.esrc[e]];
        long long w = H.ew[e];
        if (a >= 0) {
            bool emptied = occDec(e, a);
            if (s >= 0 && a != s && emptied) {
                rcnt_[e]--;
                long long d = w * T.cost(s, a);
                ecost_[e] -= d;
                total -= d;
                io[a] -= w;
                if (rcnt_[e] == 0) io[s] -= w;
            }
        }
        bool opened = occInc(e, b);
        if (s >= 0 && b != s && opened) {
            if (rcnt_[e] == 0) io[s] += w;
            rcnt_[e]++;
            long long d = w * T.cost(s, b);
            ecost_[e] += d;
            total += d;
            io[b] += w;
        }
    }

    // Hyperedges driven by v: the source FPGA changes, recompute them.
    for (int i = H.sptr[v]; i < H.sptr[v + 1]; ++i) {
        int e = H.sedges[i];
        edgeIO(e, -1);
        total -= ecost_[e];
    }
    part[v] = b;
    for (int i = H.sptr[v]; i < H.sptr[v + 1]; ++i) {
        int e = H.sedges[i];
        recomputeEdge(e);
        edgeIO(e, +1);
        total += ecost_[e];
    }
}

void PartState::evalDeltas(int v, long long* __restrict delta) {
    // Every term has the form x * C[f][b] (C is symmetric), so contributions
    // are summed per FPGA f in acc_ and expanded over all targets b once.
    // Corrections that only concern single targets are collected in corr_.
    const int a = part[v];
    long long constant = 0;
    auto accumulate = [&](int f, long long w) {
        if (acc_[f] == 0) accTouched_.push_back(f);
        acc_[f] += w;
    };

    // v is a sink: joining FPGA b costs C[s][b] unless b already holds a sink
    // (C[s][s] = 0). Leaving a costs nothing extra but may save C[s][a].
    for (int i = H.kptr[v]; i < H.kptr[v + 1]; ++i) {
        const int e = H.kedges[i];
        const int s = part[H.esrc[e]];
        if (s < 0) continue;
        const long long w = H.ew[e];
        const long long* row = T.row(s);
        accumulate(s, w);
        const int base = occPtr_[e];
        const int* o = &occ_[base];
        const int* cnt = &occCnt_[base];
        for (int j = 0, n = occN_[e]; j < n; ++j) {
            const int f = o[j];
            if (f == s) continue;  // C[s][s] = 0
            const long long c = w * row[f];
            if (f == a && cnt[j] == 1) constant -= c;
            if (corr_[f] == 0) corrTouched_.push_back(f);
            corr_[f] += c;
        }
    }

    // v is the source: the edge then costs w * sum over sink FPGAs f of C[b][f].
    for (int i = H.sptr[v]; i < H.sptr[v + 1]; ++i) {
        const int e = H.sedges[i];
        const long long w = H.ew[e];
        constant -= ecost_[e];
        const int* o = &occ_[occPtr_[e]];
        for (int j = 0, n = occN_[e]; j < n; ++j) accumulate(o[j], w);
    }

    std::fill(delta, delta + K, constant);
    for (int f : accTouched_) {
        const long long x = acc_[f];
        acc_[f] = 0;
        if (c32ok_ && x <= 0xFFFFFFFFLL) {
            const uint64_t xu = (uint64_t)x;
            const uint32_t* __restrict row = &c32_[(size_t)f * K];
            for (int b = 0; b < K; ++b) delta[b] += (long long)(xu * row[b]);
        } else {
            const long long* row = T.row(f);
            for (int b = 0; b < K; ++b) delta[b] += x * row[b];
        }
    }
    accTouched_.clear();
    for (int f : corrTouched_) {
        delta[f] -= corr_[f];
        corr_[f] = 0;
    }
    corrTouched_.clear();
    if (a >= 0) delta[a] = 0;
}

void PartState::ioDelta(int v, int b) {
    int a = part[v];
    for (int i = H.kptr[v]; i < H.kptr[v + 1]; ++i) {
        int e = H.kedges[i];
        int s = part[H.esrc[e]];
        if (s < 0) continue;
        long long w = H.ew[e];
        int rc = rcnt_[e];
        if (a >= 0 && a != s && countOf(e, a) == 1) {
            touch(a); dio_[a] -= w;
            --rc;
            if (rc == 0) { touch(s); dio_[s] -= w; }
        }
        if (b != s && countOf(e, b) == 0) {
            if (rc == 0) { touch(s); dio_[s] += w; }
            ++rc;
            touch(b); dio_[b] += w;
        }
    }
    for (int i = H.sptr[v]; i < H.sptr[v + 1]; ++i) {
        int e = H.sedges[i];
        const int* o = &occ_[occPtr_[e]];
        long long w = H.ew[e];
        int newR = 0;
        for (int j = 0, n = occN_[e]; j < n; ++j) {
            const int f = o[j];
            bool inOld = (a >= 0 && f != a);
            bool inNew = (f != b);
            if (inOld == inNew) { if (inNew) ++newR; continue; }
            touch(f);
            if (inOld) dio_[f] -= w;
            if (inNew) { dio_[f] += w; ++newR; }
        }
        if (a >= 0 && rcnt_[e] > 0) { touch(a); dio_[a] -= w; }
        if (newR > 0) { touch(b); dio_[b] += w; }
    }
}

void PartState::clearDelta() {
    for (int f : touched_) {
        dio_[f] = 0;
        mark_[f] = 0;
    }
    touched_.clear();
}

bool PartState::feasible(int v, int b) {
    if (load1[b] + H.w1[v] > T.cap1[b] || load2[b] + H.w2[v] > T.cap2[b]) return false;
    return ioFeasible(v, b);
}

bool PartState::ioFeasible(int v, int b) {
    ioDelta(v, b);
    bool ok = true;
    for (int f : touched_)
        if (dio_[f] > 0 && io[f] + dio_[f] > T.ioLimit[f]) { ok = false; break; }
    clearDelta();
    return ok;
}

long long PartState::overflowChange(int v, int b) {
    int a = part[v];
    auto capOver = [&](int f, int d1, int d2) -> long long {
        return std::max(0, load1[f] + d1 - T.cap1[f]) + std::max(0, load2[f] + d2 - T.cap2[f]);
    };
    long long d = 0;
    d += capOver(b, H.w1[v], H.w2[v]) - capOver(b, 0, 0);
    if (a >= 0) d += capOver(a, -H.w1[v], -H.w2[v]) - capOver(a, 0, 0);
    ioDelta(v, b);
    for (int f : touched_) {
        long long before = std::max(0LL, io[f] - T.ioLimit[f]);
        long long after = std::max(0LL, io[f] + dio_[f] - T.ioLimit[f]);
        d += after - before;
    }
    clearDelta();
    return d;
}

bool PartState::isBoundary(int v) const {
    const int a = part[v];
    auto cut = [&](int e) {
        const int n = occN_[e];
        return n > 1 || (n == 1 && occ_[occPtr_[e]] != part[H.esrc[e]]) || part[H.esrc[e]] != a;
    };
    for (int i = H.sptr[v]; i < H.sptr[v + 1]; ++i)
        if (cut(H.sedges[i])) return true;
    for (int i = H.kptr[v]; i < H.kptr[v + 1]; ++i)
        if (cut(H.kedges[i])) return true;
    return false;
}

long long PartState::overflow() const {
    long long o = 0;
    for (int f = 0; f < K; ++f) {
        o += std::max(0, load1[f] - T.cap1[f]) + std::max(0, load2[f] - T.cap2[f]);
        o += std::max(0LL, io[f] - T.ioLimit[f]);
    }
    return o;
}

long long PartState::missingLinks() const {
    long long bad = 0;
    for (int e = 0; e < H.m; ++e) {
        int s = part[H.esrc[e]];
        if (s < 0) continue;
        for (int i = occPtr_[e], end = occPtr_[e] + occN_[e]; i < end; ++i)
            if (occ_[i] != s && T.cost(s, occ_[i]) >= kNoLink) ++bad;
    }
    return bad;
}
