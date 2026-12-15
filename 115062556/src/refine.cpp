#include "refine.h"

#include <algorithm>
#include <cmath>
#include <deque>
#include <numeric>
#include <utility>

namespace {

// Hyperedges with more pins than this do not wake up their pins after a move
// (too expensive, and one node rarely matters for them).
const int kWakeMaxPins = 64;

double fullness(const PartState& S, int f) {
    double a = S.T.cap1[f] > 0 ? (double)S.load1[f] / S.T.cap1[f] : 1.0;
    double b = S.T.cap2[f] > 0 ? (double)S.load2[f] / S.T.cap2[f] : 1.0;
    return a + b;
}

// Calls fn(u) for every node sharing a (small) hyperedge with v.
template <class Fn>
void forNeighbors(const Hypergraph& H, int v, Fn fn) {
    for (int i = H.sptr[v]; i < H.sptr[v + 1]; ++i) {
        int e = H.sedges[i];
        if (H.numPins(e) > kWakeMaxPins) continue;
        for (int j = H.eptr[e]; j < H.eptr[e + 1]; ++j) fn(H.esink[j]);
    }
    for (int i = H.kptr[v]; i < H.kptr[v + 1]; ++i) {
        int e = H.kedges[i];
        if (H.numPins(e) > kWakeMaxPins) continue;
        fn(H.esrc[e]);
        for (int j = H.eptr[e]; j < H.eptr[e + 1]; ++j)
            if (H.esink[j] != v) fn(H.esink[j]);
    }
}

}  // namespace

void greedyPlace(PartState& S, Rng& rng) {
    const Hypergraph& H = S.H;
    const int n = H.n, K = S.K;

    // BFS order over the hypergraph so connected nodes are placed one after
    // another and end up together. Each hyperedge is expanded only once.
    std::vector<int> order;
    order.reserve(n);
    std::vector<char> seen(n, 0), edgeDone(H.m, 0);
    std::vector<int> starts(n);
    std::iota(starts.begin(), starts.end(), 0);
    std::shuffle(starts.begin(), starts.end(), rng);
    std::vector<int> queue;
    auto expand = [&](int e) {
        if (edgeDone[e]) return;
        edgeDone[e] = 1;
        auto visit = [&](int u) {
            if (!seen[u]) { seen[u] = 1; queue.push_back(u); }
        };
        visit(H.esrc[e]);
        for (int j = H.eptr[e]; j < H.eptr[e + 1]; ++j) visit(H.esink[j]);
    };
    for (int st : starts) {
        if (seen[st]) continue;
        seen[st] = 1;
        queue.assign(1, st);
        for (size_t qi = 0; qi < queue.size(); ++qi) {
            int v = queue[qi];
            order.push_back(v);
            for (int i = H.sptr[v]; i < H.sptr[v + 1]; ++i) expand(H.sedges[i]);
            for (int i = H.kptr[v]; i < H.kptr[v + 1]; ++i) expand(H.kedges[i]);
        }
    }

    std::vector<long long> delta(K);
    for (int v : order) {
        S.evalDeltas(v, delta.data());
        int best = -1;
        long long bestD = 0;
        double bestFull = 0;
        // 1st choice: legal target with the lowest cost, ties to the fullest
        // FPGA so that regions are filled one by one.
        for (int b = 0; b < K; ++b) {
            if (!S.feasible(v, b)) continue;
            double fl = fullness(S, b);
            if (best < 0 || delta[b] < bestD || (delta[b] == bestD && fl > bestFull)) {
                best = b;
                bestD = delta[b];
                bestFull = fl;
            }
        }
        // Fallback: least overflow, then lowest cost. repairOverflow() fixes it later.
        if (best < 0) {
            long long bestO = 0;
            for (int b = 0; b < K; ++b) {
                long long o = S.overflowChange(v, b);
                if (best < 0 || o < bestO || (o == bestO && delta[b] < bestD)) {
                    best = b;
                    bestO = o;
                    bestD = delta[b];
                }
            }
        }
        S.move(v, best);
    }
}

bool repairOverflow(PartState& S, Rng& rng, const Deadline& dl) {
    const Hypergraph& H = S.H;
    const int K = S.K;
    std::vector<long long> delta(K);
    std::vector<int> order(H.n);
    std::iota(order.begin(), order.end(), 0);

    long long tried = 0;
    for (int round = 0; round < 50 && S.overflow() > 0; ++round) {
        if (dl.passed()) break;
        std::shuffle(order.begin(), order.end(), rng);
        bool progress = false;
        for (int v : order) {
            int a = S.part[v];
            bool hot = S.load1[a] > S.T.cap1[a] || S.load2[a] > S.T.cap2[a] || S.io[a] > S.T.ioLimit[a];
            if (!hot) continue;
            if ((++tried & 15) == 0 && dl.passed()) return S.overflow() == 0;
            S.evalDeltas(v, delta.data());
            int best = -1;
            long long bestO = 0, bestD = 0;
            for (int b = 0; b < K; ++b) {
                if (b == a) continue;
                long long o = S.overflowChange(v, b);
                if (o >= 0) continue;
                if (best < 0 || o < bestO || (o == bestO && delta[b] < bestD)) {
                    best = b;
                    bestO = o;
                    bestD = delta[b];
                }
            }
            if (best >= 0) {
                S.move(v, best);
                progress = true;
                if (S.overflow() == 0) return true;
            }
        }
        if (!progress) break;
    }
    return S.overflow() == 0;
}

void anneal(PartState& S, Rng& rng, const Deadline& dl, double sweeps, double tempScale, bool keepBest,
            const std::vector<int>* focus, bool softIO, double maxSeconds) {
    const Deadline clock(0.0);  // only used to measure the time taken
    const Hypergraph& H = S.H;
    const Topology& T = S.T;
    const int n = focus ? (int)focus->size() : H.n, K = S.K;
    if (n < 1 || H.n < 2 || K < 2) return;
    auto pick = [&]() { int i = rng.below(n); return focus ? (*focus)[i] : i; };
    std::vector<long long> delta(K);

    // Temperature scale from the typical cost of the cheapest uphill move.
    std::vector<long long> ups;
    for (int i = 0; i < std::min(n, 400); ++i) {
        int v = pick();
        S.evalDeltas(v, delta.data());
        long long m = -1;
        for (int b = 0; b < K; ++b)
            if (b != S.part[v] && delta[b] > 0 && delta[b] < kNoLink && (m < 0 || delta[b] < m)) m = delta[b];
        if (m > 0) ups.push_back(m);
    }
    if (ups.empty()) return;
    std::nth_element(ups.begin(), ups.begin() + ups.size() / 2, ups.end());
    const double base = (double)ups[ups.size() / 2];
    const double t0 = std::max(1.0, tempScale * base / 1.2);  // ~30% acceptance at scale 1
    const double t1 = std::max(0.05, t0 * 1e-3);

    // Capacity is a soft constraint with a penalty per unit of overflow that
    // grows from cheap to prohibitive. This lets groups of nodes migrate
    // through temporarily over-full FPGAs. I/O limits stay hard.
    double avgW = 0;
    for (int v = 0; v < H.n; ++v) avgW += H.w1[v] + H.w2[v];
    avgW = std::max(1.0, avgW / H.n);
    const double lam0 = 0.2 * base / avgW;
    double lam1 = 100.0 * base + 1.0;
    if (focus) {
        // Repair mode: in the end overflow must cost more than any (soft)
        // link, or violations would be traded for overflow.
        long long maxC = 1;
        for (long long c : T.C)
            if (c < kNoLink) maxC = std::max(maxC, c);
        lam1 = std::max(lam1, 4.0 * (double)maxC);
    }

    const long long steps = std::max<long long>(n, (long long)(sweeps * n));
    const int stages = 100;
    long long perStage = std::max<long long>(1, steps / stages);
    const double alpha = std::pow(t1 / t0, 1.0 / (stages - 1));
    const double beta = std::pow(lam1 / lam0, 1.0 / (stages - 1));

    auto capOver = [&](int f, int d1, int d2) -> long long {
        return std::max(0, S.load1[f] + d1 - T.cap1[f]) + std::max(0, S.load2[f] + d2 - T.cap2[f]);
    };
    auto capChange = [&](int v, int b) -> long long {
        int a = S.part[v];
        return capOver(b, H.w1[v], H.w2[v]) - capOver(b, 0, 0) + capOver(a, -H.w1[v], -H.w2[v]) - capOver(a, 0, 0);
    };
    // Penalised overflow change of a move: capacity only, or capacity and I/O.
    auto penalty = [&](int v, int b) -> long long { return softIO ? S.overflowChange(v, b) : capChange(v, b); };
    auto capTotal = [&]() {
        long long o = 0;
        for (int f = 0; f < K; ++f) o += capOver(f, 0, 0);
        return o;
    };

    std::vector<int> bestPart;
    long long bestCost = -1;
    if (S.overflow() == 0) {
        bestPart = S.part;
        bestCost = S.total;
    }
    double temp = t0, lam = lam0;
    std::vector<double> score(K);
    for (int st = 0; st < stages; ++st, temp *= alpha, lam *= beta) {
        if (dl.passed()) break;
        for (long long it = 0; it < perStage; ++it) {
            if ((it & 63) == 63 && dl.passed()) break;
            int v = pick();
            int a = S.part[v];
            S.evalDeltas(v, delta.data());
            int b = -1;
            if (rng.unit() < 0.1) {
                b = rng.below(K);
                if (b == a || delta[b] >= kNoLink) continue;
            } else if (softIO) {
                double bs = 0;
                for (int f = 0; f < K; ++f) {
                    if (f == a || delta[f] >= kNoLink) continue;
                    double sc = (double)delta[f] + lam * penalty(v, f);
                    if (b < 0 || sc < bs) { b = f; bs = sc; }
                }
                if (b < 0) continue;
            } else {
                // Capacity penalty of the target only: the part for leaving
                // FPGA a is the same for every target. The penalty is never
                // negative, so if the cheapest target (first on ties) has room,
                // it is also the best scored one.
                const int w1 = H.w1[v], w2 = H.w2[v];
                auto targetPen = [&](int f) {
                    const int o1 = S.load1[f] - T.cap1[f], o2 = S.load2[f] - T.cap2[f];
                    return std::max(0, o1 + w1) - std::max(0, o1) + std::max(0, o2 + w2) - std::max(0, o2);
                };
                long long md = kNoLink;
                for (int f = 0; f < K; ++f)
                    if (f != a && delta[f] < md) { md = delta[f]; b = f; }
                if (b < 0) continue;
                if (targetPen(b) != 0) {
                    b = -1;
                    double bs = 0;
                    for (int f = 0; f < K; ++f) {
                        if (f == a || delta[f] >= kNoLink) continue;
                        const int pen = targetPen(f);
                        double sc = (double)delta[f] + (pen ? lam * pen : 0.0);
                        if (b < 0 || sc < bs) { b = f; bs = sc; }
                    }
                    if (b < 0) continue;
                }
            }
            double d = (double)delta[b] + lam * penalty(v, b);
            if (d > 0 && rng.unit() >= std::exp(-d / temp)) continue;
            if (!softIO && !S.ioFeasible(v, b)) continue;
            S.move(v, b);
        }
        if (st == 0 && maxSeconds > 0.0) {
            const double projected = clock.elapsed() * stages;
            if (projected > maxSeconds)
                perStage = std::max<long long>(1, (long long)((double)perStage * maxSeconds / projected));
        }
        if (capTotal() == 0 && S.overflow() == 0 && (bestCost < 0 || S.total < bestCost || !keepBest)) {
            bestCost = S.total;
            bestPart = S.part;
        }
    }
    // keepBest: return the best legal state seen; otherwise the last legal one
    // (used as a perturbation, which may be worse than the start).
    if (S.overflow() > 0 || (keepBest && bestCost >= 0 && S.total > bestCost)) {
        if (bestCost >= 0) {
            S.init(bestPart);
        } else if (maxSeconds > 0.0) {
            const Deadline rdl(std::min(dl.remaining(), std::max(1.0, maxSeconds)));
            repairOverflow(S, rng, rdl);
        } else {
            repairOverflow(S, rng, dl);
        }
    }
}

std::vector<int> linkViolationNodes(const Hypergraph& H, const Topology& T, const std::vector<int>& part,
                                    int maxNodes) {
    std::vector<char> mark(H.n, 0);
    std::vector<int> core;
    auto add = [&](int v) {
        if (!mark[v]) { mark[v] = 1; core.push_back(v); }
    };
    for (int e = 0; e < H.m; ++e) {
        const int s = part[H.esrc[e]];
        if (s < 0) continue;
        for (int i = H.eptr[e]; i < H.eptr[e + 1]; ++i) {
            const int f = part[H.esink[i]];
            if (f >= 0 && f != s && T.cost(s, f) >= kNoLink) {
                add(H.esrc[e]);
                add(H.esink[i]);
            }
        }
    }
    if ((int)core.size() > maxNodes) core.resize(maxNodes);
    std::vector<int> all = core;
    for (int v : core) {
        if ((int)all.size() >= maxNodes) break;
        forNeighbors(H, v, [&](int u) {
            if (!mark[u] && (int)all.size() < maxNodes) { mark[u] = 1; all.push_back(u); }
        });
    }
    return all;
}

long long refineGreedy(PartState& S, Rng& rng, const Deadline& dl) {
    const Hypergraph& H = S.H;
    const int n = H.n, K = S.K;
    // Only nodes on a cut hyperedge can improve by moving; others are woken
    // up later if a neighbour moves.
    std::vector<int> order;
    order.reserve(n);
    for (int v = 0; v < n; ++v)
        if (S.isBoundary(v)) order.push_back(v);
    std::shuffle(order.begin(), order.end(), rng);
    std::deque<int> q(order.begin(), order.end());
    std::vector<char> inq(n, 0);
    for (int v : order) inq[v] = 1;
    std::vector<long long> delta(K);
    std::vector<std::pair<long long, int>> cand;
    cand.reserve(K);

    long long moves = 0, iter = 0;
    while (!q.empty()) {
        if ((++iter & 63) == 0 && dl.passed()) break;
        int v = q.front();
        q.pop_front();
        inq[v] = 0;
        int a = S.part[v];
        S.evalDeltas(v, delta.data());
        cand.clear();
        for (int b = 0; b < K; ++b)
            if (b != a && delta[b] < 0) cand.emplace_back(delta[b], b);
        if (cand.empty()) continue;
        std::sort(cand.begin(), cand.end());
        for (auto& c : cand) {
            if (!S.feasible(v, c.second)) continue;
            S.move(v, c.second);
            ++moves;
            forNeighbors(H, v, [&](int u) {
                if (!inq[u]) { inq[u] = 1; q.push_back(u); }
            });
            if (!inq[v]) { inq[v] = 1; q.push_back(v); }
            break;
        }
    }
    return moves;
}

bool relabelBlocks(PartState& S, Rng& rng, const Deadline& dl, bool annealPerm) {
    const Hypergraph& H = S.H;
    const Topology& T = S.T;
    const int K = S.K;
    if (K < 2) return false;

    // Moving whole blocks keeps every hyperedge's set of FPGAs intact (only
    // renamed), so the total cost is sum over block pairs of
    // flow[a][b] * cost(FPGA of a, FPGA of b), where flow[a][b] is the weight
    // of hyperedges between blocks a and b (a quadratic assignment problem).
    std::vector<long long> flow((size_t)K * K, 0);
    std::vector<int> stamp(K, -1);
    long long cutW = 0;  // weight and number of cut hyperedges
    int cutM = 0;
    for (int e = 0; e < H.m; ++e) {
        const int s = S.part[H.esrc[e]];
        stamp[s] = e;
        bool cut = false;
        for (int j = H.eptr[e]; j < H.eptr[e + 1]; ++j) {
            const int f = S.part[H.esink[j]];
            if (stamp[f] == e) continue;
            stamp[f] = e;
            cut = true;
            flow[(size_t)s * K + f] += H.ew[e];
            flow[(size_t)f * K + s] += H.ew[e];  // costs are symmetric
        }
        if (cut) { cutW += H.ew[e]; ++cutM; }
    }
    std::vector<char> used(K, 0);
    for (int a = 0; a < K; ++a)
        for (int b = 0; b < K; ++b)
            if (flow[(size_t)a * K + b]) used[a] = 1;

    // perm[b] = FPGA that currently holds original block b; inv is its inverse.
    std::vector<int> perm(K), inv(K);
    std::iota(perm.begin(), perm.end(), 0);
    std::iota(inv.begin(), inv.end(), 0);
    // A missing link costs `missCost` per unit weight (kNoLink = illegal).
    long long missCost = kNoLink;
    auto linkCost = [&](int x, int y) -> long long {
        const long long c = T.cost(x, y);
        return c >= kNoLink ? missCost : c;
    };
    // Total cost (each pair counted twice, as flow is symmetric).
    auto totalCost = [&]() {
        long long c = 0;
        for (int a = 0; a < K; ++a)
            for (int b = 0; b < K; ++b)
                if (a != b && flow[(size_t)a * K + b]) c += flow[(size_t)a * K + b] * linkCost(perm[a], perm[b]);
        return c;
    };

    // Per FPGA usage of the block it currently holds.
    std::vector<int> l1 = S.load1, l2 = S.load2;
    std::vector<long long> io = S.io;
    auto fits = [&](int blockFrom, int target) {
        return l1[blockFrom] <= T.cap1[target] && l2[blockFrom] <= T.cap2[target] && io[blockFrom] <= T.ioLimit[target];
    };

    // Cost change of exchanging the blocks on FPGAs x and y (perm unchanged).
    auto swapDelta = [&](int x, int y) -> long long {
        const int bx = inv[x], by = inv[y];
        const long long* fx = &flow[(size_t)bx * K];
        const long long* fy = &flow[(size_t)by * K];
        long long d = 0;
        for (int b = 0; b < K; ++b) {
            if (b == bx || b == by) continue;
            const long long df = fx[b] - fy[b];
            if (df == 0) continue;
            const int p = perm[b];
            d += df * (linkCost(y, p) - linkCost(x, p));
        }
        return d;
    };
    auto doSwap = [&](int x, int y) {
        std::swap(perm[inv[x]], perm[inv[y]]);
        std::swap(inv[x], inv[y]);
    };
    bool changed = false;

    // Sparse topologies: anneal over block permutations while the penalty
    // for missing links grows, so blocks can be reordered (e.g. along a ring).
    bool missing = false;
    long long maxC = 1;
    for (long long c : T.C) {
        if (c >= kNoLink) missing = true;
        else maxC = std::max(maxC, c);
    }
    if (annealPerm && missing && cutM > 0) {
        const int stages = 60;
        const long long perStage = 50LL * K;
        double temp = std::max(1.0, (double)maxC * cutW / cutM);
        const double tEnd = 0.01;
        const double alpha = std::pow(tEnd / temp, 1.0 / (stages - 1));
        std::vector<int> bestPerm = perm, bestInv = inv;
        missCost = kNoLink;
        long long bestCost = totalCost();
        for (int st = 0; st < stages && !dl.passed(); ++st, temp *= alpha) {
            missCost = (long long)(maxC * (2.0 + 62.0 * st / (stages - 1)));
            for (long long it = 0; it < perStage; ++it) {
                int x = rng.below(K), y = rng.below(K);
                if (x == y) continue;
                int bx = inv[x], by = inv[y];
                if (!used[bx] && !used[by]) continue;
                if (!fits(bx, y) || !fits(by, x)) continue;
                long long d = swapDelta(x, y);
                if (d <= 0 || rng.unit() < std::exp(-(double)d / temp)) doSwap(x, y);
            }
            long long saved = missCost;
            missCost = kNoLink;
            long long cur = totalCost();
            missCost = saved;
            if (cur < bestCost) {
                bestCost = cur;
                bestPerm = perm;
                bestInv = inv;
                changed = true;
            }
        }
        perm = bestPerm;
        inv = bestInv;
        missCost = kNoLink;
    }

    // Greedy pairwise exchanges with the true cost.
    for (int round = 0; round < 100; ++round) {
        bool improved = false;
        for (int x = 0; x < K && !dl.passed(); ++x) {
            for (int y = x + 1; y < K; ++y) {
                int bx = inv[x], by = inv[y];  // blocks on FPGA x and y
                if (!used[bx] && !used[by]) continue;
                if (!fits(bx, y) || !fits(by, x)) continue;
                if (swapDelta(x, y) < 0) {
                    doSwap(x, y);
                    improved = changed = true;
                }
            }
        }
        if (!improved) break;
    }
    if (!changed) return false;
    std::vector<int> np(S.part.size());
    for (size_t v = 0; v < np.size(); ++v) np[v] = perm[S.part[v]];
    S.init(np);
    return true;
}
