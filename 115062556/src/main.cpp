// Topology-aware multi-FPGA partitioner.
//
// Usage: ./partitioner <input_file> <output_file> [time_limit_seconds] [seed]
//
// Flow of one run: multilevel coarsening -> greedy placement of the coarsest
// hypergraph (several tries) -> simulated annealing + FPGA relabeling ->
// uncoarsening with greedy refinement and annealing on every small level ->
// V-cycles (re-coarsen inside the current partition, refine again) until they
// stop helping. Several threads run this search and share a small pool of the
// best solutions; they recombine pool members with V-cycles that only contract
// structure shared by two solutions. The best legal result is written.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <mutex>
#include <thread>

#include <sys/resource.h>
#include <string>
#include <vector>

#include "coarsen.h"
#include "hypergraph.h"
#include "io.h"
#include "refine.h"
#include "state.h"
#include "util.h"

namespace {

// Default wall-clock budget. The hard limit is 300 s; keep a margin for
// slower grading machines (threads stop within about a second of the budget).
const double kDefaultTimeLimit = 265.0;

// Simulated annealing effort (proposals per node) and start temperature scale.
const double kCoarseSweeps = 3000.0;  // coarsest level of the first solution
const double kVcycleSweeps = 600.0;   // coarsest level of a V-cycle
const double kLevelSweeps = 200.0;    // intermediate levels while uncoarsening
const double kLevelTemp = 0.3;        // lower start temperature after the first solution
// Time caps (fractions of the remaining time) that only bind on unusually hard
// inputs, so that a fresh run still reaches the input level in time: the
// coarsest-level anneals of a fresh run, and the missing-link phases of one
// level while uncoarsening (coarse levels rarely remove many violations).
const double kCoarseShare = 0.10;
const double kLevelSoftShare = 0.02;
// Caps (fractions of the whole budget) for the anneal of one level while
// uncoarsening and for the coarsest-level anneal of a V-cycle.
const double kLevelShare = 0.05;
const double kVcycleShare = 0.05;
const int kAnnealMaxN = 20000;        // only anneal levels with at most this many nodes
const int kMaxStaleCycles = 5;        // stop V-cycles of a run after this many without gain
const double kMinGain = 1e-3;         // a V-cycle gaining less (relative) counts as without gain
// Once plain V-cycles stop helping, exploring V-cycles follow: they anneal the
// coarsest level at this start temperature scale and keep the final state of
// that anneal, not the best one, so each cycle refines a nearby local optimum.
// With several threads the scale is spread evenly over kExploreTemp times
// [kExploreSpreadLo, kExploreSpreadHi], so the threads explore at different
// distances from the current solution.
const double kExploreTemp = 0.25;
const double kExploreSpreadLo = 0.6;
const double kExploreSpreadHi = 1.4;

// Parallel search: at most this many threads, and a rough memory budget
// (bytes) that bounds the thread count on very large inputs.
const int kMaxThreads = 8;
const double kMemoryBudget = 4.5e9;
const int kPoolSize = 6;              // best distinct solutions kept for recombination
const double kSwitchGap = 0.10;       // a search this far behind the best switches to it
const double kCycleFit = 0.5;         // start a V-cycle if this fraction of its time remains
// Until a V-cycle has been timed, its time is estimated as this fraction of
// the fresh run before it (it starts from a good solution, and one cut off by
// the deadline still returns a valid result, so underestimating is harmless).
const double kCycleOfRun = 0.5;
// Fresh runs of the first epoch start only during this fraction of the time
// budget; afterwards all threads improve and recombine the pool (an epoch
// started later after a restart still begins with fresh runs).
const double kFreshStop = 0.4;
// Population restart: after max(kRestartMin, kRestartRuns * longest fresh run)
// seconds without a new best (only if enough time remains for a new epoch).
const double kRestartMin = 20.0;
const double kRestartRuns = 4.0;
// Cross-epoch recombination: the best solution of each finished epoch is kept
// (up to kArchiveSize). Once the current epoch has not improved for
// kCrossAfter seconds, half of its recombinations use an archived solution as
// the second parent, so structure from different restarts can be combined.
const int kArchiveSize = 4;
const double kCrossAfter = 10.0;

// Missing-link repair: focused anneals with penalties up to kMaxSoftMult
// times the most expensive link, kFocusSweeps proposals per focus node.
const double kMaxSoftMult = 1e5;
const double kFocusSweeps = 300.0;
const int kMaxFocus = 20000;
// If the best solution is still illegal at the end, up to kFinalRepair more
// seconds are spent on it (never beyond kHardStop seconds in total).
const double kFinalRepair = 20.0;
const double kHardStop = 280.0;

// Coarsening: a cluster holds at most 1/kClusterDiv of an average FPGA, and
// coarsening stops at about kCoarsestPerFpga nodes per FPGA.
const int kClusterDiv = 4;
const int kCoarsestPerFpga = 4;
const int kCoarsestMin = 16;

bool hasMissingLinks(const Topology& T) {
    for (long long c : T.C)
        if (c >= kNoLink) return true;
    return false;
}

long long maxLinkCost(const Topology& T) {
    long long maxC = 1;
    for (long long c : T.C)
        if (c < kNoLink) maxC = std::max(maxC, c);
    return maxC;
}

// Copy of T where a missing link costs `mult` times the most expensive link.
Topology softTopology(const Topology& T, double mult) {
    const long long maxC = maxLinkCost(T);
    Topology S = T;
    for (long long& c : S.C)
        if (c >= kNoLink) c = (long long)(mult * maxC);
    return S;
}

// Removes remaining uses of missing links: the penalty for them keeps growing
// while only the nodes around the violations are moved. Removing the last
// ones often needs several nodes to move together at a real cost, which a
// small penalty does not pay for.
void focusedLinkRepair(const Hypergraph& G, const Topology& T, std::vector<int>& part, Rng& rng,
                       const Deadline& dl) {
    if (dl.passed()) return;
    const double maxC = (double)maxLinkCost(T);
    PartState R(G, T);
    R.init(part);
    long long bestO = R.overflow(), bestC = R.total;
    for (double mult = 128.0; mult <= kMaxSoftMult && mult * maxC < 1e8 && !dl.passed(); mult *= 4.0) {
        std::vector<int> hot = linkViolationNodes(G, T, part, kMaxFocus);
        if (hot.empty()) break;
        Topology soft = softTopology(T, mult);
        PartState P(G, soft);
        P.init(part);
        anneal(P, rng, dl, kFocusSweeps, 1.0, true, &hot, true);
        // Keep the result only if it is not worse (overflow first, then the
        // real cost, which counts every missing link as kNoLink).
        R.init(P.part);
        if (R.overflow() < bestO || (R.overflow() == bestO && R.total <= bestC)) {
            bestO = R.overflow();
            bestC = R.total;
            part = P.part;
        }
    }
}

// Anneals with a finite, growing penalty for missing links, so the search can
// pass through states that use them and end without them. With `focused`,
// violations that remain are attacked by focusedLinkRepair (used on the input
// level only: on coarse levels, uncoarsening removes them more cheaply).
// maxSeconds > 0 caps the time of the three anneals together.
void softLinkPhases(const Hypergraph& G, const Topology& T, std::vector<int>& part, Rng& rng,
                    const Deadline& dl, double sweeps, bool focused, double maxSeconds = 0.0) {
    if (!hasMissingLinks(T)) return;
    for (double mult : {2.0, 8.0, 32.0}) {
        if (dl.passed()) return;
        Topology soft = softTopology(T, mult);
        PartState P(G, soft);
        P.init(part);
        anneal(P, rng, dl, sweeps, 1.0, true, nullptr, false, maxSeconds / 3.0);
        part = P.part;
    }
    if (focused) focusedLinkRepair(G, T, part, rng, dl);
}

struct Hierarchy {
    std::vector<std::unique_ptr<Hypergraph>> owned;  // coarse levels
    std::vector<const Hypergraph*> level;            // level[0] = input
    std::vector<std::vector<int>> map;               // map[l]: level l -> level l+1
};

CoarsenParams makeParams(const Hypergraph& H, const Topology& T) {
    // Clusters must stay smaller than an FPGA so packing stays possible, but
    // large enough that a natural community can become a single coarse node.
    long long sum1 = 0, sum2 = 0;
    int pos1 = 0, pos2 = 0;
    for (int k = 0; k < T.K; ++k) {
        if (T.cap1[k] > 0) { sum1 += T.cap1[k]; ++pos1; }
        if (T.cap2[k] > 0) { sum2 += T.cap2[k]; ++pos2; }
    }
    int avg1 = pos1 ? (int)(sum1 / pos1) : 1;
    int avg2 = pos2 ? (int)(sum2 / pos2) : 1;
    // With little spare capacity, big clusters cannot be packed: limit them
    // to the free room per FPGA (but not below 1/32 of an FPGA).
    long long need1 = 0, need2 = 0;
    for (int v = 0; v < H.n; ++v) {
        need1 += H.w1[v];
        need2 += H.w2[v];
    }
    long long free1 = std::max(0LL, sum1 - need1) / T.K;
    long long free2 = std::max(0LL, sum2 - need2) / T.K;
    CoarsenParams p;
    p.maxW1 = (int)std::max(1LL, std::min<long long>(avg1 / kClusterDiv, std::max<long long>(free1, avg1 / 32)));
    p.maxW2 = (int)std::max(1LL, std::min<long long>(avg2 / kClusterDiv, std::max<long long>(free2, avg2 / 32)));
    return p;
}

// Builds the coarsening hierarchy. If `groups` is given, clusters never
// cross groups (V-cycle mode).
void buildHierarchy(const Hypergraph& H, const Topology& T, const std::vector<int>* groups, Rng& rng,
                    Hierarchy& hier) {
    hier.owned.clear();
    hier.level.assign(1, &H);
    hier.map.clear();
    CoarsenParams prm = makeParams(H, T);
    const int target = std::max(kCoarsestPerFpga * T.K, kCoarsestMin);
    std::vector<int> g;
    if (groups) g = *groups;
    while ((int)hier.level.size() < 40) {
        const Hypergraph& fine = *hier.level.back();
        if (fine.n <= target) break;
        auto coarse = std::make_unique<Hypergraph>();
        std::vector<int> map;
        coarsen(fine, groups ? &g : nullptr, prm, rng, *coarse, map);
        if (coarse->n > 0.95 * fine.n) break;  // no real progress
        if (groups) {
            std::vector<int> cg(coarse->n);
            for (int v = 0; v < fine.n; ++v) cg[map[v]] = g[v];
            g.swap(cg);
        }
        hier.map.push_back(std::move(map));
        hier.level.push_back(coarse.get());
        hier.owned.push_back(std::move(coarse));
    }
}

struct Result {
    std::vector<int> part;
    long long cost = 0;
    long long overflow = 0;
    bool better(const Result& o) const {
        if (overflow != o.overflow) return overflow < o.overflow;
        return cost < o.cost;
    }
};

// Projects the coarsest solution back to level 0, refining on every level.
Result uncoarsen(const Hierarchy& hier, const Topology& T, std::vector<int> part, Rng& rng,
                 const Deadline& dl) {
    Result r;
    for (int l = (int)hier.level.size() - 2; l >= 0; --l) {
        const Hypergraph& fine = *hier.level[l];
        std::vector<int> fp(fine.n);
        for (int v = 0; v < fine.n; ++v) fp[v] = part[hier.map[l][v]];
        if (dl.passed()) {
            // Out of time: only project the rest of the way down.
            part.swap(fp);
            if (l == 0) {
                PartState S(fine, T);
                S.init(part);
                r.cost = S.total;
                r.overflow = S.overflow();
            }
            continue;
        }
        PartState S(fine, T);
        S.init(fp);
        if (!dl.passed() && (S.missingLinks() > 0 || S.overflow() > 0)) {
            // Still illegal: the finer granularity may allow a legal packing.
            double sweeps = std::max(5.0, std::min(kLevelSweeps, 4e6 / std::max(1, fine.n)));
            softLinkPhases(fine, T, fp, rng, dl, sweeps, l == 0, kLevelSoftShare * dl.remaining());
            S.init(fp);
            if (S.overflow() > 0) {
                const Deadline rdl(std::min(dl.remaining(), std::max(1.0, kLevelSoftShare * dl.remaining())));
                repairOverflow(S, rng, rdl);
            }
            if (S.missingLinks() > 0) relabelBlocks(S, rng, dl);
        }
        refineGreedy(S, rng, dl);
        if (fine.n <= kAnnealMaxN) {
            anneal(S, rng, dl, kLevelSweeps, kLevelTemp, true, nullptr, false, kLevelShare * dl.limit());
            refineGreedy(S, rng, dl);
        }
        part.swap(S.part);
        if (l == 0) {
            r.cost = S.total;
            r.overflow = S.overflow();
        }
    }
    if (hier.level.size() == 1) {
        PartState S(*hier.level[0], T);
        S.init(part);
        refineGreedy(S, rng, dl);
        part.swap(S.part);
        r.cost = S.total;
        r.overflow = S.overflow();
    }
    r.part.swap(part);
    return r;
}

Result initialSolution(const Hypergraph& H, const Topology& T, Rng& rng, const Deadline& dl) {
    Hierarchy hier;
    buildHierarchy(H, T, nullptr, rng, hier);
    const Hypergraph& top = *hier.level.back();
    std::fprintf(stderr, "[init] levels=%zu coarsest n=%d m=%d (%.1fs)\n", hier.level.size(), top.n, top.m,
                 dl.elapsed());

    // Several greedy placements of the coarsest hypergraph; keep the best.
    // The repair and refinement of each one also stop at the local budget.
    Result best;
    bool have = false;
    const double budget = std::max(1.0, 0.05 * dl.remaining());
    Deadline local(budget);
    for (int t = 0; t < 30; ++t) {
        PartState S(top, T);
        S.init(std::vector<int>(top.n, -1));
        greedyPlace(S, rng);
        repairOverflow(S, rng, local);
        refineGreedy(S, rng, local);
        Result r;
        r.part = S.part;
        r.cost = S.total;
        r.overflow = S.overflow();
        if (!have || r.better(best)) { best = r; have = true; }
        if (local.passed() || dl.passed()) break;
    }
    {
        PartState S(top, T);
        std::vector<int> part = best.part;
        double share = kCoarseShare * dl.remaining();
        if (hasMissingLinks(T)) {
            softLinkPhases(top, T, part, rng, dl, kCoarseSweeps / 3, false, share / 2);
            share /= 2;
        }
        S.init(part);
        anneal(S, rng, dl, kCoarseSweeps, 1.0, true, nullptr, false, share);
        if (relabelBlocks(S, rng, dl)) refineGreedy(S, rng, dl);
        refineGreedy(S, rng, dl);
        best.part = S.part;
        best.cost = S.total;
        best.overflow = S.overflow();
    }
    std::fprintf(stderr, "[init] coarsest cost=%lld overflow=%lld (%.1fs)\n", best.cost, best.overflow,
                 dl.elapsed());
    Result r = uncoarsen(hier, T, best.part, rng, dl);
    std::fprintf(stderr, "[init] level0 cost=%lld overflow=%lld (%.1fs)\n", r.cost, r.overflow, dl.elapsed());
    return r;
}

// One V-cycle starting from `cur`. Clusters never cross FPGAs of `cur`; if
// `other` is given they also never cross FPGAs of `other` (recombination:
// only structure shared by both solutions is contracted). With exploreTemp > 0
// the coarsest level is annealed at that temperature scale and may end worse
// than it started (see kExploreTemp); the caller keeps the result only if it
// is better.
Result vcycle(const Hypergraph& H, const Topology& T, const Result& cur, Rng& rng, const Deadline& dl,
              const std::vector<int>* other = nullptr, double exploreTemp = 0.0) {
    Hierarchy hier;
    std::vector<int> groups = cur.part;
    if (other)
        for (int v = 0; v < H.n; ++v) groups[v] = cur.part[v] * T.K + (*other)[v];
    buildHierarchy(H, T, &groups, rng, hier);
    const Hypergraph& top = *hier.level.back();
    // The coarsest nodes inherit the partition (clusters never cross FPGAs).
    std::vector<int> part(top.n, 0);
    {
        std::vector<int> p = cur.part;
        for (size_t l = 0; l + 1 < hier.level.size(); ++l) {
            std::vector<int> q(hier.level[l + 1]->n, 0);
            for (int v = 0; v < hier.level[l]->n; ++v) q[hier.map[l][v]] = p[v];
            p.swap(q);
        }
        part.swap(p);
    }
    PartState S(top, T);
    S.init(part);
    relabelBlocks(S, rng, dl);
    const double cap = kVcycleShare * dl.limit();
    if (exploreTemp > 0.0)
        anneal(S, rng, dl, kVcycleSweeps, exploreTemp, false, nullptr, false, cap);
    else
        anneal(S, rng, dl, kVcycleSweeps, kLevelTemp, true, nullptr, false, cap);
    refineGreedy(S, rng, dl);
    return uncoarsen(hier, T, S.part, rng, dl);
}

// Whether another V-cycle should start. A cycle cut off by the deadline is
// still valid (it returns at least its input quality, see anneal/refine), so
// one is started while at least kCycleFit of its expected time remains.
bool cycleFits(const Deadline& dl, double lastCycle) { return dl.remaining() > kCycleFit * lastCycle; }

// State shared by the worker threads: the best solution so far and a small
// pool of the best distinct solutions of the current epoch (pool[0] is the
// best). When the epoch stops improving for much longer than a fresh run
// takes, a new epoch starts from an empty pool (a restart of the population).
struct Shared {
    std::mutex mu;
    std::vector<Result> pool;
    std::vector<Result> archive;  // best solutions of earlier epochs
    Result best;
    bool haveBest = false;
    int epoch = 0;
    double lastGain = 0.0;  // time the epoch's best last improved
    double maxRun = 0.0;    // longest fresh run seen
    const char* outPath = nullptr;
    const Deadline* dl = nullptr;

    // Current epoch, after starting a new one if the current one stagnated.
    int checkEpoch() {
        std::lock_guard<std::mutex> lk(mu);
        const double now = dl->elapsed();
        if (maxRun > 0.0 && !pool.empty() && now - lastGain > std::max(kRestartMin, kRestartRuns * maxRun) &&
            dl->remaining() > std::max(2.0 * kRestartMin, 3.0 * maxRun)) {
            ++epoch;
            addToArchive(pool[0]);
            pool.clear();
            lastGain = now;
        }
        return epoch;
    }
    int currentEpoch() {
        std::lock_guard<std::mutex> lk(mu);
        return epoch;
    }
    void noteRun(double seconds) {
        std::lock_guard<std::mutex> lk(mu);
        maxRun = std::max(maxRun, seconds);
    }
    bool overallBest(Result& out) {
        std::lock_guard<std::mutex> lk(mu);
        if (!haveBest) return false;
        out = best;
        return true;
    }
    // Best solution of the current epoch.
    bool snapshot(Result& out) {
        std::lock_guard<std::mutex> lk(mu);
        if (pool.empty()) return false;
        out = pool[0];
        return true;
    }
    void addToArchive(const Result& r) {
        if (r.overflow != 0) return;
        for (const Result& p : archive)
            if (p.cost == r.cost) return;  // treat as duplicate
        archive.push_back(r);
        std::sort(archive.begin(), archive.end(), [](const Result& x, const Result& y) { return x.better(y); });
        if ((int)archive.size() > kArchiveSize) archive.pop_back();
    }
    // Best solution and a second parent: a random other pool member, or (once
    // the epoch has stagnated) sometimes an archived solution of an earlier
    // epoch. False if there is no second parent.
    bool pickPair(Rng& rng, Result& a, std::vector<int>& b) {
        std::lock_guard<std::mutex> lk(mu);
        if (!pool.empty() && !archive.empty() && pool[0].overflow == 0 &&
            dl->elapsed() - lastGain > kCrossAfter && rng.below(2) == 0) {
            a = pool[0];
            b = archive[rng.below((int)archive.size())].part;
            return true;
        }
        if (pool.size() < 2) return false;
        a = pool[0];
        b = pool[1 + rng.below((int)pool.size() - 1)].part;
        return true;
    }
    // Offers a solution found in epoch `ep`.
    void offer(const Result& r, int ep) {
        std::lock_guard<std::mutex> lk(mu);
        if (!haveBest || r.better(best)) {
            best = r;
            haveBest = true;
            // Keep a valid output on disk in case the process gets killed later.
            writeOutput(outPath, best.part);
        }
        if (ep != epoch) return;
        for (const Result& p : pool)
            if (p.cost == r.cost && p.overflow == r.overflow) return;  // treat as duplicate
        if (pool.empty() || r.better(pool[0])) lastGain = dl->elapsed();
        pool.push_back(r);
        std::sort(pool.begin(), pool.end(), [](const Result& x, const Result& y) { return x.better(y); });
        if ((int)pool.size() > kPoolSize) pool.pop_back();
    }
};

// Runs V-cycles on `cur` until they stop helping or time runs short.
void improve(const Hypergraph& H, const Topology& T, Result& cur, Rng& rng, const Deadline& dl,
             double& lastCycle, Shared& sh, int ep, double exploreTemp, const std::vector<int>* other = nullptr) {
    int stale = 0;
    bool explore = false;
    if (other && cycleFits(dl, lastCycle)) {
        double t0 = dl.elapsed();
        Result r = vcycle(H, T, cur, rng, dl, other);
        lastCycle = dl.elapsed() - t0;
        if (r.better(cur)) cur = std::move(r);
    }
    while (stale < kMaxStaleCycles && cycleFits(dl, lastCycle)) {
        double t0 = dl.elapsed();
        Result r = vcycle(H, T, cur, rng, dl, nullptr, explore ? exploreTemp : 0.0);
        lastCycle = dl.elapsed() - t0;
        if (r.better(cur)) {
            stale = (double)(cur.cost - r.cost) < kMinGain * (double)cur.cost ? stale + 1 : 0;
            cur = std::move(r);
        } else {
            ++stale;
        }
        if (stale > 0) explore = true;
        // Share progress; if this line of search is clearly behind the best
        // one, continue from the best solution recombined with this one.
        sh.offer(cur, ep);
        if (sh.currentEpoch() != ep) return;  // a new epoch has started
        Result best;
        if (cur.overflow == 0 && sh.snapshot(best) && best.overflow == 0 &&
            (double)cur.cost > (1.0 + kSwitchGap) * (double)best.cost &&
            cycleFits(dl, lastCycle)) {
            double t0 = dl.elapsed();
            Result r = vcycle(H, T, best, rng, dl, &cur.part);
            lastCycle = dl.elapsed() - t0;
            cur = std::move(r);
            stale = 0;
        }
    }
}

// One search thread: fresh multilevel runs (alternating with recombination)
// while a full run still fits and kFreshStop allows, then V-cycles on the best
// solutions found by any thread.
void worker(int id, int threads, const Hypergraph& H, const Topology& T, const Deadline& dl, Shared& sh,
            uint64_t seed) {
    Rng rng(seed + 0x9E3779B97F4A7C15ULL * (uint64_t)(id + 1));
    const double exploreTemp =
        threads > 1 ? kExploreTemp * (kExploreSpreadLo + (kExploreSpreadHi - kExploreSpreadLo) * id / (threads - 1))
                    : kExploreTemp;
    double lastRun = 0.0, lastCycle = 0.0;
    for (int it = 0; !dl.passed(); ++it) {
        const int ep = sh.checkEpoch();
        Result cur;
        bool have = sh.snapshot(cur);
        // Odd iterations (and every iteration once fresh runs have stopped or
        // no longer fit) recombine the best solution with another pool member.
        bool exploit = have && (it % 2 == 1);
        const bool freshOk =
            !have || (dl.remaining() > 1.2 * lastRun + 1.0 && (ep > 0 || dl.elapsed() < kFreshStop * dl.limit()));
        std::vector<int> other;
        bool combine = false;
        if (exploit || !freshOk) combine = sh.pickPair(rng, cur, other);
        if (combine && cycleFits(dl, lastCycle)) {
            improve(H, T, cur, rng, dl, lastCycle, sh, ep, exploreTemp, &other);
        } else if (!exploit && freshOk) {
            double t0 = dl.elapsed();
            cur = initialSolution(H, T, rng, dl);
            lastCycle = kCycleOfRun * (dl.elapsed() - t0);
            improve(H, T, cur, rng, dl, lastCycle, sh, ep, exploreTemp);
            lastRun = dl.elapsed() - t0;
            sh.noteRun(lastRun);
        } else if (cycleFits(dl, lastCycle)) {
            improve(H, T, cur, rng, dl, lastCycle, sh, ep, exploreTemp);
        } else {
            break;
        }
        std::fprintf(stderr, "[thread %d epoch %d iter %d] cost=%lld overflow=%lld (%.1fs)\n", id, ep, it,
                     cur.cost, cur.overflow, dl.elapsed());
        sh.offer(cur, ep);
    }
}

// Number of worker threads: one per core, capped by kMaxThreads and by a
// memory estimate so that the 8 GB limit is never approached.
int chooseThreads(const Hypergraph& H) {
    unsigned hc = std::thread::hardware_concurrency();
    int t = hc == 0 ? 1 : (int)hc;
    t = std::min(t, kMaxThreads);
    double perThread = 32.0 * (H.esink.size() + H.m) + 64.0 * H.m + 64.0 * H.n + 32e6;
    int memCap = (int)(kMemoryBudget / perThread);
    t = std::min(t, std::max(1, memCap));
    return std::max(1, t);
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: %s <input_file> <output_file> [time_limit_seconds] [seed]\n", argv[0]);
        return 1;
    }
    double limit = kDefaultTimeLimit;
    if (argc >= 4) limit = std::atof(argv[3]);

    // If a CPU-time limit is set (ulimit -t), CPU time of all threads counts
    // against it: run single-threaded and stay well inside it.
    bool cpuLimited = false;
    struct rlimit rl;
    if (getrlimit(RLIMIT_CPU, &rl) == 0 && rl.rlim_cur != RLIM_INFINITY) {
        cpuLimited = true;
        limit = std::min(limit, 0.7 * (double)rl.rlim_cur);
    }
    Deadline dl(limit);

    Hypergraph H;
    Topology T;
    std::string err;
    if (!readInput(argv[1], H, T, err)) {
        std::fprintf(stderr, "error: %s\n", err.c_str());
        return 1;
    }
    int threads = cpuLimited ? 1 : chooseThreads(H);
    std::fprintf(stderr, "[read] n=%d m=%d K=%d threads=%d (%.1fs)\n", H.n, H.m, T.K, threads, dl.elapsed());

    uint64_t seed = argc >= 5 ? std::strtoull(argv[4], nullptr, 10) : 20260425ULL;
    Shared sh;
    sh.outPath = argv[2];
    sh.dl = &dl;
    std::vector<std::thread> pool;
    for (int i = 1; i < threads; ++i)
        pool.emplace_back(worker, i, threads, std::cref(H), std::cref(T), std::cref(dl), std::ref(sh), seed);
    worker(0, threads, H, T, dl, sh, seed);
    for (auto& th : pool) th.join();

    Result best;
    if (!sh.overallBest(best)) {
        std::fprintf(stderr, "error: no solution\n");
        return 1;
    }
    // Last resort if the best solution is still illegal: a little extra time
    // (well inside the hard limit) for single-move repair and link repair.
    if (best.overflow > 0 || best.cost >= kNoLink) {
        const double budget = std::min(kFinalRepair, kHardStop - dl.elapsed());
        if (budget > 1.0) {
            Deadline rdl(budget);
            Rng rng(seed ^ 0x5DEECE66DULL);
            PartState S(H, T);
            S.init(best.part);
            for (int round = 0; round < 4 && !rdl.passed(); ++round) {
                if (S.overflow() > 0) repairOverflow(S, rng, rdl);
                refineGreedy(S, rng, rdl);
                if (S.missingLinks() == 0) break;
                std::vector<int> part = S.part;
                focusedLinkRepair(H, T, part, rng, rdl);
                S.init(part);
            }
            Result r;
            r.part = S.part;
            r.cost = S.total;
            r.overflow = S.overflow();
            std::fprintf(stderr, "[repair] %lld/%lld -> %lld/%lld (%.1fs)\n", best.cost, best.overflow, r.cost,
                         r.overflow, dl.elapsed());
            if (r.better(best)) best = std::move(r);
        }
    }
    {
        PartState S(H, T);
        S.init(best.part);
        long long missing = S.missingLinks();
        std::fprintf(stderr, "[final] TLC=%lld overflow=%lld missing_links=%lld time=%.1fs\n", S.total,
                     S.overflow(), missing, dl.elapsed());
    }

    if (!writeOutput(argv[2], best.part)) {
        std::fprintf(stderr, "error: cannot write output file\n");
        return 1;
    }
    return 0;
}
