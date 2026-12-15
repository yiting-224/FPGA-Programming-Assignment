#include "coarsen.h"

#include <algorithm>
#include <numeric>
#include <unordered_map>

namespace {

uint64_t mix(uint64_t x) {  // splitmix64 finalizer
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

// Groups fine nodes into clusters. Returns the number of clusters.
int cluster(const Hypergraph& H, const std::vector<int>* groups, const CoarsenParams& prm, Rng& rng,
            std::vector<int>& cl, std::vector<int>& cw1, std::vector<int>& cw2) {
    const int n = H.n;
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::shuffle(order.begin(), order.end(), rng);

    cl.assign(n, -1);
    cw1.clear();
    cw2.clear();
    std::vector<double> score(n, 0.0);
    std::vector<char> seen(n, 0);
    std::vector<int> touched;
    std::unordered_map<int, int> loneOpen;  // group -> open cluster of isolated nodes

    auto add = [&](int u, int v, double r) {
        if (u == v) return;
        if (!seen[u]) { seen[u] = 1; touched.push_back(u); }
        score[u] += r;
    };

    for (int v : order) {
        if (cl[v] >= 0) continue;
        touched.clear();
        for (int i = H.sptr[v]; i < H.sptr[v + 1]; ++i) {
            int e = H.sedges[i];
            int pins = H.numPins(e);
            if (pins > prm.maxPins) continue;
            double r = (double)H.ew[e] / (pins - 1);
            for (int j = H.eptr[e]; j < H.eptr[e + 1]; ++j) add(H.esink[j], v, r);
        }
        for (int i = H.kptr[v]; i < H.kptr[v + 1]; ++i) {
            int e = H.kedges[i];
            int pins = H.numPins(e);
            if (pins > prm.maxPins) continue;
            double r = (double)H.ew[e] / (pins - 1);
            add(H.esrc[e], v, r);
            for (int j = H.eptr[e]; j < H.eptr[e + 1]; ++j) add(H.esink[j], v, r);
        }

        int best = -1;
        double bestRating = 0.0;
        for (int u : touched) {
            double s = score[u];
            score[u] = 0.0;
            seen[u] = 0;
            if (groups && (*groups)[u] != (*groups)[v]) continue;
            int c = cl[u];
            int t1 = (c < 0 ? H.w1[u] : cw1[c]) + H.w1[v];
            int t2 = (c < 0 ? H.w2[u] : cw2[c]) + H.w2[v];
            if (t1 > prm.maxW1 || t2 > prm.maxW2) continue;
            // Prefer strong connections to small clusters (keeps sizes even).
            double norm = (double)t1 / prm.maxW1 + (double)t2 / prm.maxW2;
            double rating = s / (norm + 1e-9);
            if (rating > bestRating) {
                bestRating = rating;
                best = u;
            }
        }

        if (best < 0 && touched.empty()) {
            // No rated neighbour at all: v's cluster choice does not affect the
            // cost, so pack such nodes together (per group) to keep shrinking.
            int g = groups ? (*groups)[v] : 0;
            auto it = loneOpen.find(g);
            if (it != loneOpen.end()) {
                int c = it->second;
                if (cw1[c] + H.w1[v] <= prm.maxW1 && cw2[c] + H.w2[v] <= prm.maxW2) {
                    cl[v] = c;
                    cw1[c] += H.w1[v];
                    cw2[c] += H.w2[v];
                    continue;
                }
            }
            loneOpen[g] = (int)cw1.size();
        }

        if (best < 0) {
            cl[v] = (int)cw1.size();
            cw1.push_back(H.w1[v]);
            cw2.push_back(H.w2[v]);
        } else if (cl[best] < 0) {
            int c = (int)cw1.size();
            cl[v] = cl[best] = c;
            cw1.push_back(H.w1[v] + H.w1[best]);
            cw2.push_back(H.w2[v] + H.w2[best]);
        } else {
            int c = cl[best];
            cl[v] = c;
            cw1[c] += H.w1[v];
            cw2[c] += H.w2[v];
        }
    }
    return (int)cw1.size();
}

}  // namespace

void coarsen(const Hypergraph& fine, const std::vector<int>* groups, const CoarsenParams& prm, Rng& rng,
             Hypergraph& coarse, std::vector<int>& map) {
    std::vector<int> cw1, cw2;
    int nc = cluster(fine, groups, prm, rng, map, cw1, cw2);

    // Contract the hyperedges.
    std::vector<int> tsrc, tw, tptr(1, 0), tsink;
    std::vector<uint64_t> thash;
    std::vector<int> stamp(nc, -1);
    for (int e = 0; e < fine.m; ++e) {
        int cs = map[fine.esrc[e]];
        stamp[cs] = e;
        size_t begin = tsink.size();
        for (int j = fine.eptr[e]; j < fine.eptr[e + 1]; ++j) {
            int c = map[fine.esink[j]];
            if (stamp[c] == e) continue;
            stamp[c] = e;
            tsink.push_back(c);
        }
        if (tsink.size() == begin) continue;  // fully absorbed by the source cluster
        std::sort(tsink.begin() + begin, tsink.end());
        uint64_t h = mix((uint64_t)cs);
        for (size_t j = begin; j < tsink.size(); ++j) h = mix(h ^ (uint64_t)tsink[j]);
        tsrc.push_back(cs);
        tw.push_back(fine.ew[e]);
        tptr.push_back((int)tsink.size());
        thash.push_back(h);
    }

    // Merge parallel hyperedges (same source and sink set) by summing weights.
    int tm = (int)tsrc.size();
    std::vector<int> idx(tm);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return thash[a] < thash[b]; });

    auto same = [&](int a, int b) {
        if (tsrc[a] != tsrc[b]) return false;
        int la = tptr[a + 1] - tptr[a], lb = tptr[b + 1] - tptr[b];
        if (la != lb) return false;
        return std::equal(tsink.begin() + tptr[a], tsink.begin() + tptr[a + 1], tsink.begin() + tptr[b]);
    };

    coarse = Hypergraph();
    coarse.n = nc;
    coarse.w1 = std::move(cw1);
    coarse.w2 = std::move(cw2);
    coarse.eptr.assign(1, 0);
    std::vector<int> reps;
    for (int i = 0; i < tm;) {
        int j = i;
        while (j < tm && thash[idx[j]] == thash[idx[i]]) ++j;
        // idx[i..j) share a hash; merge exact duplicates inside the group.
        reps.clear();
        for (int k = i; k < j; ++k) {
            int e = idx[k];
            bool merged = false;
            for (int r : reps) {
                if (same(r, e)) {
                    tw[r] += tw[e];
                    merged = true;
                    break;
                }
            }
            if (!merged) reps.push_back(e);
        }
        for (int r : reps) {
            coarse.esrc.push_back(tsrc[r]);
            coarse.ew.push_back(tw[r]);
            coarse.esink.insert(coarse.esink.end(), tsink.begin() + tptr[r], tsink.begin() + tptr[r + 1]);
            coarse.eptr.push_back((int)coarse.esink.size());
        }
        i = j;
    }
    coarse.m = (int)coarse.esrc.size();
    coarse.buildIncidence();
}
