#include "hypergraph.h"

void Hypergraph::buildIncidence() {
    sptr.assign(n + 1, 0);
    kptr.assign(n + 1, 0);
    for (int e = 0; e < m; ++e) {
        sptr[esrc[e] + 1]++;
        for (int i = eptr[e]; i < eptr[e + 1]; ++i) kptr[esink[i] + 1]++;
    }
    for (int v = 0; v < n; ++v) {
        sptr[v + 1] += sptr[v];
        kptr[v + 1] += kptr[v];
    }
    sedges.assign(sptr[n], 0);
    kedges.assign(kptr[n], 0);
    std::vector<int> sp(sptr.begin(), sptr.end() - 1);
    std::vector<int> kp(kptr.begin(), kptr.end() - 1);
    for (int e = 0; e < m; ++e) {
        sedges[sp[esrc[e]]++] = e;
        for (int i = eptr[e]; i < eptr[e + 1]; ++i) kedges[kp[esink[i]]++] = e;
    }
}
