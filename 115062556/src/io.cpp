#include "io.h"

#include <algorithm>
#include <cstdio>

namespace {

// Minimal whitespace/newline aware integer scanner over a file buffer.
class Scanner {
public:
    explicit Scanner(std::vector<char>& buf) : p_(buf.data()), end_(buf.data() + buf.size()) {}

    // Skips all whitespace (including newlines) and reads one integer.
    bool next(long long& x) {
        while (p_ < end_ && !isDigit(*p_) && *p_ != '-') ++p_;
        return parse(x);
    }

    // Reads the next integer on the current line. Returns false at end of line.
    bool nextOnLine(long long& x) {
        while (p_ < end_ && (*p_ == ' ' || *p_ == '\t' || *p_ == '\r')) ++p_;
        if (p_ >= end_ || *p_ == '\n') return false;
        return parse(x);
    }

    // Moves to the first non-blank character of the next non-empty line.
    void skipBlank() {
        while (p_ < end_ && (*p_ == ' ' || *p_ == '\t' || *p_ == '\r' || *p_ == '\n')) ++p_;
    }

private:
    static bool isDigit(char c) { return c >= '0' && c <= '9'; }

    bool parse(long long& x) {
        if (p_ >= end_) return false;
        bool neg = false;
        if (*p_ == '-') { neg = true; ++p_; }
        if (p_ >= end_ || !isDigit(*p_)) return false;
        long long v = 0;
        while (p_ < end_ && isDigit(*p_)) v = v * 10 + (*p_++ - '0');
        x = neg ? -v : v;
        return true;
    }

    char* p_;
    char* end_;
};

}  // namespace

bool readInput(const char* path, Hypergraph& H, Topology& T, std::string& err) {
    FILE* f = std::fopen(path, "rb");
    if (!f) { err = "cannot open input file"; return false; }
    std::fseek(f, 0, SEEK_END);
    long size = std::ftell(f);
    std::fseek(f, 0, SEEK_SET);
    std::vector<char> buf(size > 0 ? size : 0);
    if (size > 0 && std::fread(buf.data(), 1, size, f) != (size_t)size) {
        std::fclose(f);
        err = "cannot read input file";
        return false;
    }
    std::fclose(f);

    Scanner sc(buf);
    long long N, K, M, L;
    if (!sc.next(N) || !sc.next(K) || !sc.next(M) || !sc.next(L)) { err = "bad header"; return false; }
    if (N < 0 || K <= 0 || M < 0 || L < 0) { err = "bad header values"; return false; }

    H.n = (int)N;
    H.w1.assign(N, 0);
    H.w2.assign(N, 0);
    for (long long v = 0; v < N; ++v) {
        long long t;
        if (!sc.next(t)) { err = "bad node line"; return false; }
        if (t == 2) H.w2[v] = 1; else H.w1[v] = 1;
    }

    T.K = (int)K;
    T.ioLimit.assign(K, 0);
    T.cap1.assign(K, 0);
    T.cap2.assign(K, 0);
    for (long long k = 0; k < K; ++k) {
        long long io, c1, c2;
        if (!sc.next(io) || !sc.next(c1) || !sc.next(c2)) { err = "bad FPGA line"; return false; }
        T.ioLimit[k] = io;
        T.cap1[k] = (int)c1;
        T.cap2[k] = (int)c2;
    }

    // Hyperedges: variable length lines "w s t1 ... tk".
    std::vector<int> stamp(N, -1);
    H.m = 0;
    H.eptr.assign(1, 0);
    H.ew.reserve(M);
    H.esrc.reserve(M);
    for (long long e = 0; e < M; ++e) {
        sc.skipBlank();
        long long w, s;
        if (!sc.nextOnLine(w) || !sc.nextOnLine(s)) { err = "bad hyperedge line"; return false; }
        if (s < 0 || s >= N) { err = "hyperedge source out of range"; return false; }
        stamp[s] = (int)e;  // drop sinks equal to the source
        size_t begin = H.esink.size();
        long long t;
        while (sc.nextOnLine(t)) {
            if (t < 0 || t >= N) { err = "hyperedge sink out of range"; return false; }
            if (stamp[t] == (int)e) continue;  // duplicate sink
            stamp[t] = (int)e;
            H.esink.push_back((int)t);
        }
        if (H.esink.size() == begin) continue;  // no real sink: never costs anything
        H.ew.push_back((int)w);
        H.esrc.push_back((int)s);
        H.eptr.push_back((int)H.esink.size());
        H.m++;
    }

    T.C.assign((size_t)K * K, kNoLink);
    for (long long k = 0; k < K; ++k) T.C[k * K + k] = 0;
    for (long long l = 0; l < L; ++l) {
        long long a, b, c;
        if (!sc.next(a) || !sc.next(b) || !sc.next(c)) { err = "bad link line"; return false; }
        if (a < 0 || a >= K || b < 0 || b >= K) { err = "link FPGA out of range"; return false; }
        if (a == b) continue;
        T.C[a * K + b] = std::min(T.C[a * K + b], c);
        T.C[b * K + a] = std::min(T.C[b * K + a], c);
    }

    H.buildIncidence();
    return true;
}

bool writeOutput(const char* path, const std::vector<int>& part) {
    FILE* f = std::fopen(path, "wb");
    if (!f) return false;
    std::vector<char> out;
    out.reserve(part.size() * 4);
    char tmp[16];
    for (int p : part) {
        int len = std::snprintf(tmp, sizeof(tmp), "%d\n", p);
        out.insert(out.end(), tmp, tmp + len);
    }
    bool ok = std::fwrite(out.data(), 1, out.size(), f) == out.size();
    ok = (std::fclose(f) == 0) && ok;
    return ok;
}
