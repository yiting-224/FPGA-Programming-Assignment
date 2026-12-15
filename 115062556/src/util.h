// Small helpers: random number generator and wall-clock deadline.
#pragma once

#include <chrono>
#include <cstdint>

class Rng {
public:
    explicit Rng(uint64_t seed) : s_(seed ? seed : 0x9E3779B97F4A7C15ULL) {}
    uint64_t next() {  // xorshift64*
        s_ ^= s_ >> 12;
        s_ ^= s_ << 25;
        s_ ^= s_ >> 27;
        return s_ * 0x2545F4914F6CDD1DULL;
    }
    int below(int n) { return (int)(next() % (uint64_t)n); }
    double unit() { return (next() >> 11) * (1.0 / 9007199254740992.0); }

    // std::shuffle compatible interface
    using result_type = uint64_t;
    static constexpr uint64_t min() { return 0; }
    static constexpr uint64_t max() { return ~0ULL; }
    uint64_t operator()() { return next(); }

private:
    uint64_t s_;
};

class Deadline {
public:
    explicit Deadline(double seconds) : start_(Clock::now()), limit_(seconds) {}
    double elapsed() const {
        return std::chrono::duration<double>(Clock::now() - start_).count();
    }
    double remaining() const { return limit_ - elapsed(); }
    bool passed() const { return elapsed() >= limit_; }
    double limit() const { return limit_; }

private:
    using Clock = std::chrono::steady_clock;
    Clock::time_point start_;
    double limit_;
};
