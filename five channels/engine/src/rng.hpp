// cdt4 -- random number generation.
//
// xoshiro256** (Blackman & Vigna 2018), seeded through splitmix64. The integer, uniform and
// sample-without-replacement routines are defined exactly so that an independent implementation
// (validation/xoshiro.py) reproduces the same stream bit for bit.
#pragma once

#include <array>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>

namespace cdt {

class Rng {
 public:
  explicit Rng(uint64_t seed = 0) { seed_with(seed); }

  void seed_with(uint64_t seed) {
    uint64_t x = seed;
    for (auto& w : s_) w = splitmix64(x);
  }

  uint64_t next() {
    const uint64_t result = rotl(s_[1] * 5, 7) * 9;
    const uint64_t t = s_[1] << 17;
    s_[2] ^= s_[0];
    s_[3] ^= s_[1];
    s_[1] ^= s_[2];
    s_[0] ^= s_[3];
    s_[2] ^= t;
    s_[3] = rotl(s_[3], 45);
    return result;
  }

  // Uniform integer in [0, n), n >= 1, by rejection: accept x >= 2^64 mod n, return x mod n.
  uint64_t integers(uint64_t n) {
    if (n == 0) throw std::invalid_argument("integers(0)");
    const uint64_t threshold = (0 - n) % n;  // 2^64 mod n
    for (;;) {
      const uint64_t x = next();
      if (x >= threshold) return x % n;
    }
  }

  // Uniform double in [0, 1) with 53 random bits.
  double random() { return static_cast<double>(next() >> 11) * 0x1.0p-53; }

  // k distinct indices from [0, n) by a partial Fisher-Yates shuffle of 0..n-1 (n <= 8).
  void choice(int n, int k, int* out) {
    int idx[8];
    for (int i = 0; i < n; ++i) idx[i] = i;
    for (int i = 0; i < k; ++i) {
      const int j = i + static_cast<int>(integers(static_cast<uint64_t>(n - i)));
      const int tmp = idx[i];
      idx[i] = idx[j];
      idx[j] = tmp;
    }
    for (int i = 0; i < k; ++i) out[i] = idx[i];
  }

  std::string state_hex() const {
    char buf[4 * 17];
    std::snprintf(buf, sizeof buf, "%016llx%016llx%016llx%016llx",
                  (unsigned long long)s_[0], (unsigned long long)s_[1],
                  (unsigned long long)s_[2], (unsigned long long)s_[3]);
    return std::string(buf);
  }

  void set_state_hex(const std::string& h) {
    if (h.size() != 64) throw std::runtime_error("bad rng state");
    for (int i = 0; i < 4; ++i) s_[i] = std::stoull(h.substr(16 * i, 16), nullptr, 16);
  }

 private:
  static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  static uint64_t splitmix64(uint64_t& x) {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  std::array<uint64_t, 4> s_{};
};

}  // namespace cdt
