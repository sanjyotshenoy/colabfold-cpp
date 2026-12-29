// The sampling flags every native port reads the same way: --samples=N, --seed=N and --seeds=a,b,c - and below them the
// readers of every other numeric flag (intFlag, numberFlag, intListFlag), as strict.
//
// Strict, so a typo is refused rather than folded under another value: decimal digits only (no sign, no whitespace, no
// hex), the whole string, in range. --samples is a positive int; --seed an unsigned 64-bit integer; --seeds a
// comma-separated list of them with no empty item. Each prints its one refusal sentence and returns false - the caller
// exits 1 (or fails the job). Before this, `--seeds=2,,3` folded seed 0 too and `--seed=7x` folded seed 7
// (colabfold-cuda #95, where af3.cu had these as statics).
#pragma once
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace lf {

inline bool samplesFlag(const char* arg, int& count) {
  const char* end = arg + std::strlen(arg);
  int value = 0;
  auto r = std::from_chars(arg, end, value);
  if (r.ec == std::errc{} && r.ptr == end && value > 0) { count = value; return true; }
  std::fprintf(stderr, "--samples requires a positive integer\n");
  return false;
}

inline bool seedFlag(const char* arg, uint64_t& seed) {
  const char* end = arg + std::strlen(arg);
  uint64_t value = 0;
  auto r = std::from_chars(arg, end, value);
  if (r.ec == std::errc{} && r.ptr == end) { seed = value; return true; }
  std::fprintf(stderr, "--seed requires an unsigned integer\n");
  return false;
}

inline bool seedsFlag(const char* arg, std::vector<uint64_t>& seeds) {
  std::vector<uint64_t> list;
  const char* end = arg + std::strlen(arg);
  for (;;) {
    uint64_t value = 0;
    auto r = std::from_chars(arg, end, value);
    if (r.ec != std::errc{} || (r.ptr != end && *r.ptr != ',')) {
      std::fprintf(stderr, "--seeds requires a comma-separated list of unsigned integers\n");
      return false;
    }
    list.push_back(value);
    if (r.ptr == end) { seeds = std::move(list); return true; }
    arg = r.ptr + 1;
  }
}

// --seed=N with an upper bound of the caller's (rfd4p keeps an int seed): the same strict reading, then the bound
inline bool seedFlag(const char* arg, uint64_t& seed, uint64_t most) {
  uint64_t value = 0;
  if (!seedFlag(arg, value)) return false;
  if (value > most) {
    std::fprintf(stderr, "--seed takes at most %llu\n", (unsigned long long)most);
    return false;
  }
  seed = value;
  return true;
}

// --samples=N with an upper bound of the caller's (ef2 takes 1 to 64): the same strict reading, then the bound in the
// sentence ef2 has always given
inline bool samplesFlag(const char* arg, int& count, int most) {
  int value = 0;
  if (!samplesFlag(arg, value)) return false;
  if (value > most) { std::fprintf(stderr, "--samples=N takes 1 <= N <= %d\n", most); return false; }
  count = value;
  return true;
}

// --name=N for any other integer flag (--recycles, --steps, --passes, --designs, ...): the whole string a decimal integer
// in int range, an optional sign before it (as atoi took "+3" and "-1"), nothing else - "abc", "1.5", "3x", "", " 3" and
// a value past INT_MAX are refused, where atoi read them as 0, 1, 3, 0, 3 and an overflow. A value it takes is the value
// atoi gave, so what a flag MEANS (a range check after it, --designs=0) is the caller's, unchanged.
inline bool intValue(const char* arg, int& out) {
  const char* end = arg + std::strlen(arg);
  if (*arg == '+' && arg[1] >= '0' && arg[1] <= '9') ++arg;
  int value = 0;
  auto r = std::from_chars(arg, end, value);
  if (r.ec != std::errc{} || r.ptr != end) return false;
  out = value;
  return true;
}
inline bool intFlag(const char* name, const char* arg, int& out) {
  if (intValue(arg, out)) return true;
  std::fprintf(stderr, "%s requires an integer, not '%s'\n", name, arg);
  return false;
}

// --name=X for a real-valued flag (--tolerance, --memory, --sigma-max, --step-scale, ...): a finite decimal number, the
// whole string - digits with an optional sign, point and exponent; "abc", "1.5x", "", " 1", hex, inf and nan are
// refused, where atof read them as 0, 1.5, 0, 1 and the rest as given. A value it takes is atof's.
inline bool numberValue(const char* arg, double& out) {
  if (!*arg) return false;
  for (const char* p = arg; *p; ++p)
    if (!((*p >= '0' && *p <= '9') || *p == '.' || *p == '+' || *p == '-' || *p == 'e' || *p == 'E')) return false;
  if (*arg != '+' && *arg != '-' && *arg != '.' && (*arg < '0' || *arg > '9')) return false;
  char* end = nullptr;
  const double value = std::strtod(arg, &end);
  if (end == arg || *end || !std::isfinite(value)) return false;
  out = value;
  return true;
}
inline bool numberFlag(const char* name, const char* arg, double& out) {
  if (numberValue(arg, out)) return true;
  std::fprintf(stderr, "%s requires a number, not '%s'\n", name, arg);
  return false;
}
inline bool numberFlag(const char* name, const char* arg, float& out) {
  double value = 0;
  if (!numberFlag(name, arg, value)) return false;
  out = (float)value;
  return true;
}

// --name=a,b,c: a comma-separated list of integers, each as intFlag reads one, no empty item
inline bool intListFlag(const char* name, const char* arg, std::vector<int>& out) {
  std::vector<int> list;
  const char* p = arg;
  for (;;) {
    const char* comma = std::strchr(p, ',');
    std::string item = comma ? std::string(p, comma) : std::string(p);
    int value = 0;
    if (!intValue(item.c_str(), value)) {
      std::fprintf(stderr, "%s requires a comma-separated list of integers, not '%s'\n", name, arg);
      return false;
    }
    list.push_back(value);
    if (!comma) break;
    p = comma + 1;
  }
  out = std::move(list);
  return true;
}

}  // namespace lf
