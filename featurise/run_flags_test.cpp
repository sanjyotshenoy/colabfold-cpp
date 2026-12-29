// c++ -std=c++17 -O2 featurise/run_flags_test.cpp -o /tmp/run_flags_test && /tmp/run_flags_test
// run_flags.h: --samples, --seed and --seeds (and every other numeric flag: intFlag, numberFlag, intListFlag), read strictly - every malformed value colabfold-cuda #95 lists is refused
// with its sentence and leaves the caller's value as it was, and a valid one reads exactly.
#include "run_flags.h"
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <unistd.h>
using namespace lf;

// what a call wrote to stderr
template <class F> static std::string stderrOf(F call) {
  std::fflush(stderr);
  FILE* tmp = std::tmpfile();
  const int saved = dup(fileno(stderr));
  dup2(fileno(tmp), fileno(stderr));
  call();
  std::fflush(stderr);
  dup2(saved, fileno(stderr));
  close(saved);
  std::string text;
  std::rewind(tmp);
  for (int c; (c = std::fgetc(tmp)) != EOF;) text.push_back((char)c);
  std::fclose(tmp);
  return text;
}

int main() {
  // valid
  int n = 0;
  assert(samplesFlag("1", n) && n == 1);
  assert(samplesFlag("25", n) && n == 25);
  assert(samplesFlag("2147483647", n) && n == 2147483647);
  uint64_t s = 1;
  assert(seedFlag("0", s) && s == 0);
  assert(seedFlag("42", s) && s == 42);
  assert(seedFlag("4294967338", s) && s == 4294967338ull);
  assert(seedFlag("18446744073709551615", s) && s == 18446744073709551615ull);
  std::vector<uint64_t> v;
  assert(seedsFlag("7", v) && v == std::vector<uint64_t>({7}));
  assert(seedsFlag("0,7", v) && v == std::vector<uint64_t>({0, 7}));
  assert(seedsFlag("3,3,18446744073709551615", v) && v == std::vector<uint64_t>({3, 3, 18446744073709551615ull}));
  assert(samplesFlag("64", n, 64) && n == 64);

  // invalid: refused with the sentence, the value untouched
  for (const char* bad : {"", "0", "-1", "+2", " 2", "2 ", "999999999999", "2x", "0x2", "1.5"}) {
    n = 5;
    bool ok = true;
    std::string err = stderrOf([&] { ok = samplesFlag(bad, n); });
    assert(!ok && n == 5 && err == "--samples requires a positive integer\n");
  }
  for (const char* bad : {"", "-1", "+7", " 7", "7 ", "18446744073709551616", "7x", "0x7", "7,8"}) {
    s = 5;
    bool ok = true;
    std::string err = stderrOf([&] { ok = seedFlag(bad, s); });
    assert(!ok && s == 5 && err == "--seed requires an unsigned integer\n");
  }
  for (const char* bad : {"2,,3", "", ",2", "2,", "-1", "2,+3", "2, 3", "18446744073709551616", "2,x", ","}) {
    v = {5};
    bool ok = true;
    std::string err = stderrOf([&] { ok = seedsFlag(bad, v); });
    assert(!ok && v == std::vector<uint64_t>({5}) && err == "--seeds requires a comma-separated list of unsigned integers\n");
  }
  n = 5;
  bool ok = true;
  std::string err = stderrOf([&] { ok = samplesFlag("65", n, 64); });
  assert(!ok && n == 5 && err == "--samples=N takes 1 <= N <= 64\n");
  err = stderrOf([&] { ok = samplesFlag("0", n, 64); });
  assert(!ok && n == 5 && err == "--samples requires a positive integer\n");
  s = 5;
  assert(seedFlag("2147483647", s, 2147483647) && s == 2147483647);
  err = stderrOf([&] { ok = seedFlag("2147483648", s, 2147483647); });
  assert(!ok && s == 2147483647 && err == "--seed takes at most 2147483647\n");
  err = stderrOf([&] { ok = seedFlag("-1", s, 2147483647); });
  assert(!ok && err == "--seed requires an unsigned integer\n");
  // intFlag: what atoi gave for every valid integer, a refusal for the rest
  for (auto [text, want] : std::vector<std::pair<const char*, int>>{{"0", 0}, {"3", 3}, {"+3", 3}, {"-1", -1}, {"007", 7},
                                                                     {"2147483647", 2147483647}, {"-2147483648", -2147483647 - 1}}) {
    int got = 99;
    assert(intFlag("--recycles", text, got) && got == want && got == atoi(text));
  }
  for (const char* bad : {"", "abc", "1.5", "3x", " 3", "3 ", "2147483648", "-2147483649", "0x3", "+", "-", "++3", "+-3", "1e3"}) {
    int got = 5;
    bool ok = true;
    std::string err = stderrOf([&] { ok = intFlag("--recycles", bad, got); });
    assert(!ok && got == 5 && err == std::string("--recycles requires an integer, not '") + bad + "'\n");
  }
  // numberFlag: what atof gave for every valid decimal, a refusal for the rest
  for (const char* text : {"0", "1", "0.5", ".5", "5.", "+0.25", "-3", "1e3", "2.5E-2", "160"}) {
    double got = 99;
    assert(numberFlag("--memory", text, got) && got == atof(text));
    float f = 99;
    assert(numberFlag("--sigma-max", text, f) && f == (float)atof(text));
  }
  for (const char* bad : {"", "abc", "1.5x", " 1", "1 ", "0x10", "inf", "nan", "1e999", "e3", "1,5", "--1"}) {
    double got = 5;
    bool ok = true;
    std::string err = stderrOf([&] { ok = numberFlag("--memory", bad, got); });
    assert(!ok && got == 5 && err == std::string("--memory requires a number, not '") + bad + "'\n");
  }
  // intListFlag
  std::vector<int> list;
  assert(intListFlag("--chain-breaks", "10", list) && list == std::vector<int>({10}));
  assert(intListFlag("--chain-breaks", "10,25,+3", list) && list == std::vector<int>({10, 25, 3}));
  for (const char* bad : {"", "10,", ",10", "10,,25", "10;25", "10, 25", "x"}) {
    list = {5};
    bool ok = true;
    std::string err = stderrOf([&] { ok = intListFlag("--chain-breaks", bad, list); });
    assert(!ok && list == std::vector<int>({5}) && err == std::string("--chain-breaks requires a comma-separated list of integers, not '") + bad + "'\n");
  }
  std::printf("run_flags: ok\n");
  return 0;
}
