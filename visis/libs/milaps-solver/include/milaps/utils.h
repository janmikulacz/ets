/**
 * File:    utils.h
 *
 * Date:    05.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_UTILS_H_
#define MLP_UTILS_H_

#include <ctime>
#include <chrono>

#include <boost/algorithm/string.hpp>
#include <random>

#include "milaps/structures.h"

namespace milaps {

namespace time = std::chrono;
using Clock = time::high_resolution_clock;
using TimePoint = time::high_resolution_clock::time_point;

using RandomGenerator = std::mt19937;

template<typename T>
using UniformIntDistribution = std::uniform_int_distribution<T>;

template<typename T>
using UniformRealDistribution = std::uniform_real_distribution<T>;

enum ExitCode : int {
  kSuccess = 0,
  kFailure = 1
};

class SimpleClock {
 public:

  SimpleClock() : start_(SimpleClock::Now()) {}

  void Pause();

  void Unpause();

  void Restart();

  [[nodiscard]] double TimeInSeconds() const;

  [[nodiscard]] static TimePoint Now() noexcept { return Clock::now(); }

 private:

  bool is_running_ = true;
  double time_in_seconds_ = 0.0;
  TimePoint start_;

};

inline std::string ToLower(const std::string &str) {
  return boost::algorithm::to_lower_copy(str);
}

inline auto MakeRandomGenerator(long seed = std::random_device{}()) noexcept {
  return std::mt19937(seed);
}

void SeedRandomGenerator(const long &seed);

template<typename Tp1, typename Alloc1, typename Tp2, typename Alloc2>
[[nodiscard]] std::vector<Tp1, Alloc1> SortBy(
    const std::vector<Tp1, Alloc1> &vin,
    const std::vector<Tp2, Alloc2> &keys) {
  std::vector<std::size_t> is;
  is.reserve(vin.size());
  for (__attribute__((unused)) auto &&unused : keys) is.push_back(is.size());
  std::sort(begin(is), end(is), [&](std::size_t l, std::size_t r) { return keys[l] < keys[r]; });
  std::vector<Tp1, Alloc1> r;
  r.reserve(vin.size());
  for (std::size_t i : is) r.push_back(vin[i]);
  return r;
}

RandomGenerator &RandGen();

int RandomAmongAvailable(int available_count, const std::vector<bool> &available);

inline void SimpleClock::Pause() {
  auto end = Clock::now();
  time_in_seconds_ += static_cast<double>(time::duration_cast<time::nanoseconds>(end - start_).count()) * 1e-9;
  is_running_ = false;
}

inline void SimpleClock::Unpause() {
  start_ = Clock::now();
  is_running_ = true;
}

inline void SimpleClock::Restart() {
  time_in_seconds_ = 0.0;
  start_ = Clock::now();
  is_running_ = true;
}

[[nodiscard]] inline double SimpleClock::TimeInSeconds() const {
  auto end = Clock::now();
  if (is_running_) {
    return time_in_seconds_ +
        static_cast<double>(time::duration_cast<time::nanoseconds>(end - start_).count()) * 1e-9;
  } else {
    return time_in_seconds_;
  }
}

}

#endif //MLP_UTILS_H_
