/**
 * File:    utils.cc
 *
 * Date:    10.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "milaps/utils.h"

using namespace milaps;

auto gen = MakeRandomGenerator();

RandomGenerator &milaps::RandGen() {
  return gen;
}

void milaps::SeedRandomGenerator(const long &seed) {
  gen = MakeRandomGenerator(seed);
}

int milaps::RandomAmongAvailable(int available_count, const std::vector<bool> &available) {
  auto r = UniformIntDistribution<int>(0, available_count - 1)(gen);
  for (int i = 0; i < available.size(); ++i) if (available[i]) if (r-- == 0) return i;
  return -1;
}
