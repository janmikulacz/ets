/**
 * File:    structures.h
 *
 * Date:    05.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_STRUCTURES_H_
#define MLP_STRUCTURES_H_

#include <utility>
#include <vector>
#include <string>

namespace milaps {

using Param = long long;
using Index = int;
using Node = Index;

static constexpr auto kInvalidIndex = Index(-1);
static constexpr auto kInvalidNode = Node(-1);
static constexpr auto kMarkedNode = Node(-2);
static constexpr auto kInvalidParam = Param(-1);

struct Instance {

  unsigned long n = 0; // Number of nodes V.
  std::vector<Param> c1; // 1D costs (V -> Param).
  std::vector<Param> w1; // 1D weights (V -> Param).
  std::vector<std::vector<Param>> c2; // 2D costs (VxV -> Param).
  std::vector<std::vector<Param>> w2; // 2D weights (VxV -> Param).
  std::vector<std::vector<std::vector<Param>>> c3; // 3D costs (VxVxV -> Param).

  Instance() = default;

  explicit Instance(unsigned n)
      : n(n),
        c1(n, kInvalidParam),
        w1(n, kInvalidParam),
        c2(n, std::vector<Param>(n, kInvalidParam)),
        w2(n, std::vector<Param>(n, kInvalidParam)),
        c3(n, std::vector<std::vector<Param>>(n, std::vector<Param>(n, kInvalidParam))) {
    // Do nothing.
  }

};

}

#endif //MLP_STRUCTURES_H_
