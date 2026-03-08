/**
 * File:    tdp.h
 *
 * Date:    07.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_SOLUTIONS_TDP_H_
#define MLP_SOLUTIONS_TDP_H_

#include "milaps/solution.h"

namespace milaps::solutions {

static constexpr const char *kNameTDP = "TDP";

class Tdp : public Solution {
 public:

  explicit Tdp(
      const Instance &instance,
      const std::string &name = kNameTDP
  ) : Solution(instance, name),
      first_(instance.n, kInvalidParam),
      delta_(instance.n, kInvalidParam) {
  }

  void Clear() override;

  Solution &Clone(const Solution &sol) override;

  void UpdateStructures() override;

  [[nodiscard]] Param ComputeCost(Index m) const override;

  [[nodiscard]] Solution *New() const override { return new Tdp(*inst_ptr_, neighbors_shared_, name()); }

  [[nodiscard]] Param Op2OptImpPos(Index i, Index j) const override;

  [[nodiscard]] Param Op2StringImpPos(Index i, Index j, Index x, Index y) const override;

  [[nodiscard]] Param Op2PointImpPos(Index i, Index j) const override;

  [[nodiscard]] Param Op1PointImpPos(Index i, Index j) const override;

  void SortNeighbors() override;

 protected:

  Tdp(
      const Instance &instance,
      NeighborsSharedPtr neighbors_shared,
      const std::string &name = kNameTDP
  ) : Solution(instance, std::move(neighbors_shared), name),
      first_(instance.n, kInvalidParam),
      delta_(instance.n, kInvalidParam) {
  }

  std::vector<Param> first_;
  std::vector<Param> delta_;

};

}

#endif //MLP_SOLUTIONS_TDP_H_
