/**
 * File:    gsp.h
 *
 * Date:    06.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_SOLUTIONS_GSP_H_
#define MLP_SOLUTIONS_GSP_H_

#include "tdp.h"

namespace milaps::solutions {

static constexpr const char *kNameGSP = "GSP";

class Gsp : public Tdp {
 public:

  explicit Gsp(
      const Instance &instance,
      const std::string &name = kNameGSP
  ) : Tdp(instance, name),
      gamma_(instance.n, kInvalidParam),
      w_delta_(instance.n, kInvalidParam) {
  }

  void Clear() override;

  Solution &Clone(const Solution &sol) override;

  void UpdateStructures() override;

  [[nodiscard]] Param ComputeCost(Index m) const override;

  [[nodiscard]] Solution *New() const override { return new Gsp(*inst_ptr_, neighbors_shared_, name()); }

  [[nodiscard]] Param Op2OptImpPos(Index i, Index j) const override;

  [[nodiscard]] Param Op2StringImpPos(Index i, Index j, Index x, Index y) const override;

  [[nodiscard]] Param Op2PointImpPos(Index i, Index j) const override;

  [[nodiscard]] Param Op1PointImpPos(Index i, Index j) const override;

  void SortNeighbors() override;

 protected:

  Gsp(
      const Instance &instance,
      NeighborsSharedPtr neighbors_shared,
      const std::string &name = kNameGSP)
      : Tdp(instance, std::move(neighbors_shared), name),
        gamma_(instance.n, kInvalidParam),
        w_delta_(instance.n, kInvalidParam) {
  }

  std::vector<Param> gamma_;
  std::vector<Param> w_delta_;

};

}

#endif //MLP_SOLUTIONS_GSP_H_
