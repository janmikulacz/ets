/**
 * File:    agsp.h
 *
 * Date:    11.11.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_SOLUTIONS_AGSP_H_
#define MLP_SOLUTIONS_AGSP_H_

#include "gsp.h"

namespace milaps::solutions {

static constexpr const char *kNameAGSP = "AGSP";

class Agsp : public Gsp {
 public:

  explicit Agsp(
      const Instance &instance,
      const std::string &name = kNameAGSP
  ) : Gsp(instance, name),
      psi_(instance.n, kInvalidParam) {
  }

  void Clear() override;

  Solution &Clone(const Solution &sol) override;

  void UpdateStructures() override;

  [[nodiscard]] Param ComputeCost(Index m) const override;

  [[nodiscard]] Solution *New() const override { return new Agsp(*inst_ptr_, neighbors_shared_, name()); }

  [[nodiscard]] Param Op2OptImpPos(Index i, Index j) const override;

  [[nodiscard]] Param Op2StringImpPos(Index i, Index j, Index x, Index y) const override;

  [[nodiscard]] Param Op2PointImpPos(Index i, Index j) const override;

  [[nodiscard]] Param Op1PointImpPos(Index j, Index i) const override;

 protected:

  Agsp(
      const Instance &instance,
      NeighborsSharedPtr neighbors_shared,
      const std::string &name = kNameAGSP
  ) : Gsp(instance, std::move(neighbors_shared), name),
      psi_(instance.n, kInvalidParam) {
  }

  [[nodiscard]] const auto &Theta(Index i, Index j, Index k) const {
    return (i == -1) ? inst_ptr_->c3[0][0][seq_[k]] : inst_ptr_->c3[seq_[i]][seq_[j]][seq_[k]];
  }

  [[nodiscard]] auto Xi(Index i, Index j, Index k) const {
    return Theta(i, j, k) + inst_ptr_->c2[seq_[j]][seq_[k]];
  }

  std::vector<Param> psi_;

};

}

#endif //MLP_SOLUTIONS_AGSP_H_
