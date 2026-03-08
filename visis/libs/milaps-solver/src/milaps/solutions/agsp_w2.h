/**
 * File:    agsp_w2.h
 *
 * Date:    08.11.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_SOLUTIONS_AGSP_W2_H_
#define MLP_SOLUTIONS_AGSP_W2_H_

#include "gsp_w2.h"

namespace milaps::solutions {

static constexpr const char *kNameAGSPw2 = "AGSPw2";

class AgspW2 : public GspW2 {
 public:

  explicit AgspW2(
      const Instance &instance,
      const std::string &name = kNameAGSPw2
  ) : GspW2(instance, name) {
  }

  void UpdateStructures() override;

  [[nodiscard]] Param ComputeCost(Index m) const override;

  [[nodiscard]] Solution *New() const override { return new AgspW2(*inst_ptr_, neighbors_shared_, name()); }

  [[nodiscard]] Param Op2OptImpPos(Index i, Index j) const override;

  [[nodiscard]] Param Op2StringImpPos(Index i, Index j, Index x, Index y) const override;

  [[nodiscard]] Param Op2PointImpPos(Index i, Index j) const override;

  [[nodiscard]] Param Op1PointImpPos(Index j, Index i) const override;

 protected:

  AgspW2(
      const Instance &instance,
      NeighborsSharedPtr neighbors_shared,
      const std::string &name = kNameAGSPw2
  ) : GspW2(instance, std::move(neighbors_shared), name) {
  }

  [[nodiscard]] const auto &Theta(Index i, Index j, Index k) const {
    return (i == -1) ? inst_ptr_->c3[0][0][seq_[k]] : inst_ptr_->c3[seq_[i]][seq_[j]][seq_[k]];
  }

  [[nodiscard]] auto Xi(Index i, Index j, Index k) const {
    return Theta(i, j, k) + inst_ptr_->c2[seq_[j]][seq_[k]];
  }

};

}

#endif //MLP_SOLUTIONS_AGSP_W2_H_
