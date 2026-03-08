/**
 * File:    gsp_w2.h
 *
 * Date:    06.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_SOLUTIONS_GSP_W2_H_
#define MLP_SOLUTIONS_GSP_W2_H_

#include "gsp.h"

namespace milaps::solutions {

static constexpr const char *kNameGSPw2 = "GSPw2";

class GspW2 : public Gsp {
 public:

  explicit GspW2(
      const Instance &instance,
      const std::string &name = kNameGSPw2
  ) : Gsp(instance, name),
      w_d_(instance.n, kInvalidParam) {
  }

  void Clear() override;

  Solution &Clone(const Solution &sol) override;

  void UpdateStructures() override;

  [[nodiscard]] Param ComputeCost(Index m) const override;

  [[nodiscard]] Solution *New() const override { return new GspW2(*inst_ptr_, neighbors_shared_, name()); }

  [[nodiscard]] Param Op2OptImpPos(Index i, Index j) const override;

  [[nodiscard]] Param Op2StringImpPos(Index i, Index j, Index x, Index y) const override;

  [[nodiscard]] Param Op2PointImpPos(Index i, Index j) const override;

  [[nodiscard]] Param Op1PointImpPos(Index i, Index j) const override;

  void SortNeighbors() override;

 protected:

  GspW2(
      const Instance &instance,
      NeighborsSharedPtr neighbors_shared,
      const std::string &name = kNameGSPw2
  ) : Gsp(instance, std::move(neighbors_shared), name),
      w_d_(instance.n, kInvalidParam) {
  }

  std::vector<Param> w_d_;

};

}

#endif //MLP_SOLUTIONS_GSP_W2_H_
