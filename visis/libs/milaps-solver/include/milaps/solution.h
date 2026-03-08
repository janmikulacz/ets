/**
 * File:    solution.h
 *
 * Date:    06.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_SOLUTION_H_
#define MLP_SOLUTION_H_

#include "milaps/structures.h"

#include <string>
#include <memory>
#include <ostream>
#include <algorithm>

namespace milaps {

using Neighbors = std::vector<std::vector<Index>>;
using NeighborsSharedPtr = std::shared_ptr<Neighbors>;

class Solution {
 public:

  /// --------------------------------------------------------------------------------------------------------
  /// Public constructors + destructor
  /// --------------------------------------------------------------------------------------------------------

  Solution(const Solution &sol) = default;

  Solution(Solution &&sol) = default;

  Solution &operator=(const Solution &sol) = default;

  Solution &operator=(Solution &&sol) = default;

  virtual ~Solution() = default;

  /// --------------------------------------------------------------------------------------------------------
  /// Trivial getters / setters
  /// --------------------------------------------------------------------------------------------------------

  [[nodiscard]] const auto &instance() const { return *inst_ptr_; }

  [[nodiscard]] const auto &n() const { return inst_ptr_->n; }

  [[nodiscard]] const auto &name() const { return name_; }

  [[nodiscard]] const auto &sequence() const { return seq_; }

  [[nodiscard]] const auto &neighbors() const { return *neighbors_shared_; }

  [[nodiscard]] const auto &at(Index pos) const { return seq_[pos]; }

  [[nodiscard]] const auto &pos(Node node) const { return seq_inv_[node]; }

  [[nodiscard]] const auto &operator[](Index pos) const { return at(pos); }

  void set(Index pos, Node node) { seq_inv_[seq_[pos] = node] = pos; }

  friend std::ostream &operator<<(std::ostream &os, const Solution &sol) { return os << sol.ToString(); }

  /// --------------------------------------------------------------------------------------------------------
  /// Utils
  /// --------------------------------------------------------------------------------------------------------

  virtual Solution *Init();

  virtual void Clear();

  virtual Solution &Clone(const Solution &sol);

  void ShuffleRandomly();

  [[nodiscard]] virtual std::string ToString() const;

  [[nodiscard]] virtual bool CheckValidity() const { return CheckValidity(false); }

  [[nodiscard]] virtual bool CheckValidity(bool checkInverse) const;

  virtual void UpdateStructures() = 0;

  [[nodiscard]] auto ComputeCost() const { return ComputeCost(n() - 1); }

  [[nodiscard]] virtual Param ComputeCost(Index m) const = 0;

  /// --------------------------------------------------------------------------------------------------------
  /// Pseudo-constructors
  /// --------------------------------------------------------------------------------------------------------

  [[nodiscard]] std::unique_ptr<Solution> NewUniqueClone() const { return std::unique_ptr<Solution>(NewClone()); }

  [[nodiscard]] virtual std::unique_ptr<Solution> NewUnique() const { return std::unique_ptr<Solution>(New()); }

  [[nodiscard]] virtual Solution *NewClone() const { return &New()->Clone(*this); }

  [[nodiscard]] virtual Solution *New() const = 0;

  /// --------------------------------------------------------------------------------------------------------
  /// Operator - Two-opt
  /// --------------------------------------------------------------------------------------------------------

  void Op2OptMove(Node u, Node v) { Op2OptMovePos(seq_inv_[u], seq_inv_[v]); }

  [[nodiscard]] Param Op2OptImp(Node u, Node v) const { return Op2OptImpPos(seq_inv_[u], seq_inv_[v]); }

  void Op2OptMovePos(Index i, Index j);

  [[nodiscard]] virtual Param Op2OptImpPos(Index i, Index j) const = 0;

  /// --------------------------------------------------------------------------------------------------------
  /// Operator - Two-string
  /// --------------------------------------------------------------------------------------------------------

  void Op2StringMove(Node u, Node v, Index x, Index y) { Op2StringMovePos(seq_inv_[u], seq_inv_[v], x, y); }

  [[nodiscard]] Param Op2StringImp(Node u, Node v, Index x, Index y) const {
    return Op2StringImpPos(seq_inv_[u], seq_inv_[v], x, y);
  }

  void Op2StringMovePos(Index i, Index j, Index x, Index y);

  [[nodiscard]] virtual Param Op2StringImpPos(Index i, Index j, Index x, Index y) const = 0;

  /// --------------------------------------------------------------------------------------------------------
  /// Operator - Two-point (swap)
  /// --------------------------------------------------------------------------------------------------------

  void Op2PointMove(Node u, Node v) { Op2PointMovePos(seq_inv_[u], seq_inv_[v]); }

  [[nodiscard]] Param Op2PointImp(Node u, Node v) const { return Op2PointImpPos(seq_inv_[u], seq_inv_[v]); }

  void Op2PointMovePos(Index i, Index j);

  [[nodiscard]] virtual Param Op2PointImpPos(Index i, Index j) const = 0;

  /// --------------------------------------------------------------------------------------------------------
  /// Operator - One-point (insert)
  /// --------------------------------------------------------------------------------------------------------

  void Op1PointMove(Node u, Node v) { Op1PointMovePos(seq_inv_[u], seq_inv_[v]); }

  [[nodiscard]] Param Op1PointImp(Node u, Node v) const { return Op1PointImpPos(seq_inv_[u], seq_inv_[v]); }

  void Op1PointMovePos(Index i, Index j);

  [[nodiscard]] virtual Param Op1PointImpPos(Index i, Index j) const = 0;

 protected:

  /// --------------------------------------------------------------------------------------------------------
  /// Protected constructors
  /// --------------------------------------------------------------------------------------------------------

  explicit Solution(const Instance &instance, std::string name = "unknown");

  explicit Solution(const Instance &instance, NeighborsSharedPtr neighbors_shared, std::string name = "unknown");

  /// --------------------------------------------------------------------------------------------------------
  /// Protected functions
  /// --------------------------------------------------------------------------------------------------------

  template<typename T>
  void SortNeighborsTemplate(T (*func)(const Instance &inst, Index i, Index j));

  virtual void SortNeighbors() = 0;

  /// --------------------------------------------------------------------------------------------------------
  /// Protected variables
  /// --------------------------------------------------------------------------------------------------------

  const Instance *inst_ptr_;

  bool is_initialized_ = false;
  NeighborsSharedPtr neighbors_shared_;

  std::vector<Node> seq_;
  std::vector<Index> seq_inv_;

 private:

  /// --------------------------------------------------------------------------------------------------------
  /// Private variables
  /// --------------------------------------------------------------------------------------------------------

  std::string name_;

};

/// --------------------------------------------------------------------------------------------------------
/// Bottom header implementation: larger template (lines >= 1) or inline (1 <= lines <= 10) functions
/// --------------------------------------------------------------------------------------------------------

template<typename T>
void Solution::SortNeighborsTemplate(T (*func)(const Instance &inst, Index i, Index j)) {
  const auto &n = neighbors_shared_->size();
  for (Index i = 0; i < n; i++) {
    std::vector<std::pair<T, Index>> aux(n - 1);
    int count = 0;
    for (Index j = 0; j < n; j++) {
      if (i == j) continue;
      aux[count] = std::make_pair(func(*inst_ptr_, i, j), j);
      ++count;
    }
    std::sort(aux.begin(), aux.end());
    for (Index j = 0; j < n - 1; j++) {
      neighbors_shared_->operator[](i)[j] = aux[j].second;
    }
  }
}

}

#endif //MLP_SOLUTION_H_
