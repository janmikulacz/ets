/**
 * File:    solution.cc
 *
 * Date:    06.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "milaps/solution.h"

#include <utility>
#include <sstream>

#include "milaps/utils.h"
#include "milaps/log.h"

using namespace milaps;

NeighborsSharedPtr InitNeighbors(const unsigned long &n) {
  return std::make_shared<Neighbors>(n, std::vector<Index>((n > 0) ? n - 1 : 0, kInvalidIndex));
}

milaps::Solution::Solution(const Instance &instance, std::string name)
    : inst_ptr_(&instance),
      neighbors_shared_(InitNeighbors(instance.n)),
      seq_(instance.n, kInvalidNode),
      seq_inv_(instance.n, kInvalidIndex),
      name_(std::move(name)) {
  // Do nothing here.
}

Solution::Solution(const Instance &instance, NeighborsSharedPtr neighbors_shared, std::string name)
    : inst_ptr_(&instance),
      neighbors_shared_(std::move(neighbors_shared)),
      seq_(instance.n, kInvalidNode),
      seq_inv_(instance.n, kInvalidIndex),
      name_(std::move(name)) {
  // Do nothing here.
}

Solution *Solution::Init() {
  if (is_initialized_) LOGF_WRN("This solution is already initialized!");
  SortNeighbors();
  is_initialized_ = true;
  return this;
}

void Solution::Clear() {
  std::fill(seq_.begin(), seq_.end(), kInvalidNode);
  std::fill(seq_inv_.begin(), seq_inv_.end(), kInvalidIndex);
}

milaps::Solution &Solution::Clone(const Solution &sol) {
  inst_ptr_ = sol.inst_ptr_;
  is_initialized_ = sol.is_initialized_;
  neighbors_shared_ = sol.neighbors_shared_;
  seq_.assign(sol.seq_.begin(), sol.seq_.end());
  seq_inv_.assign(sol.seq_inv_.begin(), sol.seq_inv_.end());
  name_ = sol.name_;
  return *this;
}

void Solution::ShuffleRandomly() {
  std::shuffle(seq_.begin() + 1, seq_.end(), RandGen());
  // Update inverse.
  for (Index i = 0; i < n(); ++i) seq_inv_[seq_[i]] = i;
  UpdateStructures();
}

std::string Solution::ToString() const {
  std::stringstream ss;
  ss << "[" << name_ << "] ";
  for (unsigned i = 0; i < n(); i++) {
    ss << seq_[i] << ((i == n() - 1) ? "" : " ");
  }
  return ss.str();
}

bool Solution::CheckValidity(bool checkInverse) const {
  const auto &n = inst_ptr_->n;
  // Check if the sequence has correct size and does not contain invalid flag.
  if (seq_.size() != n || std::count(seq_.begin(), seq_.end(), kInvalidNode)) {
    // Return false if no.
    LOGF_WRN("The solution has incorrect size or contains invalid flag.");
    return false;
  }
  // Check if vertex 0 is on the first position.
  if (seq_[0] != 0) {
    // Return false if no.
    LOGF_WRN("The first vertex of the solution is not zero.");
    return false;
  }
  // Check if no vertex repeats in the sequence.
  std::vector<bool> check(n, false);
  for (Index i = 0; i < n; ++i) {
    if (check[seq_[i]]) {
      // Return false if yes.
      LOGF_WRN("The solution contains repetitive vertices.");
      return false;
    }
    check[seq_[i]] = true;
  }
  // Check if all vertices are present.
  auto all = true;
  for (Index i = 0; i < n; ++i) {
    all *= check[i];
    if (!all) {
      // Return false if no.
      LOGF_WRN("Not all vertices are present in the solution.");
      return false;
    }
  }
  if (checkInverse) {
    // Check if the inverse sequence has correct size and does not contain invalid flag.
    if (seq_inv_.size() != n || std::count(seq_inv_.begin(), seq_inv_.end(), kInvalidIndex)) {
      // Return false if no.
      LOGF_WRN("The solution's inverse sequence has incorrect size or contains invalid flag.");
      return false;
    }
    // Check if seq_inv_ is inverse of seq_.
    for (Index i = 0; i < n; ++i) {
      if (i != seq_inv_[seq_[i]]) {
        // Return false if no.
        LOGF_WRN("The solution's inverse sequence is incorrect.");
        return false;
      }
    }
  }
  // Return true.
  return true;
}

void Solution::Op2OptMovePos(Index i, Index j) {
  assert(0 < i && i + 1 < n() && i < j && j < n());
  // Reverse the order of the elements in the range [first, last), i.e., [i, j + 1), i.e., [i, j].
  std::reverse(seq_.begin() + i, seq_.begin() + j + 1);
  // Update inverse.
  for (auto k = i; k <= j; ++k) seq_inv_[seq_[k]] = k;
  UpdateStructures();
}

void Solution::Op2StringMovePos(Index i, Index j, Index x, Index y) {
  assert(0 <= x && x + 1 < n() && 0 <= y && y + 1 < n() && x + y < n());
  assert(0 <= i && i + x < n() && 0 <= j && j + y < n() && (j - i >= x || i - j >= y));
  if ((x == 0 || y == 0) && i == j) return;
  // If (j < i) -> swap (i and j) and (X and y).
  if (j < i) {
    Op2StringMovePos(j, i, y, x);
  } else {
    // This will be string (i + 1, ..., i + X) of the original sequence.
    std::vector<Node> aux_i_plus_1_to_i_plus_x(seq_.begin() + i + 1, seq_.begin() + i + x + 1);
    // This will be string (i + x + 1, ..., j) of the original sequence.
    std::vector<Node> aux_i_plus_x_plus_1_to_j(seq_.begin() + i + x + 1, seq_.begin() + j + 1);
    // This will be string (j + 1, ..., j + y) of the original sequence.
    std::vector<Node> aux_j_plus_1_to_j_plus_y(seq_.begin() + j + 1, seq_.begin() + j + y + 1);
    // Update sequence.
    std::copy(aux_j_plus_1_to_j_plus_y.begin(), aux_j_plus_1_to_j_plus_y.end(), seq_.begin() + i + 1);
    std::copy(aux_i_plus_x_plus_1_to_j.begin(), aux_i_plus_x_plus_1_to_j.end(), seq_.begin() + i + y + 1);
    std::copy(aux_i_plus_1_to_i_plus_x.begin(), aux_i_plus_1_to_i_plus_x.end(), seq_.begin() + j + y - x + 1);
    // Update inverse.
    for (Index k = i + 1; k <= j + y; k++) seq_inv_[seq_[k]] = k;
    // Update structures.
    UpdateStructures();
  }
}

void Solution::Op2PointMovePos(Index i, Index j) {
  assert(0 <= i && i + 1 < n() && 0 <= j && j + 1 < n() && i != j);
  auto &u = seq_[i + 1];
  auto &v = seq_[j + 1];
  std::swap(u, v);
  std::swap(seq_inv_[u], seq_inv_[v]);
  UpdateStructures();
}

void Solution::Op1PointMovePos(Index i, Index j) {
  assert(0 <= i && i < n() && 0 <= j && j + 1 < n() && (j - i >= 0 || i - j >= 1));
  if (i == j) return;
  if (i < j) {
    // This will be string (i + 1, ..., j) of the original path.
    std::vector<Node> aux_i_plus_1_to_j(seq_.begin() + i + 1, seq_.begin() + j + 1);
    // Update path.
    seq_[i + 1] = seq_[j + 1];
    std::copy(aux_i_plus_1_to_j.begin(), aux_i_plus_1_to_j.end(), seq_.begin() + i + 2);
    // Update inverse.
    for (Index k = i + 1; k <= j + 1; k++) seq_inv_[seq_[k]] = k;
  } else {
    auto aux_j_plus_1 = seq_[j + 1];
    // This will be string (j + Y + 1, ..., i) of the original path.
    std::vector<Node> aux_j_plus_y_plus_1_to_i(seq_.begin() + j + 2, seq_.begin() + i + 1);
    // Update path.
    std::copy(aux_j_plus_y_plus_1_to_i.begin(), aux_j_plus_y_plus_1_to_i.end(), seq_.begin() + j + 1);
    seq_[i] = aux_j_plus_1;
    // Update inverse.
    for (Index k = j; k <= i; k++) seq_inv_[seq_[k]] = k;
  }
  // Update structures.
  UpdateStructures();
}
