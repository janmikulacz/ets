/**
 * File:    tdp.cc
 *
 * Date:    07.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "tdp.h"

#include <algorithm>
#include <cassert>

using namespace milaps;

void solutions::Tdp::Clear() {
  std::fill(first_.begin(), first_.end(), kInvalidParam);
  std::fill(delta_.begin(), delta_.end(), kInvalidParam);
  Solution::Clear();
}

Solution &solutions::Tdp::Clone(const Solution &sol) {
  const auto sol_this_class = dynamic_cast<const solutions::Tdp *>(&sol);
  if (sol_this_class) {
    first_.assign(sol_this_class->first_.begin(), sol_this_class->first_.end());
    delta_.assign(sol_this_class->delta_.begin(), sol_this_class->delta_.end());
  }
  return Solution::Clone(sol);
}

void solutions::Tdp::UpdateStructures() {
  const auto &n = inst_ptr_->n;
  const auto &d = inst_ptr_->c2;
  delta_[0] = Param(0);
  first_[0] = Param(0);
  for (Index i = 1; i < n; ++i) {
    delta_[i] = delta_[i - 1] + d[seq_[i - 1]][seq_[i]];
    first_[i] = first_[i - 1] + delta_[i];
  }
}

void solutions::Tdp::SortNeighbors() {
  auto fun = [](const Instance &inst, Index i, Index j) { return inst.c2[i][j]; };
  Solution::SortNeighborsTemplate<Param>(fun);
}

Param solutions::Tdp::ComputeCost(Index m) const {
  assert(0 < m && m < n());
  const auto &n = inst_ptr_->n;
  const auto &d = inst_ptr_->c2;
  auto cost = Param(0);
  for (Index i = 1; i <= m; ++i) cost += (n - 1 - i + 1) * d[seq_[i - 1]][seq_[i]];
  return cost;
}

Param solutions::Tdp::Op2OptImpPos(Index i, Index j) const {
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  const auto &d = inst_ptr_->c2;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  lambda += d[seq_[i - 1]][seq_[j]];
  imp += Param(2) * first_[i - 1] + (delta_[i - 1] + lambda + delta_[j]) * (j - i + 1);
  if (j + 1 < n) {
    lambda += -d[seq_[i - 1]][seq_[i]] + d[seq_[i]][seq_[j + 1]] - d[seq_[j]][seq_[j + 1]];
    imp += lambda * (n - j - 1) - Param(2) * first_[j];
  } else imp -= Param(2) * first_[n - 1];
  return imp;
}

Param solutions::Tdp::Op2StringImpPos(Index i, Index j, Index x, Index y) const {
  // If (j < i) -> swap (i and j) and (x and y).
  if (j < i) return Op2StringImpPos(j, i, y, x);
  // When to return zero.
  if ((!x && (!y || i == j)) || (!y && (i == j - x || i == j))) return Param(0);
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  const auto &d = inst_ptr_->c2;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  // (i - 1, i, j + 1)
  if (y != 0) {
    lambda += delta_[i] + d[seq_[i]][seq_[j + 1]];
    imp += lambda - delta_[j + 1];
  }
  // (i, j + 1, j + 2)
  if (y > 1) {
    lambda += d[seq_[j + 1]][seq_[j + 2]] - delta_[j + 2];
    imp += lambda * (y - 1);
  }
  // (j + y - 1, j + y, i + x + 1)
  if (i + x != j) {
    if (y == 0) lambda += delta_[i] + d[seq_[i]][seq_[i + x + 1]];
    else if (y == 1) lambda += d[seq_[j + y]][seq_[i + x + 1]];
    else lambda += delta_[j + y] + d[seq_[j + y]][seq_[i + x + 1]];
    imp += lambda - delta_[i + x + 1];
  }
  // (j + y, i + x + 1, i + x + 2)
  if (i + x + 1 < j) {
    lambda += d[seq_[i + x + 1]][seq_[i + x + 2]] - delta_[i + x + 2];
    imp += lambda * (j - i - x - 1);
  }
  // (j - 1, j, i + 1)
  if (x != 0) {
    if (i + x == j) {
      lambda += d[seq_[j + y]][seq_[i + 1]];
      if (y != 1) lambda += delta_[j + y];
    } else {
      lambda += d[seq_[j]][seq_[i + 1]];
      if (i + x + 1 != j) lambda += delta_[j];
    }
    imp += lambda - delta_[i + 1];
  }
  // (j, i + 1, i + 2)
  if (x > 1) {
    lambda += d[seq_[i + 1]][seq_[i + 2]] - delta_[i + 2];
    imp += lambda * (i + x - i - 1);
  }
  // (i + x - 1, i + x, j + y + 1)
  if (j + y != n - 1) {
    if (x == 0) {
      lambda += d[seq_[j]][seq_[j + y + 1]];
      if (i + x + 1 != j) lambda += delta_[j];
    } else {
      lambda += d[seq_[i + x]][seq_[j + y + 1]];
      if (x != 1) lambda += delta_[i + x];
    }
    imp += lambda - delta_[j + y + 1];
  }
  // (j + y, j + y + 1, j + y + 2)
  if (j + y + 1 < n - 1) {
    lambda += d[seq_[j + y + 1]][seq_[j + y + 2]] - delta_[j + y + 2];
    imp += lambda * (n - j - y - 2);
  }
  // Return total improvement.
  return imp;
}

Param solutions::Tdp::Op2PointImpPos(Index i, Index j) const {
  // If (j < i) -> swap (i and j).
  if (j < i) return Op2PointImpPos(j, i);
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  const auto &d = inst_ptr_->c2;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  // (i - 1, i, j + 1)
  lambda += delta_[i] + d[seq_[i]][seq_[j + 1]];
  imp += lambda - delta_[j + 1];
  // (j, j + 1, i + 2)
  if (i + 1 != j) {
    lambda += d[seq_[j + 1]][seq_[i + 2]];
    imp += lambda - delta_[i + 2];
  }
  // (j + 1, i + 2, i + 3)
  if (i + 2 < j) {
    lambda += d[seq_[i + 2]][seq_[i + 3]] - delta_[i + 3];
    imp += lambda * (j - i - 2);
  }
  // (j - 1, j, i + 1)
  if (i + 1 == j) lambda += d[seq_[j + 1]][seq_[i + 1]];
  else if (i + 2 == j) lambda += d[seq_[j]][seq_[i + 1]];
  else lambda += delta_[j] + d[seq_[j]][seq_[i + 1]];
  imp += lambda - delta_[i + 1];
  // (i, i + 1, j + 2)
  if (j + 1 != n - 1) {
    lambda += d[seq_[i + 1]][seq_[j + 2]] - delta_[j + 2];
    imp += lambda * (n - j - 2);
  }
  // Return total improvement.
  return imp;
}

Param solutions::Tdp::Op1PointImpPos(Index i, Index j) const {
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  const auto &d = inst_ptr_->c2;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  if (i < j) {
    // (i - 1, i, j + 1)
    lambda += delta_[i] + d[seq_[i]][seq_[j + 1]];
    imp += lambda - delta_[j + 1];
    // (j, j + 1, i + 1)
    if (i != j) {
      lambda += d[seq_[j + 1]][seq_[i + 1]];
      imp += lambda - delta_[i + 1];
    }
    // (j + 1, i + 1, i + 2)
    if (i + 1 < j) {
      lambda += d[seq_[i + 1]][seq_[i + 2]] - delta_[i + 2];
      imp += lambda * (j - i - 1);
    }
    // (i - 1, i, j + 2)
    if (j + 1 != n - 1) {
      if (i + 1 == j) lambda += d[seq_[j]][seq_[j + 2]];
      else lambda += delta_[j] + d[seq_[j]][seq_[j + 2]];
      imp += lambda - delta_[j + 2];
    }
    // (j + 1, j + 2, j + 3)
    if (j + 2 < n - 1) {
      lambda += d[seq_[j + 2]][seq_[j + 3]] - delta_[j + 3];
      imp += lambda * (n - j - 3);
    }
  } else if (j + 1 < i) {
    // (j - 1, j, i + 2)
    if (j + 1 != i) {
      lambda += delta_[j] + d[seq_[j]][seq_[j + 2]];
      imp += lambda - delta_[j + 2];
    }
    // (j, i + 2, i + 3)
    if (j + 2 < i) {
      lambda += d[seq_[j + 2]][seq_[j + 3]] - delta_[j + 3];
      imp += lambda * (i - j - 2);
    }
    // (j - 1, j, i + 1)
    if (j + 2 == i) lambda += d[seq_[i]][seq_[j + 1]];
    else lambda += delta_[i] + d[seq_[i]][seq_[j + 1]];
    imp += lambda - delta_[j + 1];
    // (i, i + 1, j + 1)
    if (i != n - 1) {
      lambda += d[seq_[j + 1]][seq_[i + 1]];
      imp += lambda - delta_[i + 1];
    }
    // (j, j + 1, j + 2)
    if (i + 1 < n - 1) {
      lambda += d[seq_[i + 1]][seq_[i + 2]] - delta_[i + 2];
      imp += lambda * (n - i - 2);
    }
  }
  // Return total improvement.
  return imp;
}
