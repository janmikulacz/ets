/**
 * File:    gsp_w2.cc
 *
 * Date:    06.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "gsp_w2.h"

#include <cassert>

using namespace milaps;

void solutions::GspW2::Clear() {
  std::fill(w_d_.begin(), w_d_.end(), kInvalidParam);
  Gsp::Clear();
}

Solution &solutions::GspW2::Clone(const Solution &sol) {
  const auto sol_this_class = dynamic_cast<const solutions::GspW2 *>(&sol);
  if (sol_this_class) {
    w_d_.assign(sol_this_class->w_d_.begin(), sol_this_class->w_d_.begin());
  }
  return Gsp::Clone(sol);
}

void solutions::GspW2::UpdateStructures() {
  const auto &n = inst_ptr_->n;
  const auto &w = inst_ptr_->w2;
  const auto &d = inst_ptr_->c2;
  // Update delta, gamma, first, and first_diff.
  delta_[0] = Param(0);
  gamma_[0] = Param(0);
  first_[0] = Param(0);
  w_d_[0] = Param(0);
  w_delta_[0] = Param(0);
  for (Index i = 1; i < n; ++i) {
    delta_[i] = delta_[i - 1] + d[seq_[i - 1]][seq_[i]];
    gamma_[i] = gamma_[i - 1] + w[seq_[i - 1]][seq_[i]];
    first_[i] = first_[i - 1] + delta_[i] * w[seq_[i - 1]][seq_[i]];
    w_d_[i] = w_d_[i - 1] + w[seq_[i - 1]][seq_[i]] * d[seq_[i - 1]][seq_[i]];
    w_delta_[i] = first_[i] - first_[i - 1];
  }
}

Param solutions::GspW2::ComputeCost(Index m) const {
  assert(0 < m && m < n());
  auto cost = Param(0), w_accum = Param(0);
  for (Index i = m; i > 0; --i)
    cost += (w_accum += inst_ptr_->w2[seq_[i - 1]][seq_[i]]) * inst_ptr_->c2[seq_[i - 1]][seq_[i]];
  return cost;
}

Param solutions::GspW2::Op2OptImpPos(Index i, Index j) const {
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  const auto &w = inst_ptr_->w2;
  const auto &d = inst_ptr_->c2;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  lambda += d[seq_[i - 1]][seq_[j]];
  imp += Param(2) * first_[i - 1] + w[seq_[i - 1]][seq_[j]] * (delta_[i - 1] + lambda) + w_delta_[i];
  imp += (delta_[i - 1] + lambda + delta_[j]) * (gamma_[j] - gamma_[i]) + w_d_[j] - w_d_[i];
  if (j + 1 < n) {
    lambda += -d[seq_[i - 1]][seq_[i]] + d[seq_[i]][seq_[j + 1]] - d[seq_[j]][seq_[j + 1]];
    imp += w[seq_[i]][seq_[j + 1]] * (delta_[j + 1] + lambda);
    imp += w_delta_[j + 1] + lambda * (gamma_[n - 1] - gamma_[j + 1]) - Param(2) * first_[j + 1];
  } else imp -= Param(2) * first_[n - 1];
  return imp;
}

Param solutions::GspW2::Op2StringImpPos(Index i, Index j, Index x, Index y) const {
  // If (j < i) -> swap (i and j) and (x and y).
  if (j < i) return Op2StringImpPos(j, i, y, x);
  // When to return zero.
  if ((!x && (!y || i == j)) || (!y && (i == j - x || i == j))) return Param(0);
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  const auto &w = inst_ptr_->w2;
  const auto &d = inst_ptr_->c2;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  // (i - 1, i, j + 1)
  if (y != 0) {
    lambda += delta_[i] + d[seq_[i]][seq_[j + 1]];
    imp += lambda * w[seq_[i]][seq_[j + 1]] - w_delta_[j + 1];
  }
  // (i, j + 1, j + 2)
  if (y > 1) {
    lambda += d[seq_[j + 1]][seq_[j + 2]] - delta_[j + 2];
    imp += lambda * (gamma_[j + y] - gamma_[j + 1]);
  }
  // (j + y - 1, j + y, i + x + 1)
  if (i + x != j) {
    if (y == 0) {
      lambda += delta_[i] + d[seq_[i]][seq_[i + x + 1]];
      imp += lambda * w[seq_[i]][seq_[i + x + 1]];
    } else {
      if (y == 1) lambda += d[seq_[j + y]][seq_[i + x + 1]];
      else lambda += delta_[j + y] + d[seq_[j + y]][seq_[i + x + 1]];
      imp += lambda * w[seq_[j + y]][seq_[i + x + 1]];
    }
    imp -= w_delta_[i + x + 1];
  }
  // (j + y, i + x + 1, i + x + 2)
  if (i + x + 1 < j) {
    lambda += d[seq_[i + x + 1]][seq_[i + x + 2]] - delta_[i + x + 2];
    imp += lambda * (gamma_[j] - gamma_[i + x + 1]);
  }
  // (j - 1, j, i + 1)
  if (x != 0) {
    if (i + x == j) {
      if (y == 1) lambda += d[seq_[j + y]][seq_[i + 1]];
      else lambda += delta_[j + y] + d[seq_[j + y]][seq_[i + 1]];
      imp += lambda * w[seq_[j + y]][seq_[i + 1]];
    } else {
      if (i + x + 1 == j) lambda += d[seq_[j]][seq_[i + 1]];
      else lambda += delta_[j] + d[seq_[j]][seq_[i + 1]];
      imp += lambda * w[seq_[j]][seq_[i + 1]];
    }
    imp -= w_delta_[i + 1];
  }
  // (j, i + 1, i + 2)
  if (x > 1) {
    lambda += d[seq_[i + 1]][seq_[i + 2]] - delta_[i + 2];
    imp += lambda * (gamma_[i + x] - gamma_[i + 1]);
  }
  // (i + x - 1, i + x, j + y + 1)
  if (j + y != n - 1) {
    if (x == 0) {
      if (i + x + 1 == j) lambda += d[seq_[j]][seq_[j + y + 1]];
      else lambda += delta_[j] + d[seq_[j]][seq_[j + y + 1]];
      imp += lambda * w[seq_[j]][seq_[j + y + 1]];
    } else {
      if (x == 1) lambda += d[seq_[i + x]][seq_[j + y + 1]];
      else lambda += delta_[i + x] + d[seq_[i + x]][seq_[j + y + 1]];
      imp += lambda * w[seq_[i + x]][seq_[j + y + 1]];
    }
    imp -= w_delta_[j + y + 1];
  }
  // (j + y, j + y + 1, j + y + 2)
  if (j + y + 1 < n - 1) {
    lambda += d[seq_[j + y + 1]][seq_[j + y + 2]] - delta_[j + y + 2];
    imp += lambda * (gamma_[n - 1] - gamma_[j + y + 1]);
  }
  // Return total improvement.
  return imp;
}

Param solutions::GspW2::Op2PointImpPos(Index i, Index j) const {
  // If (j < i) -> swap (i and j).
  if (j < i) return Op2PointImpPos(j, i);
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  const auto &w = inst_ptr_->w2;
  const auto &d = inst_ptr_->c2;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  // (i - 1, i, j + 1)
  lambda += delta_[i] + d[seq_[i]][seq_[j + 1]];
  imp += lambda * w[seq_[i]][seq_[j + 1]] - w_delta_[j + 1];
  // (j, j + 1, i + 2)
  if (i + 1 != j) {
    lambda += d[seq_[j + 1]][seq_[i + 2]];
    imp += lambda * w[seq_[j + 1]][seq_[i + 2]] - w_delta_[i + 2];
  }
  // (j + 1, i + 2, i + 3)
  if (i + 2 < j) {
    lambda += d[seq_[i + 2]][seq_[i + 3]] - delta_[i + 3];
    imp += lambda * (gamma_[j] - gamma_[i + 2]);
  }
  // (j - 1, j, i + 1)
  if (i + 1 == j) {
    lambda += d[seq_[j + 1]][seq_[i + 1]];
    imp += lambda * w[seq_[j + 1]][seq_[i + 1]];
  } else {
    if (i + 2 == j) lambda += d[seq_[j]][seq_[i + 1]];
    else lambda += delta_[j] + d[seq_[j]][seq_[i + 1]];
    imp += lambda * w[seq_[j]][seq_[i + 1]];
  }
  imp -= w_delta_[i + 1];
  // (i, i + 1, j + 2)
  if (j + 1 != n - 1) {
    lambda += d[seq_[i + 1]][seq_[j + 2]];
    imp += lambda * w[seq_[i + 1]][seq_[j + 2]] - w_delta_[j + 2];
  }
  // (j + 1, j + 2, j + 3)
  if (j + 2 < n - 1) {
    lambda += d[seq_[j + 2]][seq_[j + 3]] - delta_[j + 3];
    imp += lambda * (gamma_[n - 1] - gamma_[j + 2]);
  }
  // Return total improvement.
  return imp;
}

Param solutions::GspW2::Op1PointImpPos(Index i, Index j) const {
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  const auto &w = inst_ptr_->w2;
  const auto &d = inst_ptr_->c2;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  if (i < j) {
    // (i - 1, i, j + 1)
    lambda += delta_[i] + d[seq_[i]][seq_[j + 1]];
    imp += lambda * w[seq_[i]][seq_[j + 1]] - w_delta_[j + 1];
    // (j, j + 1, i + 1)
    if (i != j) {
      lambda += d[seq_[j + 1]][seq_[i + 1]];
      imp += lambda * w[seq_[j + 1]][seq_[i + 1]] - w_delta_[i + 1];
    }
    // (j + 1, i + 1, i + 2)
    if (i + 1 < j) {
      lambda += d[seq_[i + 1]][seq_[i + 2]] - delta_[i + 2];
      imp += lambda * (gamma_[j] - gamma_[i + 1]);
    }
    // (i - 1, i, j + 2)
    if (j + 1 != n - 1) {
      if (i + 1 == j) lambda += d[seq_[j]][seq_[j + 2]];
      else lambda += delta_[j] + d[seq_[j]][seq_[j + 2]];
      imp += lambda * w[seq_[j]][seq_[j + 2]] - w_delta_[j + 2];
    }
    // (j + 1, j + 2, j + 3)
    if (j + 2 < n - 1) {
      lambda += d[seq_[j + 2]][seq_[j + 3]] - delta_[j + 3];
      imp += lambda * (gamma_[n - 1] - gamma_[j + 2]);
    }
  } else if (j + 1 < i) {
    // (j - 1, j, i + 2)
    if (j + 1 != i) {
      lambda += delta_[j] + d[seq_[j]][seq_[j + 2]];
      imp += lambda * w[seq_[j]][seq_[j + 2]] - w_delta_[j + 2];
    }
    // (j, i + 2, i + 3)
    if (j + 2 < i) {
      lambda += d[seq_[j + 2]][seq_[j + 3]] - delta_[j + 3];
      imp += lambda * (gamma_[i] - gamma_[j + 2]);
    }
    // (j - 1, j, i + 1)
    if (j + 2 == i) lambda += d[seq_[i]][seq_[j + 1]];
    else lambda += delta_[i] + d[seq_[i]][seq_[j + 1]];
    imp += lambda * w[seq_[i]][seq_[j + 1]] - w_delta_[j + 1];
    // (i, i + 1, j + 1)
    if (i != n - 1) {
      lambda += d[seq_[j + 1]][seq_[i + 1]];
      imp += lambda * w[seq_[j + 1]][seq_[i + 1]] - w_delta_[i + 1];
    }
    // (j, j + 1, j + 2)
    if (i + 1 < n - 1) {
      lambda += d[seq_[i + 1]][seq_[i + 2]] - delta_[i + 2];
      imp += lambda * (gamma_[n - 1] - gamma_[i + 1]);
    }
  }
  // Return total improvement.
  return imp;
}

void solutions::GspW2::SortNeighbors() {
  auto fun = [](const Instance &inst, Index i, Index j) {
    return static_cast<double>(inst.c2[i][j]) * static_cast<double>(inst.w2[i][j]);
  };
  Solution::SortNeighborsTemplate<double>(fun);
}
