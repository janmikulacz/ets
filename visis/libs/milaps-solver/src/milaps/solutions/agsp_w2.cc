/**
 * File:    agsp_w2.cc
 *
 * Date:    08.11.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "agsp_w2.h"

#include <cassert>

using namespace milaps;

void solutions::AgspW2::UpdateStructures() {
  const auto &n = inst_ptr_->n;
  const auto &w = inst_ptr_->w2;
  const auto &d = inst_ptr_->c2;
  delta_[0] = Param(0);
  gamma_[0] = Param(0);
  first_[0] = Param(0);
  w_d_[0] = Param(0);
  w_delta_[0] = Param(0);
  for (Index i = 1; i < n; ++i) {
    delta_[i] = delta_[i - 1] + d[seq_[i - 1]][seq_[i]] + Theta(i - 2, i - 1, i);
    gamma_[i] = gamma_[i - 1] + w[seq_[i - 1]][seq_[i]];
    first_[i] = first_[i - 1] + delta_[i] * w[seq_[i - 1]][seq_[i]];
    w_d_[i] = w_d_[i - 1] + w[seq_[i - 1]][seq_[i]] * d[seq_[i - 1]][seq_[i]];
    w_delta_[i] = first_[i] - first_[i - 1];
  }
}

Param solutions::AgspW2::ComputeCost(Index m) const {
  assert(0 < m && m < n());
  auto cost = Param(0), w_accum = Param(0);
  for (Index i = m; i > 0; --i)
    cost += (w_accum += inst_ptr_->w2[seq_[i - 1]][seq_[i]]) * Xi(i - 2, i - 1, i);
  return cost;
}

Param solutions::AgspW2::Op2OptImpPos(Index i, Index j) const {
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  const auto &w = inst_ptr_->w2;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  lambda += Xi(i - 2, i - 1, j);
  imp += Param(2) * first_[i - 1] + w[seq_[i - 1]][seq_[j]] * (delta_[i - 1] + lambda) + w_delta_[i];
  lambda += Theta(i - 1, j, j - 1);
  imp += (delta_[i - 1] + lambda + delta_[j]) * (gamma_[j] - gamma_[i]) + w_d_[j] - w_d_[i];
  if (j + 1 < n) {
    lambda += -Xi(i - 2, i - 1, i) - Theta(i - 1, i, i + 1) + Xi(i + 1, i, j + 1) - Xi(j - 1, j, j + 1);
    imp += w[seq_[i]][seq_[j + 1]] * (delta_[j + 1] + lambda);
    lambda += (j + 2 == n) ? Param(0) : Theta(i, j + 1, j + 2) - Theta(j, j + 1, j + 2);
    imp += w_delta_[j + 1] + lambda * (gamma_[n - 1] - gamma_[j + 1]);
    return imp - Param(2) * first_[j + 1];
  } else return imp - Param(2) * first_[n - 1];
}

Param solutions::AgspW2::Op2StringImpPos(Index i, Index j, Index x, Index y) const {
  // If (j < i) -> swap (i and j) and (x and y).
  if (j < i) return Op2StringImpPos(j, i, y, x);
  // When to return zero.
  if ((!x && (!y || i == j)) || (!y && (i == j - x || i == j))) return Param(0);
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  const auto &w = inst_ptr_->w2;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  // (i - 1, i, j + 1)
  if (y != 0) {
    lambda += delta_[i] + Xi(i - 1, i, j + 1);
    imp += lambda * w[seq_[i]][seq_[j + 1]] - w_delta_[j + 1];
  }
  // (i, j + 1, j + 2)
  if (y > 1) {
    lambda += Xi(i, j + 1, j + 2) - delta_[j + 2];
    imp += lambda * (gamma_[j + y] - gamma_[j + 1]);
  }
  // (j + y - 1, j + y, i + x + 1)
  if (i + x != j) {
    if (y == 0) {
      lambda += delta_[i] + Xi(i - 1, i, i + x + 1);
      imp += lambda * w[seq_[i]][seq_[i + x + 1]];
    } else {
      if (y == 1) lambda += Xi(i, j + y, i + x + 1);
      else lambda += delta_[j + y] + Xi(j + y - 1, j + y, i + x + 1);
      imp += lambda * w[seq_[j + y]][seq_[i + x + 1]];
    }
    imp -= w_delta_[i + x + 1];
  }
  // (j + y, i + x + 1, i + x + 2)
  if (i + x + 1 < j) {
    if (y == 0) lambda += Xi(i, i + x + 1, i + x + 2) - delta_[i + x + 2];
    else lambda += Xi(j + y, i + x + 1, i + x + 2) - delta_[i + x + 2];
    imp += lambda * (gamma_[j] - gamma_[i + x + 1]);
  }
  // (j - 1, j, i + 1)
  if (x != 0) {
    if (i + x == j) {
      if (y == 1) lambda += Xi(i, j + y, i + 1);
      else lambda += delta_[j + y] + Xi(j + y - 1, j + y, i + 1);
      imp += lambda * w[seq_[j + y]][seq_[i + 1]];
    } else {
      if (i + x + 1 == j) {
        if (y == 0) lambda += Xi(i, j, i + 1);
        else lambda += Xi(j + y, j, i + 1);
      } else lambda += delta_[j] + Xi(j - 1, j, i + 1);
      imp += lambda * w[seq_[j]][seq_[i + 1]];
    }
    imp -= w_delta_[i + 1];
  }
  // (j, i + 1, i + 2)
  if (x > 1) {
    if (i + x == j) lambda += Xi(j + y, i + 1, i + 2) - delta_[i + 2];
    else lambda += Xi(j, i + 1, i + 2) - delta_[i + 2];
    imp += lambda * (gamma_[i + x] - gamma_[i + 1]);
  }
  // (i + x - 1, i + x, j + y + 1)
  if (j + y != n - 1) {
    if (x == 0) {
      if (i + x + 1 == j) lambda += Xi(j + y, j, j + y + 1);
      else lambda += delta_[j] + Xi(j - 1, j, j + y + 1);
      imp += lambda * w[seq_[j]][seq_[j + y + 1]];
    } else {
      if (x == 1) {
        if (i + x == j) lambda += Xi(j + y, i + x, j + y + 1);
        else lambda += Xi(j, i + x, j + y + 1);
      } else lambda += delta_[i + x] + Xi(i + x - 1, i + x, j + y + 1);
      imp += lambda * w[seq_[i + x]][seq_[j + y + 1]];
    }
    imp -= w_delta_[j + y + 1];
  }
  // (j + y, j + y + 1, j + y + 2)
  if (j + y + 1 < n - 1) {
    if (x == 0) lambda += Xi(j, j + y + 1, j + y + 2) - delta_[j + y + 2];
    else lambda += Xi(i + x, j + y + 1, j + y + 2) - delta_[j + y + 2];
    imp += lambda * (gamma_[n - 1] - gamma_[j + y + 1]);
  }
  // Return total improvement.
  return imp;
}

Param solutions::AgspW2::Op2PointImpPos(Index i, Index j) const {
  // If (j < i) -> swap (i and j).
  if (j < i) return Op2PointImpPos(j, i);
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  const auto &w = inst_ptr_->w2;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  // (i - 1, i, j + 1)
  lambda += delta_[i] + Xi(i - 1, i, j + 1);
  imp += lambda * w[seq_[i]][seq_[j + 1]] - w_delta_[j + 1];
  // (j, j + 1, i + 2)
  if (i + 1 != j) {
    lambda += Xi(i, j + 1, i + 2);
    imp += lambda * w[seq_[j + 1]][seq_[i + 2]] - w_delta_[i + 2];
  }
  // (j + 1, i + 2, i + 3)
  if (i + 2 < j) {
    lambda += Xi(j + 1, i + 2, i + 3) - delta_[i + 3];
    imp += lambda * (gamma_[j] - gamma_[i + 2]);
  }
  // (j - 1, j, i + 1)
  if (i + 1 == j) {
    lambda += Xi(i, j + 1, i + 1);
    imp += lambda * w[seq_[j + 1]][seq_[i + 1]];
  } else {
    if (i + 2 == j) lambda += Xi(j + 1, j, i + 1);
    else lambda += delta_[j] + Xi(j - 1, j, i + 1);
    imp += lambda * w[seq_[j]][seq_[i + 1]];
  }
  imp -= w_delta_[i + 1];
  // (i, i + 1, j + 2)
  if (j + 1 != n - 1) {
    if (i + 1 == j) lambda += Xi(j + 1, i + 1, j + 2);
    else lambda += Xi(j, i + 1, j + 2);
    imp += lambda * w[seq_[i + 1]][seq_[j + 2]] - w_delta_[j + 2];
  }
  // (j + 1, j + 2, j + 3)
  if (j + 2 < n - 1) {
    lambda += Xi(i + 1, j + 2, j + 3) - delta_[j + 3];
    imp += lambda * (gamma_[n - 1] - gamma_[j + 2]);
  }
  // Return total improvement.
  return imp;
}

Param solutions::AgspW2::Op1PointImpPos(Index i, Index j) const {
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  const auto &w = inst_ptr_->w2;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  if (i < j) {
    // (i - 1, i, j + 1)
    lambda += delta_[i] + Xi(i - 1, i, j + 1);
    imp += lambda * w[seq_[i]][seq_[j + 1]] - w_delta_[j + 1];
    // (j, j + 1, i + 1)
    if (i != j) {
      lambda += Xi(i, j + 1, i + 1);
      imp += lambda * w[seq_[j + 1]][seq_[i + 1]] - w_delta_[i + 1];
    }
    // (j + 1, i + 1, i + 2)
    if (i + 1 < j) {
      lambda += Xi(j + 1, i + 1, i + 2) - delta_[i + 2];
      imp += lambda * (gamma_[j] - gamma_[i + 1]);
    }
    // (i - 1, i, j + 2)
    if (j + 1 != n - 1) {
      if (i + 1 == j) lambda += Xi(j + 1, j, j + 2);
      else lambda += delta_[j] + Xi(j - 1, j, j + 2);
      imp += lambda * w[seq_[j]][seq_[j + 2]] - w_delta_[j + 2];
    }
    // (j + 1, j + 2, j + 3)
    if (j + 2 < n - 1) {
      lambda += Xi(j, j + 2, j + 3) - delta_[j + 3];
      imp += lambda * (gamma_[n - 1] - gamma_[j + 2]);
    }
  } else if (j + 1 < i) {
    // (j - 1, j, i + 2)
    if (j + 1 != i) {
      lambda += delta_[j] + Xi(j - 1, j, j + 2);
      imp += lambda * w[seq_[j]][seq_[j + 2]] - w_delta_[j + 2];
    }
    // (j, i + 2, i + 3)
    if (j + 2 < i) {
      lambda += Xi(j, j + 2, j + 3) - delta_[j + 3];
      imp += lambda * (gamma_[i] - gamma_[j + 2]);
    }
    // (j - 1, j, i + 1)
    if (j + 2 == i) lambda += Xi(j, i, j + 1);
    else lambda += delta_[i] + Xi(i - 1, i, j + 1);
    imp += lambda * w[seq_[i]][seq_[j + 1]] - w_delta_[j + 1];
    // (i, i + 1, j + 1)
    if (i != n - 1) {
      lambda += Xi(i, j + 1, i + 1);
      imp += lambda * w[seq_[j + 1]][seq_[i + 1]] - w_delta_[i + 1];
    }
    // (j, j + 1, j + 2)
    if (i + 1 < n - 1) {
      lambda += Xi(j + 1, i + 1, i + 2) - delta_[i + 2];
      imp += lambda * (gamma_[n - 1] - gamma_[i + 1]);
    }
  }
  // Return total improvement.
  return imp;
}
