/**
 * File:    agsp.cc
 *
 * Date:    11.11.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "atdp.h"

#include <cassert>

using namespace milaps;

void solutions::Atdp::Clear() {
  std::fill(psi_.begin(), psi_.end(), kInvalidParam);
  Tdp::Clear();
}

Solution &solutions::Atdp::Clone(const Solution &sol) {
  const auto sol_this_class = dynamic_cast<const solutions::Atdp *>(&sol);
  if (sol_this_class) {
    psi_.assign(sol_this_class->psi_.begin(), sol_this_class->psi_.begin());
  }
  return Tdp::Clone(sol);
}

void solutions::Atdp::UpdateStructures() {
  const auto &n = inst_ptr_->n;
  const auto &d = inst_ptr_->c2;
  delta_[0] = Param(0);
  first_[0] = Param(0);
  psi_[0] = Param(0);
  for (Index i = 1; i < n; ++i) {
    delta_[i] = delta_[i - 1] + d[seq_[i - 1]][seq_[i]] + Theta(i - 2, i - 1, i);
    first_[i] = first_[i - 1] + delta_[i];
    if (i + 1 < n) psi_[i] = psi_[i - 1] + Theta(i - 1, i, i + 1);
  }
  psi_[n - 1] = Param(0);
}

Param solutions::Atdp::ComputeCost(Index m) const {
  assert(0 < m && m < n());
  auto cost = Param(0), w_accum = Param(0);
  for (Index i = m; i > 0; --i)
    cost += (w_accum += 1) * Xi(i - 2, i - 1, i);
  return cost;
}

Param solutions::Atdp::Op2OptImpPos(Index i, Index j) const {
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  lambda += Xi(i - 2, i - 1, j);
  imp += Param(2) * first_[i - 1] + (delta_[i - 1] + lambda + delta_[j]);
  lambda += Theta(i - 1, j, j - 1);
  imp += (delta_[i - 1] + lambda + delta_[j]) * (j - i) + psi_[i - 1] - psi_[j - 1];
  if (j + 1 < n) {
    lambda += -Xi(i - 2, i - 1, i) - Theta(i - 1, i, i + 1) + Xi(i + 1, i, j + 1) - Xi(j - 1, j, j + 1);
    imp += (Param(2) * delta_[j + 1] + lambda);
    lambda += (j + 2 == n) ? Param(0) : Theta(i, j + 1, j + 2) - Theta(j, j + 1, j + 2);
    imp += lambda * (n - j - 2) - Param(2) * first_[j + 1];
  } else imp -= Param(2) * first_[n - 1];
  return imp;
}

Param solutions::Atdp::Op2StringImpPos(Index i, Index j, Index x, Index y) const {
  // If (j < i) -> swap (i and j) and (x and y).
  if (j < i) return Op2StringImpPos(j, i, y, x);
  // When to return zero.
  if ((!x && (!y || i == j)) || (!y && (i == j - x || i == j))) return Param(0);
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  // (i - 1, i, j + 1)
  if (y != 0) {
    lambda += delta_[i] + Xi(i - 1, i, j + 1);
    imp += lambda - delta_[j + 1];
  }
  // (i, j + 1, j + 2)
  if (y > 1) {
    lambda += Xi(i, j + 1, j + 2) - delta_[j + 2];
    imp += lambda * (y - 1);
  }
  // (j + y - 1, j + y, i + x + 1)
  if (i + x != j) {
    if (y == 0) lambda += delta_[i] + Xi(i - 1, i, i + x + 1);
    else if (y == 1) lambda += Xi(i, j + y, i + x + 1);
    else lambda += delta_[j + y] + Xi(j + y - 1, j + y, i + x + 1);
    imp += lambda - delta_[i + x + 1];
  }
  // (j + y, i + x + 1, i + x + 2)
  if (i + x + 1 < j) {
    if (y == 0) lambda += Xi(i, i + x + 1, i + x + 2) - delta_[i + x + 2];
    else lambda += Xi(j + y, i + x + 1, i + x + 2) - delta_[i + x + 2];
    imp += lambda * (j - i - x - 1);
  }
  // (j - 1, j, i + 1)
  if (x != 0) {
    if (i + x == j) {
      if (y == 1) lambda += Xi(i, j + y, i + 1);
      else lambda += delta_[j + y] + Xi(j + y - 1, j + y, i + 1);
    } else if (i + x + 1 == j) {
      if (y == 0) lambda += Xi(i, j, i + 1);
      else lambda += Xi(j + y, j, i + 1);
    } else lambda += delta_[j] + Xi(j - 1, j, i + 1);
    imp += lambda - delta_[i + 1];
  }
  // (j, i + 1, i + 2)
  if (x > 1) {
    if (i + x == j) lambda += Xi(j + y, i + 1, i + 2) - delta_[i + 2];
    else lambda += Xi(j, i + 1, i + 2) - delta_[i + 2];
    imp += lambda * (i + x - i - 1);
  }
  // (i + x - 1, i + x, j + y + 1)
  if (j + y != n - 1) {
    if (x == 0) {
      if (i + x + 1 == j) lambda += Xi(j + y, j, j + y + 1);
      else lambda += delta_[j] + Xi(j - 1, j, j + y + 1);
    } else if (x == 1) {
      if (i + x == j) lambda += Xi(j + y, i + x, j + y + 1);
      else lambda += Xi(j, i + x, j + y + 1);
    } else lambda += delta_[i + x] + Xi(i + x - 1, i + x, j + y + 1);
    imp += lambda - delta_[j + y + 1];
  }
  // (j + y, j + y + 1, j + y + 2)
  if (j + y + 1 < n - 1) {
    if (x == 0) lambda += Xi(j, j + y + 1, j + y + 2) - delta_[j + y + 2];
    else lambda += Xi(i + x, j + y + 1, j + y + 2) - delta_[j + y + 2];
    imp += lambda * (n - j - y - 2);
  }
  // Return total improvement.
  return imp;
}

Param solutions::Atdp::Op2PointImpPos(Index i, Index j) const {
  // If (j < i) -> swap (i and j).
  if (j < i) return Op2PointImpPos(j, i);
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  // (i - 1, i, j + 1)
  lambda += delta_[i] + Xi(i - 1, i, j + 1);
  imp += lambda - delta_[j + 1];
  // (j, j + 1, i + 2)
  if (i + 1 != j) {
    lambda += Xi(i, j + 1, i + 2);
    imp += lambda - delta_[i + 2];
  }
  // (j + 1, i + 2, i + 3)
  if (i + 2 < j) {
    lambda += Xi(j + 1, i + 2, i + 3) - delta_[i + 3];
    imp += lambda * (j - i - 2);
  }
  // (j - 1, j, i + 1)
  if (i + 1 == j) lambda += Xi(i, j + 1, i + 1);
  else if (i + 2 == j) lambda += Xi(j + 1, j, i + 1);
  else lambda += delta_[j] + Xi(j - 1, j, i + 1);
  imp += lambda - delta_[i + 1];
  // (i, i + 1, j + 2)
  if (j + 1 != n - 1) {
    if (i + 1 == j) lambda += Xi(j + 1, i + 1, j + 2);
    else lambda += Xi(j, i + 1, j + 2);
    imp += lambda - delta_[j + 2];
  }
  // (j + 1, j + 2, j + 3)
  if (j + 2 < n - 1) {
    lambda += Xi(i + 1, j + 2, j + 3) - delta_[j + 3];
    imp += lambda * (n - j - 3);
  }
  // Return total improvement.
  return imp;
}

Param solutions::Atdp::Op1PointImpPos(Index i, Index j) const {
  // Make things simpler.
  const auto &n = inst_ptr_->n;
  // Declare variables.
  auto imp = Param(0);
  auto lambda = Param(0);
  // Compute improvement.
  if (i < j) {
    // (i - 1, i, j + 1)
    lambda += delta_[i] + Xi(i - 1, i, j + 1);
    imp += lambda - delta_[j + 1];
    // (j, j + 1, i + 1)
    if (i != j) {
      lambda += Xi(i, j + 1, i + 1);
      imp += lambda - delta_[i + 1];
    }
    // (j + 1, i + 1, i + 2)
    if (i + 1 < j) {
      lambda += Xi(j + 1, i + 1, i + 2) - delta_[i + 2];
      imp += lambda * (j - i - 1);
    }
    // (i - 1, i, j + 2)
    if (j + 1 != n - 1) {
      if (i + 1 == j) lambda += Xi(j + 1, j, j + 2);
      else lambda += delta_[j] + Xi(j - 1, j, j + 2);
      imp += lambda - delta_[j + 2];
    }
    // (j + 1, j + 2, j + 3)
    if (j + 2 < n - 1) {
      lambda += Xi(j, j + 2, j + 3) - delta_[j + 3];
      imp += lambda * (n - j - 3);
    }
  } else if (j + 1 < i) {
    // (j - 1, j, i + 2)
    if (j + 1 != i) {
      lambda += delta_[j] + Xi(j - 1, j, j + 2);
      imp += lambda - delta_[j + 2];
    }
    // (j, i + 2, i + 3)
    if (j + 2 < i) {
      lambda += Xi(j, j + 2, j + 3) - delta_[j + 3];
      imp += lambda * (i - j - 2);
    }
    // (j - 1, j, i + 1)
    if (j + 2 == i) lambda += Xi(j, i, j + 1);
    else lambda += delta_[i] + Xi(i - 1, i, j + 1);
    imp += lambda - delta_[j + 1];
    // (i, i + 1, j + 1)
    if (i != n - 1) {
      lambda += Xi(i, j + 1, i + 1);
      imp += lambda - delta_[i + 1];
    }
    // (j, j + 1, j + 2)
    if (i + 1 < n - 1) {
      lambda += Xi(j + 1, i + 1, i + 2) - delta_[i + 2];
      imp += lambda * (n - i - 2);
    }
  }
  // Return total improvement.
  return imp;
}
