/**
 * File:    testing_operators.cc
 *
 * Date:    10.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "test_operators.h"
#include "milaps/methods/constructive.h"

#include "milaps/log.h"

using namespace milaps;

void testing::Test1Operators(Solution &sol) {
  int count_all = 0;
  int count_err = 0;
  Param cost;
  StatsConstructive stats;
  methods::Greedy(sol, cost, stats);
  bool all_ok = true;
  if (sol.ComputeCost() != cost) {
    all_ok = false;
    LOGF_ERR("Solution's cost and cost returned by greedy do not match!");
    ++count_err;
  }

  const int max_test_iter = 20;

  // Test operators.
  for (int kI = 0; kI < max_test_iter; ++kI) {
    LOGF_INF("Test iteration " << kI + 1 << " / " << max_test_iter << ".");
    auto sol_curr_cost = sol.ComputeCost();

    // Test 2-opt.
    for (Index i = 1; i + 1 < sol.n(); ++i) {
      for (Index j = i + 1; j < sol.n(); ++j) {
        auto imp = sol.Op2OptImpPos(i, j);
        auto sol_aux = sol.NewUniqueClone();
        sol_aux->Op2OptMovePos(i, j);
        auto imp_ground_truth = sol_aux->ComputeCost() - sol_curr_cost;
        if (imp != imp_ground_truth) {
          all_ok = false;
          LOGF_ERR("sol.2opt(" << i << ", " << j << "): "
                               << "imp = " << imp << ", imp ground truth = " << imp_ground_truth << ".");
          ++count_err;
        }
        ++count_all;
      }
    }

    // Test 2-point.
    for (Index i = 0; i + 1 < sol.n(); ++i) {
      for (Index j = 0; j + 1 < sol.n(); ++j) {
        if (i != j) {
          auto imp = sol.Op2PointImpPos(i, j);
          auto sol_aux = sol.NewUniqueClone();
          sol_aux->Op2PointMovePos(i, j);
          auto imp_ground_truth = sol_aux->ComputeCost() - sol_curr_cost;
          if (imp != imp_ground_truth) {
            all_ok = false;
            LOGF_ERR("sol.2point(" << i << ", " << j << "): "
                                   << "imp = " << imp << ", imp ground truth = " << imp_ground_truth << ".");
            ++count_err;
          }
          ++count_all;
        }
      }
    }

    // Test 1-point.
    for (Index i = 0; i < sol.n(); ++i) {
      for (Index j = 0; j + 1 < sol.n(); ++j) {
        if (i != j && i != j + 1) {
          auto imp = sol.Op1PointImpPos(i, j);
          auto sol_aux = sol.NewUniqueClone();
          sol_aux->Op1PointMovePos(i, j);
          auto imp_ground_truth = sol_aux->ComputeCost() - sol_curr_cost;
          if (imp != imp_ground_truth) {
            all_ok = false;
            LOGF_ERR("sol.1point(" << i << ", " << j << "): "
                                   << "imp = " << imp << ", imp ground truth = " << imp_ground_truth << ".");
            ++count_err;
          }
          ++count_all;
        }
      }
    }

    // Test 2-string.
    for (Index x = 0; x + 1 < sol.n(); ++x) {
      for (Index y = 0; y + 1 < sol.n(); ++y) {
        if (x + y <= sol.n()) {
          for (Index i = 0; i + x < sol.n(); ++i) {
            for (Index j = 0; j + y < sol.n(); ++j) {
              if (j - i >= x || i - j >= y) {
                auto imp = sol.Op2StringImpPos(i, j, x, y);
                auto sol_aux = sol.NewUniqueClone();
                sol_aux->Op2StringMovePos(i, j, x, y);
                auto imp_ground_truth = sol_aux->ComputeCost() - sol_curr_cost;
                if (imp != imp_ground_truth) {
                  all_ok = false;
                  LOGF_ERR("sol.2String-x" << x << "-y" << y << "-(" << i << ", " << j << "): "
                                           << "imp = " << imp << ", imp ground truth = " << imp_ground_truth << ".");
                  ++count_err;
                }
                ++count_all;
              }
            }
          }
        }
      }
    }

    // Randomly shuffle and run tests again.
    sol.ShuffleRandomly();
  }

  if (all_ok) {
    LOGF_INF("Test was successful!");
  } else {
    LOGF_ERR("Test was unsuccessful! " << count_err << " / " << count_all << " errors occurred.");
  }

}
