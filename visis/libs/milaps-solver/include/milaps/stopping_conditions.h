/**
 * File:    stopping_conditions.h
 *
 * Date:    07.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_STOPPING_CONDITIONS_H_
#define MLP_STOPPING_CONDITIONS_H_

#include "milaps/utils.h"

namespace milaps {

class StoppingConditions {

 public:

  StoppingConditions() = default;

  StoppingConditions(const StoppingConditions &sol) = default;

  StoppingConditions(StoppingConditions &&sol) = default;

  StoppingConditions &operator=(const StoppingConditions &sol) = default;

  StoppingConditions &operator=(StoppingConditions &&sol) = default;

  virtual ~StoppingConditions() = default;

  [[nodiscard]] bool is_set_iter_limit() const { return i_; }

  [[nodiscard]] bool is_set_cost_goal() const { return c_; }

  [[nodiscard]] bool is_set_time_limit() const { return t_; }

  [[nodiscard]] bool is_set_any() const { return is_set_iter_limit() || is_set_cost_goal() || is_set_time_limit(); }

  [[nodiscard]] const auto &iter_limit() const { return iter_; }

  [[nodiscard]] const auto &cost_goal() const { return cost_; }

  [[nodiscard]] const auto &time_limit() const { return time_; }

  virtual void set_iter_limit(const long &iter) { i_ = true, iter_ = iter; };

  virtual void set_cost_goal(const Param &cost) { c_ = true, cost_ = cost; };

  virtual void set_time_limit(const double &time) { t_ = true, time_ = time; };

  virtual void unset_iter_limit() { i_ = false; };

  virtual void unset_cost_goal() { c_ = false; };

  virtual void unset_time_limit() { t_ = false; };

  virtual void unset_all() { unset_iter_limit(), unset_cost_goal(), unset_cost_goal(); }

  virtual void ResetTimer() { timer_.Restart(); }

  [[nodiscard]] auto IsMetIterLimit(const long &curr_iter) const { return i_ && (curr_iter <= iter_); }

  [[nodiscard]] auto IsMetCostGoal(const Param &curr_cost) const { return c_ && (curr_cost <= cost_); }

  [[nodiscard]] auto IsMetTimeLimit() const { return t_ && (time_ <= timer_.TimeInSeconds()); }

  [[nodiscard]] auto IsMetAny(const long &curr_iter, const Param &curr_cost) const {
    return IsMetIterLimit(curr_iter) || IsMetCostGoal(curr_cost) || IsMetTimeLimit();
  }

 private:
  bool i_ = false;
  bool c_ = false;
  bool t_ = false;
  long iter_ = 0;
  Param cost_ = Param(0);
  double time_ = 0.0;
  SimpleClock timer_;

};

class EmptyStoppingConditions : public StoppingConditions {
 public:

  void set_iter_limit(const long &iter) override { /* do nothing */ }

  void set_cost_goal(const Param &cost) override { /* do nothing */ }

  void set_time_limit(const double &time) override { /* do nothing */ }

  void unset_iter_limit() override { /* do nothing */ }

  void unset_cost_goal() override { /* do nothing */ }

  void unset_time_limit() override { /* do nothing */ }

  void unset_all() override { /* do nothing */ }

  void ResetTimer() override { /* do nothing */ }

};

}

#endif //MLP_STOPPING_CONDITIONS_H_
