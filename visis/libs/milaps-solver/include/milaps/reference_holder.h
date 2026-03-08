/**
 * File:    reference_holder.h
 *
 * Date:    07.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_REFERENCE_HOLDER_H_
#define MLP_REFERENCE_HOLDER_H_

#include "milaps/stopping_conditions.h"
#include "milaps/method_params.h"
#include "milaps/statistics.h"
#include "milaps/solution.h"
#include "milaps/drawing.h"
// #include "mlp_drawer/mlp_drawer.h"

namespace milaps {

struct ReferenceHolder {
    const StoppingConditions &stop_cond;
    const MethodParams &params;
    const SimpleClock &clock_total;
    Statistics &stats;
    Solution &solution;
    std::optional<DrawingFn> drawing_fn;
};

}

#endif //MLP_REFERENCE_HOLDER_H_
