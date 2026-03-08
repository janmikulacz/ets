/**
 * File:    methods.h
 *
 * Date:    07.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_METHODS_METHODS_H_
#define MLP_METHODS_METHODS_H_

#include "milaps/reference_holder.h"
#include "milaps/methods/constructive.h"
#include "milaps/methods/local_search.h"

namespace milaps::methods {

void Sandbox(const ReferenceHolder &refs);

inline void Greedy(const ReferenceHolder &refs) {
  Param cost;
  methods::Greedy(refs.solution, cost, refs.stats.constructive.greedy);
  refs.stats.cost_aux = cost;
  refs.stats.cost_best = cost;
  if (refs.stats.collect_history) {
    refs.stats.cost_aux_history.push_back(cost);
    refs.stats.cost_best_history.push_back(cost);
  }
}

void MsGvns(const ReferenceHolder &refs);

void GilsRvnd(const ReferenceHolder &refs);

//void MdmGilsRvnd(const ReferenceHolder &refs);

//void MdmTestingMethod(const ReferenceHolder &refs);

}

#endif //MLP_METHODS_METHODS_H_
