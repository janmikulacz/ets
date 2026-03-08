/**
 * File:    method_params.h
 *
 * Date:    07.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_METHOD_PARAMS_H_
#define MLP_METHOD_PARAMS_H_

#include "milaps/structures.h"

namespace milaps {

struct MethodParams {

  struct MsGvns {
    int iter_outer = 10;
    int iter_inner = 30;
    std::vector<int> p = {4, 8, 12};
    MsGvns() = default;
    explicit MsGvns(const unsigned long &n) : iter_inner(static_cast<int>(std::ceil(static_cast<double>(n) / 5.0))) {}
  };

  struct GilsRvnd {
    int iter_outer = 10;
    int iter_inner = 100;
    std::vector<double> alpha_domain = {
        0.00, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10,
        0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.17, 0.18, 0.19, 0.20, 0.21,
        0.22, 0.23, 0.24, 0.25
    };
    GilsRvnd() = default;
    explicit GilsRvnd(const unsigned long &n) : iter_inner(std::min(100, static_cast<int>(n))) {}
  };

  struct MdmGilsRvnd {
    int iter_outer = 10;
    int iter_inner = 10;
    int max_p = 5;
    int elite_set_size = 10;
    double sup_min = 0.7;
    std::vector<double> alpha_domain = {
        0.00,
        0.01, 0.02, 0.03, 0.04, 0.05,
        0.06, 0.07, 0.08, 0.09, 0.10,
        0.11, 0.12, 0.13, 0.14, 0.15,
        0.16, 0.17, 0.18, 0.19, 0.20,
        0.21, 0.22, 0.23, 0.24, 0.25
    };
    MdmGilsRvnd() = default;
    explicit MdmGilsRvnd(const unsigned long &n) : iter_inner(std::min(100, static_cast<int>(n))) {}
  };

  struct MdmTestingMethod {
    int iter_outer = 10;
    int iter_inner = 100;
    std::vector<int> p = {4, 8, 12};
    int max_p = 5;
    int elite_set_size = 10;
    double sup_min = 0.7;
    double first_phase_ratio = 0.3;
    std::vector<double> alpha_domain = {
        0.00,
        0.01, 0.02, 0.03, 0.04, 0.05,
        0.06, 0.07, 0.08, 0.09, 0.10,
        0.11, 0.12, 0.13, 0.14, 0.15,
        0.16, 0.17, 0.18, 0.19, 0.20,
        0.21, 0.22, 0.23, 0.24, 0.25
    };
    MdmTestingMethod() = default;
    explicit MdmTestingMethod(const unsigned long &n) : iter_inner(std::min(100, static_cast<int>(n))) {}
  };

  MsGvns ms_gvns;
  GilsRvnd gils_rvnd;
  MdmGilsRvnd mdm_gils_rvnd;
  MdmTestingMethod mdm_testing_method;

  MethodParams() : ms_gvns(), gils_rvnd(), mdm_gils_rvnd(), mdm_testing_method() {}
  explicit MethodParams(const unsigned long &n) : ms_gvns(n), gils_rvnd(n), mdm_gils_rvnd(n), mdm_testing_method(n) {}

};

}

#endif //MLP_METHOD_PARAMS_H_

