/**
 * File:   drawing.h
 *
 * Date:   24.06.2021
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef MLP_DRAWING_H_
#define MLP_DRAWING_H_

#include <optional>
#include <functional>

#include "milaps/structures.h"

namespace milaps {

struct DrawingStructSolution {
    const std::vector<int> *const sol = nullptr;
    std::optional<Param> cost = std::nullopt;
};

struct DrawingStruct {
    std::string id;
    std::vector<DrawingStructSolution> solutions;
};

using DrawingFn = std::function<void(const DrawingStruct &)>;

}

#endif //MLP_DRAWING_H_
