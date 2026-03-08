/**
 * File:    structures.h
 *
 * Date:    30.04.2021
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_GTSP2_STRUCTURES_H_
#define VISIS_CORE_GTSP2_STRUCTURES_H_

#include <vector>
#include <random>
#include <map>
#include <limits>
#include <cmath>
#include <unordered_set>
#include <unordered_map>
#include <map>
#include <deque>

namespace visis::core::gtsp2 {

using Ver = int;
static constexpr auto kVerInvalid = static_cast<Ver>(-1);

using Idx = int;
static constexpr auto kIdxInvalid = static_cast<Idx>(-1);

using Cost = float;
static constexpr auto kCostInvalid = static_cast<Cost>(-1);
static constexpr auto kCost0 = static_cast<Cost>(0);
static constexpr auto kCost0d25 = static_cast<Cost>(0.25);
static constexpr auto kCost0d75 = static_cast<Cost>(0.75);
static constexpr auto kCost1 = static_cast<Cost>(1);
static constexpr auto kCostMax = std::numeric_limits<Cost>::max();

using Lambda = float;
static constexpr auto kLambda0 = static_cast<Lambda>(0);
static constexpr auto kLambda0d5 = static_cast<Lambda>(0.5);
static constexpr auto kLambda1 = static_cast<Lambda>(1);
static constexpr auto kLambda2 = static_cast<Lambda>(2);
static constexpr auto kLambdaSqrt2 = static_cast<Lambda>(1.41421356237309504880);
static constexpr auto kLambdaMax = std::numeric_limits<Lambda>::max();
static constexpr auto kLambdaInf = std::numeric_limits<Lambda>::infinity();

enum class Mode {
    kFast,
    kMedium,
    kSlow
};

enum class Phase {
    kEarly,
    kMid,
    kLate
};

enum class HeuristicType {
    kInsertionCheapest,
    kInsertionUnified,
    kRemovalCost,
    kRemovalWorst,
    kRemovalSegment
};

struct Tour {
    explicit Tour(int n_ver, int n_set) : is_ver(n_ver, false), set_ver(n_set) {}
    virtual ~Tour() = default;
    Tour(const Tour &) = default;
    Tour(Tour &&) noexcept = default;
    Tour &operator=(const Tour &) = default;
    Tour &operator=(Tour &&) noexcept = default;
    std::vector<bool> is_ver;
    std::vector<std::unordered_set<Ver>> set_ver;
    std::unordered_map<Ver, Ver> from;
    std::unordered_map<Ver, Ver> to;
};

struct Heuristic {

    Heuristic(std::string name, HeuristicType type, Lambda lambda, Cost my)
        : name(std::move(name)), type(type), lambda(lambda), my(my) {

        scores[Phase::kEarly] = 0.0;
        scores[Phase::kMid] = 0.0;
        scores[Phase::kLate] = 0.0;

        counts[Phase::kEarly] = 0;
        counts[Phase::kMid] = 0;
        counts[Phase::kLate] = 0;

        weights[Phase::kEarly] = 1.0;
        weights[Phase::kMid] = 1.0;
        weights[Phase::kLate] = 1.0;
    }

    std::string name;
    HeuristicType type;
    Lambda lambda;
    Cost my;
    std::map<Phase, Cost> scores;
    std::map<Phase, int> counts;
    std::map<Phase, Lambda> weights;
};

}

#endif //VISIS_CORE_GTSP2_STRUCTURES_H_
