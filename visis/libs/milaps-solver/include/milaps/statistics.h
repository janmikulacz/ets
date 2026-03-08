/**
 * File:    statistics.h
 *
 * Date:    06.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_STATISTICS_H_
#define MLP_STATISTICS_H_

#include "milaps/utils.h"
#include "milaps/log.h"

#include <atomic>

namespace milaps {

struct FailureRecord {
    TimePoint stamp;
    std::string what;
    std::string where;

    FailureRecord(std::string what, std::string where)
        : stamp(SimpleClock::Now()), what(std::move(what)), where(std::move(where)) {}
};

struct StatsConstructive {
    std::atomic<long> counter = 0;
    std::atomic<Param> cost_accum = 0;
};

struct StatsConstructiveMethods {
    StatsConstructive greedy;
    StatsConstructive rand_greedy;
    StatsConstructive hybrid_greedy;
};

struct StatsLS {
    std::atomic<long> counter = 0;
    std::atomic<Param> imp_accum = 0;
};

struct StatsLSMethods {
    StatsLS vnd;
    StatsLS two_opt;
    StatsLS one_point;
    StatsLS two_point;
    StatsLS or_opt2;
    StatsLS or_opt3;
    StatsLS or_opt4;
};

struct SolutionInfo {
    Param cost;
    double runtime;
    std::vector<Index> solution;
    SolutionInfo(Param cost, double runtime, std::vector<Index> solution)
        : cost(cost), runtime(runtime), solution(std::move(solution)) {}
};

struct Statistics {
    bool solution_valid = false;
    bool collect_history = false;
    bool collect_best_solutions = false;
    std::vector<SolutionInfo> best_solutions;
    double runtime_total = 0.0;
    std::atomic<Param> cost_best = kInvalidParam;
    std::vector<Param> cost_best_history;
    std::atomic<Param> cost_aux = kInvalidParam;
    std::vector<Param> cost_aux_history;
    StatsConstructiveMethods constructive;
    StatsLSMethods local_search;
    StatsLS perturbation;
    std::vector<FailureRecord> failures;
};

inline void ReportFailure(const std::string &what, const std::string &where, std::vector<FailureRecord> &failures) {
    LOGF_ERR(what << " Where: " << where << ".");
    failures.emplace_back(what, where);
}

}

#endif //MLP_STATISTICS_H_
