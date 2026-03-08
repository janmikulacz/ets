/**
 * File:    solver.cc
 *
 * Date:    05.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "milaps/solver.h"

#include <functional>

#include "milaps/methods/methods.h"
#include "solutions/all_solutions.h"
#include "testing/all_testing.h"

using namespace milaps;

using MethodFunc = void (*)(const ReferenceHolder &refs);
using TestFunc = void (*)(Solution &refs);

milaps::Solver::Solver() {
    bool all_ok = true;
    // Add available problem types.
    all_ok *= AddProblemType(ProblemType::kProblemTDP, solutions::kNameTDP, {0, 0, 1, 0, 0});
    all_ok *= AddProblemType(ProblemType::kProblemGSP, solutions::kNameGSP, {0, 1, 1, 0, 0});
    all_ok *= AddProblemType(ProblemType::kProblemGSPw2, solutions::kNameGSPw2, {0, 0, 1, 1, 0});
    all_ok *= AddProblemType(ProblemType::kProblemATDP, solutions::kNameATDP, {0, 0, 1, 0, 1});
    all_ok *= AddProblemType(ProblemType::kProblemAGSP, solutions::kNameAGSP, {0, 1, 1, 0, 1});
    all_ok *= AddProblemType(ProblemType::kProblemAGSPw2, solutions::kNameAGSPw2, {0, 0, 1, 1, 1});
    // Add available methods.
    all_ok *= AddMethod(MethodType::kMethodSandbox, "Sandbox", false);
    all_ok *= AddMethod(MethodType::kMethodGreedy, "Greedy", false);
    all_ok *= AddMethod(MethodType::kMethodMsGVNS, "MsGVNS", true);
    all_ok *= AddMethod(MethodType::kMethodGILSRVND, "GILS-RVND", false);
    // all_ok *= AddMethod(MethodType::kMethodMDMGILSRVND, "MDM-GILS-RVND", false);
    // all_ok *= AddMethod(MethodType::kMethodMDMTestingMethod, "MDM-testing-method", false);
    if (all_ok) {
        LOGF_DBG("OK: Solver initialized correctly.");
    } else {
        LOGF_ERR("Solver initialization error.");
    }
}

bool milaps::Solver::CheckData(ProblemType type, const Instance &inst) {
    const auto type_info = available_problem_types_info_.find(type);
    if (type_info != available_problem_types_info_.end()) {
        LOGF_DBG("OK: Problem type " << type_info->second.name << " is among available types.");
    } else {
        LOGF_ERR("Desired problem type is not among available types at this moment!");
        return false;
    }
    if (CheckInstance(inst, type_info->second.instance_population)) {
        LOGF_DBG("OK: Instance is correctly populated by the data!");
    } else {
        LOGF_ERR("Some data are missing from the instance or are incorrect!");
        return false;
    }
    return true;
}

bool milaps::Solver::Str2ProblemType(const std::string &str, ProblemType &type) const {
    for (const auto &t: available_problem_types_info_) {
        if (ToLower(str) == ToLower(t.second.name)) {
            type = t.first;
            return true;
        }
    }
    return false;
}

bool Solver::Str2Method(const std::string &str, MethodType &method) const {
    for (const auto &m: available_methods_info_) {
        if (ToLower(str) == ToLower(m.second.name)) {
            method = m.first;
            return true;
        }
    }
    return false;
}

bool Solver::IsTestAvailable(int test_id) {
    for (auto t = kAuxTest0 + 1; t < kAuxTestCountPlusOne; ++t) if (t == test_id) return true;
    return false;
}

milaps::Solution *CreateSolution(ProblemType type, const Instance &inst) {
    switch (type) {
        case kProblemTDP: return (new solutions::Tdp(inst))->Init();
        case kProblemATDP: return (new solutions::Atdp(inst))->Init();
        case kProblemGSP: return (new solutions::Gsp(inst))->Init();
        case kProblemAGSP: return (new solutions::Agsp(inst))->Init();
        case kProblemGSPw2: return (new solutions::GspW2(inst))->Init();
        case kProblemAGSPw2: return (new solutions::AgspW2(inst))->Init();
        default: return nullptr;
    }
}

MethodFunc CreateMethodFunc(MethodType method) {
    switch (method) {
        case kMethodSandbox: return methods::Sandbox;
        case kMethodGreedy: return methods::Greedy;
        case kMethodMsGVNS: return methods::MsGvns;
        case kMethodGILSRVND: return methods::GilsRvnd;
            // case kMethodMDMGILSRVND: return methods::MdmGilsRvnd;
            // case kMethodMDMTestingMethod: return methods::MdmTestingMethod;
        default: return nullptr;
    }
}

TestFunc CreateTestFunc(TestType test) {
    switch (test) {
        case milaps::kTest1Operators: return testing::Test1Operators;
        default: return nullptr;
    }
}

void LogStatsLS(const StatsLS &stats, const std::string &name, const std::string &indentation = "\t- ") {
    auto avg_imp = static_cast<double>(stats.imp_accum) / static_cast<double>(stats.counter);
    LOGF_DBG(indentation << name << ": count: " << stats.counter << ", avg_imp: " << avg_imp << ".");
}

std::unique_ptr<Solution> milaps::Solver::Solve(
    ProblemType type,
    MethodType method,
    const Instance &inst,
    const StoppingConditions &cond,
    Statistics *stats_ptr,
    std::optional<DrawingFn> drawing_fn
) {
    std::optional<Statistics> stats_local = (stats_ptr) ? std::nullopt : std::make_optional<Statistics>();
    Statistics &stats = (stats_ptr) ? *stats_ptr : *stats_local;

    LOGF_DBG("Solving ...");
    bool ok = true;
    SimpleClock clock_total;

    auto sol = std::unique_ptr<Solution>(CreateSolution(type, inst));
    if (!sol) {
        ReportFailure("Solution class is not yet implemented for this type of problem!", "Solver::Solve", stats.failures);
        ok = false;
    }

    auto method_func = CreateMethodFunc(method);
    if (!method_func) {
        ReportFailure("This method is not yet implemented!", "Solver::Solve", stats.failures);
        ok = false;
    }

    if (ok) {
        MethodParams params(sol->n()); // Create default method parameter container.
        const ReferenceHolder refs = {cond, params, clock_total, stats, *sol, std::move(drawing_fn)};
        method_func(refs); // Actual solve!
    }

    stats.runtime_total = clock_total.TimeInSeconds();
    LOGF_DBG("OK: Finished in " << stats.runtime_total << " s.");
    if (ok) {
        LOGF_DBG("Solution: " << *sol << ".");
        auto valid = sol->CheckValidity(true);
        if (valid) {
            LOGF_DBG("OK: Solution is valid.");
            stats.solution_valid = true;
        } else {
            ReportFailure("Solution is invalid!", "Solver::Solve", stats.failures);
            stats.solution_valid = false;
        }
        LOGF_DBG("Statistics: ");
        LogStatsLS(stats.perturbation, "Perturbation");
        LogStatsLS(stats.local_search.vnd, "VND");
        LogStatsLS(stats.local_search.two_opt, "2-opt");
        LogStatsLS(stats.local_search.one_point, "1-point");
        LogStatsLS(stats.local_search.or_opt2, "Or-opt2");
        LogStatsLS(stats.local_search.or_opt3, "Or-opt3");
        LogStatsLS(stats.local_search.or_opt4, "Or-opt4");
        LogStatsLS(stats.local_search.two_point, "2-point");
        LOGF_DBG("Cost: " << stats.cost_best << ".");
    }
    return sol;
}

void Solver::Test(int test_id, ProblemType type, const Instance &inst) {
    LOGF_DBG("Testing ...");
    bool ok = true;
    SimpleClock clock_total;

    auto sol = std::unique_ptr<Solution>(CreateSolution(type, inst));
    if (!sol) {
        LOGF_ERR("Solution class is not yet implemented for this type of problem! Where: Solver::Test");
        ok = false;
    }

    auto testing_func = CreateTestFunc(static_cast<TestType>(test_id));
    if (!testing_func) {
        LOGF_ERR("This testing is not yet implemented! Where: Solver::Test");
        ok = false;
    }

    if (ok) {
        testing_func(*sol);
    }

    LOGF_DBG("Finished in " << clock_total.TimeInSeconds() << " s.");
}

template<typename T>
bool CheckVector(const std::vector<T> &vec, const unsigned long &desired_size) {
    if (vec.size() != desired_size) return false;
    for (const auto &k: vec) if (k < T(0)) return false;
    return true;
}

template<typename T>
bool CheckMatrix(const std::vector<std::vector<T>> &mat, const unsigned long &desired_size) {
    if (mat.size() != desired_size) return false;
    for (const auto &vec: mat) if (!CheckVector(vec, desired_size)) return false;
    return true;
}

template<typename T>
bool CheckCubicMatrix(const std::vector<std::vector<std::vector<T>>> &cub, const unsigned long &desired_size) {
    if (cub.size() != desired_size) return false;
    for (const auto &mat: cub) if (!CheckMatrix(mat, desired_size)) return false;
    return true;
}

bool milaps::Solver::CheckInstance(const Instance &inst, const std::array<int, 5> &instance_population) {
    auto everything_ok = true;
    if (inst.n <= 0) {
        LOGF_WRN("Instance.n <= 0!");
        everything_ok = false;
    }
    if (instance_population[0]) {
        if (inst.c1.empty()) {
            LOGF_WRN("Instance.c1 is empty!");
            everything_ok = false;
        } else if (!CheckVector(inst.c1, inst.n)) {
            LOGF_WRN("Instance.c1 hase incorrect size or structure or some of its elements are negative.");
            everything_ok = false;
        }
    }
    if (instance_population[1]) {
        if (inst.w1.empty()) {
            LOGF_WRN("Instance.w1 is empty!");
            everything_ok = false;
        } else if (!CheckVector(inst.w1, inst.n)) {
            LOGF_WRN("Instance.w1 hase incorrect size or structure or some of its elements are negative.");
            everything_ok = false;
        }
    }
    if (instance_population[2]) {
        if (inst.c2.empty()) {
            LOGF_WRN("Instance.c2 is empty!");
            everything_ok = false;
        } else if (!CheckMatrix(inst.c2, inst.n)) {
            LOGF_WRN("Instance.c2 hase incorrect size or structure or some of its elements are negative.");
            everything_ok = false;
        }
    }
    if (instance_population[3]) {
        if (inst.w2.empty()) {
            LOGF_WRN("Instance.w2 is empty!");
            everything_ok = false;
        } else if (!CheckMatrix(inst.w2, inst.n)) {
            LOGF_WRN("Instance.w2 hase incorrect size or structure or some of its elements are negative.");
            everything_ok = false;
        }
    }
    if (instance_population[4]) {
        if (inst.c3.empty()) {
            LOGF_WRN("Instance.c3 is empty!");
            everything_ok = false;
        } else if (!CheckCubicMatrix(inst.c3, inst.n)) {
            LOGF_WRN("Instance.c3 hase incorrect size or structure or some of its elements are negative.");
            everything_ok = false;
        }
    }
    return everything_ok;
}

bool milaps::Solver::AddProblemType(
    ProblemType type,
    const std::string &name,
    const std::array<int, 5> &inst_pop
) {
    // Check if not yet added.
    if (available_problem_types_info_.find(type) != available_problem_types_info_.end()) return false;
    // Create info about the type.
    ProblemInfo info;
    info.name = name;
    info.instance_population = inst_pop;
    // Add it.
    available_problem_types_info_[type] = std::move(info);
    return true;
}

bool Solver::AddMethod(
    MethodType method,
    const std::string &name,
    bool drawing_implemented
) {
    // Check if not yet added.
    if (available_methods_info_.find(method) != available_methods_info_.end()) return false;
    // Create info about the method.
    MethodInfo info;
    info.name = name;
    info.drawing_implemented = drawing_implemented;
    // Add it.
    available_methods_info_[method] = std::move(info);
    return true;
}
