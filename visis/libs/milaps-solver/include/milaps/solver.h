/**
 * File:    Solver.h
 *
 * Date:    05.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_SOLVER_H_
#define MLP_SOLVER_H_

#include <set>
#include <map>
#include <array>

#include "milaps/stopping_conditions.h"
#include "milaps/statistics.h"
#include "milaps/solution.h"
#include "milaps/drawing.h"

namespace milaps {

enum ProblemType : int {
    kProblemTDP,      // [00|10|0] -> [|c|]   -> c2
    kProblemGSP,      // [01|10|0] -> [w|c|]  -> w1, c2
    kProblemGSPw2,    // [00|11|0] -> [|cw|]  -> w2, c2
    kProblemATDP,     // [00|10|1] -> [|c|c]  -> c2, c3
    kProblemAGSP,     // [01|10|1] -> [w|c|c] -> w1, c2, c3
    kProblemAGSPw2    // [00|11|1] -> [|cw|c] -> c2, w2, c3
};

enum MethodType : int {
    kMethodSandbox,
    kMethodGreedy,
    kMethodMsGVNS,
    kMethodGILSRVND
    // kMethodMDMGILSRVND,
    // kMethodMDMTestingMethod
};

enum TestType : int {
    kAuxTest0,
    kTest1Operators,
    kAuxTestCountPlusOne
};

struct ProblemInfo {
    std::string name;
    std::array<int, 5> instance_population;
};

struct MethodInfo {
    std::string name;
    bool drawing_implemented;
};

class Solver {
public:

    Solver();

    [[nodiscard]] bool CheckData(
        ProblemType type,
        const Instance &inst
    );

    [[nodiscard]] bool Str2ProblemType(
        const std::string &str,
        ProblemType &type
    ) const;

    [[nodiscard]] bool Str2Method(
        const std::string &str,
        MethodType &method
    ) const;

    [[nodiscard]] static bool IsTestAvailable(int test_id);

    static std::unique_ptr<Solution> Solve(
        ProblemType type,
        MethodType method,
        const Instance &inst,
        const StoppingConditions &cond,
        Statistics *stats_ptr = nullptr,
        std::optional<DrawingFn> drawing_fn = std::nullopt
    );

    static void Test(int test_id, ProblemType type, const Instance &inst);

    [[nodiscard]] const std::map<ProblemType, ProblemInfo> &available_problem_types_info() const {
        return available_problem_types_info_;
    }

    [[nodiscard]] const std::map<MethodType, MethodInfo> &available_methods_info() const {
        return available_methods_info_;
    }

private:

    [[nodiscard]] static bool CheckInstance(
        const Instance &inst,
        const std::array<int, 5> &instance_population
    );

    [[nodiscard]] bool AddProblemType(
        ProblemType type,
        const std::string &name,
        const std::array<int, 5> &inst_pop
    );

    [[nodiscard]] bool AddMethod(
        MethodType method,
        const std::string &name,
        bool drawing_implemented = false
    );

    std::map<ProblemType, ProblemInfo> available_problem_types_info_;
    std::map<MethodType, MethodInfo> available_methods_info_;

};

}

#endif //MLP_SOLVER_H_
