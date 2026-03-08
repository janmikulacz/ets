add_library(Milaps
        solver.cc
        solution.cc
        utils.cc
        log.cc
        methods/methods.cc
        methods/constructive.cc
        methods/local_search.cc
        solutions/tdp.cc
        solutions/atdp.cc
        solutions/gsp.cc
        solutions/agsp.cc
        solutions/gsp_w2.cc
        solutions/agsp_w2.cc
        testing/test_operators.cc
)

target_include_directories(Milaps PUBLIC ${Milaps_INCLUDE_DIR})

target_link_libraries(Milaps ${Boost_LIBRARIES})