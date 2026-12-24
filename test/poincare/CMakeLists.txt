set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/test/poincare)

add_executable(test_poincare.x test_poincare.f90)
target_link_libraries(test_poincare.x PRIVATE neo
                                              util_for_test)
add_test(NAME test_poincare COMMAND test_poincare.x)

add_executable(benchmark_poincare.x benchmark_poincare.f90)
target_link_libraries(benchmark_poincare.x PRIVATE neo
                                                  util_for_test)

set_tests_properties(
    test_poincare
    PROPERTIES LABELS "poincare")

add_executable(test_island_measure.x test_island_measure.f90)
target_link_libraries(test_island_measure.x neo)
add_test(NAME test_island_measure COMMAND test_island_measure.x)
