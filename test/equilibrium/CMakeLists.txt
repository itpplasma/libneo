add_executable(test_equilibrium_sources.x test_equilibrium_sources.f90)
target_link_libraries(test_equilibrium_sources.x PRIVATE LIBNEO::equilibrium)
add_test(NAME test_equilibrium_sources
  COMMAND test_equilibrium_sources.x ${CMAKE_CURRENT_SOURCE_DIR})

add_executable(test_equilibrium_boozer.x test_equilibrium_boozer.f90)
target_link_libraries(test_equilibrium_boozer.x PRIVATE neo)
add_test(NAME test_equilibrium_boozer
  COMMAND test_equilibrium_boozer.x ${CMAKE_CURRENT_SOURCE_DIR})

set_tests_properties(test_equilibrium_sources test_equilibrium_boozer PROPERTIES
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_executable(test_boozer_operation.x test_boozer_operation.f90)
target_link_libraries(test_boozer_operation.x PRIVATE neo)
add_test(NAME test_boozer_operation
  COMMAND test_boozer_operation.x ${CMAKE_CURRENT_SOURCE_DIR})
set_tests_properties(test_boozer_operation PROPERTIES
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
