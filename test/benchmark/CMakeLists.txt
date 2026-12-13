add_executable(compare_ebsd compare_ebsd.cpp)
set_target_properties(compare_ebsd PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/test")
add_executable(ebsd_fixtures fixtures.cpp)
foreach(target IN ITEMS compare_ebsd ebsd_fixtures)
    target_link_libraries(${target} PRIVATE emsphinx_headers emsphinx_hdf5)
endforeach()

add_test(NAME TestCompareEBSD COMMAND ${CMAKE_COMMAND}
    "-Dfixtures=$<TARGET_FILE:ebsd_fixtures>"
    "-Dcompare=$<TARGET_FILE:compare_ebsd>"
    -P "${CMAKE_CURRENT_SOURCE_DIR}/check.cmake")
