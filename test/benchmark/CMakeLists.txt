add_executable(compare_ebsd compare_ebsd.cpp)
set_target_properties(compare_ebsd PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/test")
add_executable(ebsd_fixtures fixtures.cpp)
# Timing tool for the Newton refinement kernels, not a self-checking test.
add_executable(BenchRefine bench_refine.cpp)
target_link_libraries(BenchRefine PRIVATE EMSphInx::indexing)
foreach(target IN ITEMS compare_ebsd ebsd_fixtures)
    target_link_libraries(${target} PRIVATE emsphinx_headers emsphinx_hdf5)
endforeach()

add_test(NAME TestCompareEBSD COMMAND ${CMAKE_COMMAND}
    "-Dfixtures=$<TARGET_FILE:ebsd_fixtures>"
    "-Dcompare=$<TARGET_FILE:compare_ebsd>"
    -P "${CMAKE_CURRENT_SOURCE_DIR}/check.cmake")

# Run the real CLI in an isolated directory. Resolve all executables through
# their targets so this also works with Visual Studio configuration folders.
function(add_index_test name gpu limit)
    set(expect_gpu ${gpu})
    set(single 1)
    if("${ARGV3}" STREQUAL "double")
        # Keep compute enabled to verify the double-search fallback.
        set(expect_gpu 0)
        set(single 0)
    endif()
    set(work "${CMAKE_CURRENT_BINARY_DIR}/work/${name}")
    file(MAKE_DIRECTORY "${work}/input data")
    configure_file("${PROJECT_SOURCE_DIR}/data/Ni {20kV 75.7deg}.sht"
                   "${work}/input data/Ni {20kV 75.7deg}.sht" COPYONLY)
    configure_file(index.nml "${work}/index.nml" COPYONLY)
    add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
        "-Dfixtures=$<TARGET_FILE:ebsd_fixtures>" "-Dindexer=$<TARGET_FILE:IndexEBSD>"
        "-Dcompare=$<TARGET_FILE:compare_ebsd>" "-Dgpu=${expect_gpu}" "-Dmetal=${EMSPHINX_USE_METAL}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/index.cmake" WORKING_DIRECTORY "${work}")
    set_tests_properties(${name} PROPERTIES ENVIRONMENT
        "EMSPHINX_FFTW_CACHE_DIR=${work}/cache;EMSPHINX_USE_CUFFT=${gpu};EMSPHINX_GPU_COMPUTE=${gpu};EMSPHINX_GPU_DEBUG=${gpu};EMSPHINX_MIXED_SHT=0;EMSPHINX_GRID_SIDE=0;EMSPHINX_GPU_BACKPROJECT=0;EMSPHINX_REFINE_CPU=${limit};EMSPHINX_REFINE_TABLE=0")
    if(TARGET emsphinx_metal)
        set_property(TEST ${name} APPEND PROPERTY ENVIRONMENT
            "EMSPHINX_PROFILE_STAGES=1;EMSPHINX_GPU_SINGLE=${single}")
    endif()
endfunction()

add_index_test(TestIndexEBSD 0 auto)
if(TARGET emsphinx_refine)
    add_index_test(TestIndexEBSDPortable 0 portable)
    add_index_test(TestIndexEBSDAVX2Limit 0 avx2)
endif()
if(TARGET emsphinx_cuda)
    add_index_test(TestIndexEBSDCUDA 1 auto)
endif()
if(TARGET emsphinx_metal)
    add_index_test(TestIndexEBSDMetal 1 auto)
    add_index_test(TestIndexEBSDMetalDouble 1 auto double)
endif()
