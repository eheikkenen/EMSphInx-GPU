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
    cmake_parse_arguments(ARG "AUTO_THREADS;DOUBLE_SEARCH;LIMIT_MEMORY;PSEUDOSYMMETRY;INPUTS" "" "" ${ARGN})
    set(script index.cmake)
    if(ARG_INPUTS)
        set(script inputs.cmake)
    endif()
    set(expect_gpu ${gpu})
    set(single 1)
    if(ARG_DOUBLE_SEARCH)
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
        "-DautoThreads=${ARG_AUTO_THREADS}" "-DlimitMemory=${ARG_LIMIT_MEMORY}"
        "-Dpseudosymmetry=${ARG_PSEUDOSYMMETRY}"
        "-Drepack=$<TARGET_FILE:PatternRepack>"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/${script}" WORKING_DIRECTORY "${work}")
    set_tests_properties(${name} PROPERTIES ENVIRONMENT
        "EMSPHINX_FFTW_CACHE_DIR=${work}/cache;EMSPHINX_USE_CUFFT=${gpu};EMSPHINX_GPU_COMPUTE=${gpu};EMSPHINX_GPU_DEBUG=${gpu};EMSPHINX_MIXED_SHT=0;EMSPHINX_GRID_SIDE=0;EMSPHINX_GPU_BACKPROJECT=0;EMSPHINX_REFINE_CPU=${limit};EMSPHINX_REFINE_TABLE=0")
    if(ARG_LIMIT_MEMORY)
        set_property(TEST ${name} APPEND PROPERTY ENVIRONMENT "EMSPHINX_MEMORY_GB=0.001")
    endif()
    if(ARG_PSEUDOSYMMETRY)
        set_property(TEST ${name} APPEND PROPERTY ENVIRONMENT "EMSPHINX_PROFILE_STAGES=1")
    endif()
    if(TARGET emsphinx_metal)
        set_property(TEST ${name} APPEND PROPERTY ENVIRONMENT
            "EMSPHINX_PROFILE_STAGES=1;EMSPHINX_GPU_SINGLE=${single}")
    endif()
endfunction()

add_index_test(TestIndexEBSD 0 auto)
add_index_test(TestIndexEBSDInputs 0 auto INPUTS)
add_index_test(TestIndexEBSDAuto 0 auto AUTO_THREADS)
add_index_test(TestIndexEBSDMemory 0 auto LIMIT_MEMORY)
add_index_test(TestIndexEBSDPseudosymmetry 0 auto PSEUDOSYMMETRY)
if(TARGET emsphinx_refine)
    add_index_test(TestIndexEBSDPortable 0 portable)
    add_index_test(TestIndexEBSDAVX2Limit 0 avx2)
endif()
if(TARGET emsphinx_cuda)
    add_index_test(TestIndexEBSDCUDA 1 auto)
    add_index_test(TestIndexEBSDInputsCUDA 1 auto INPUTS)
    add_index_test(TestIndexEBSDCUDAAuto 1 auto AUTO_THREADS)
    add_index_test(TestIndexEBSDCUDAPseudosymmetry 1 auto PSEUDOSYMMETRY)
endif()
if(TARGET emsphinx_metal)
    add_index_test(TestIndexEBSDMetal 1 auto)
    add_index_test(TestIndexEBSDInputsMetal 1 auto INPUTS)
    add_index_test(TestIndexEBSDMetalDouble 1 auto DOUBLE_SEARCH)
endif()
