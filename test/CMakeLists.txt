# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
#                                                                     #
# Copyright (c) 2019, De Graef Group, Carnegie Mellon University      #
# All rights reserved.                                                #
#                                                                     #
# Author: William C. Lenthe                                           #
#                                                                     #
# This package is free software; you can redistribute it and/or       #
# modify it under the terms of the GNU General Public License as      #
# published by the Free Software Foundation; either version 2 of the  #
# License, or (at your option) any later version.                     #
#                                                                     #
# This program is distributed in the hope that it will be useful,     #
# but WITHOUT ANY WARRANTY; without even the implied warranty of      #
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the       #
# GNU General Public License for more details.                        #
#                                                                     #
# You should have received a copy of the GNU General Public License   #
# along with this program; if not, check the Free Software Foundation #
# website: <https://www.gnu.org/licenses/old-licenses/gpl-2.0.html>   #
#                                                                     #
#                                                                     #
# Interested in a commercial license? Contact:                        #
#                                                                     #
# Center for Technology Transfer and Enterprise Creation              #
# 4615 Forbes Avenue, Suite 302                                       #
# Pittsburgh, PA 15213                                                #
#                                                                     #
# phone. : 412.268.7393                                               #
# email  : innovation@cmu.edu                                         #
# website: https://www.cmu.edu/cttec/                                 #
#                                                                     #
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

################################
#        add executables       #
################################

# high level tests
add_executable(TestEBSP   ${CMAKE_CURRENT_LIST_DIR}/ebsp.cpp      )
add_executable(TestPattern ${CMAKE_CURRENT_LIST_DIR}/pattern.cpp)
add_executable(TestIndexingRun ${CMAKE_CURRENT_LIST_DIR}/ebsd_run.cpp)
add_executable(TestOutputFiles ${CMAKE_CURRENT_LIST_DIR}/output_files.cpp)
target_link_libraries(TestOutputFiles PRIVATE emsphinx_png)
add_executable(TestDict   ${CMAKE_CURRENT_LIST_DIR}/dict.cpp      )
add_executable(TestDiag   ${CMAKE_CURRENT_LIST_DIR}/diagram.cpp   )

# tests for include/sht/*
add_executable(TestWigner ${CMAKE_CURRENT_LIST_DIR}/sht/wigner.cpp     )
add_executable(TestSquare ${CMAKE_CURRENT_LIST_DIR}/sht/square_sht.cpp )
add_executable(TestXCorr  ${CMAKE_CURRENT_LIST_DIR}/sht/sht_xcorr.cpp  )

# tests for include/util/*
add_executable(TestBase64 ${CMAKE_CURRENT_LIST_DIR}/util/base64.cpp    )
add_executable(TestLinAlg ${CMAKE_CURRENT_LIST_DIR}/util/linalg.cpp    )
add_executable(TestThread ${CMAKE_CURRENT_LIST_DIR}/util/threadpool.cpp)
add_executable(TestTimer  ${CMAKE_CURRENT_LIST_DIR}/util/timer.cpp     )
add_executable(TestColor  ${CMAKE_CURRENT_LIST_DIR}/util/colorspace.cpp)
add_executable(TestFFT     ${CMAKE_CURRENT_LIST_DIR}/util/fft.cpp)
add_executable(TestOptions ${CMAKE_CURRENT_LIST_DIR}/util/options.cpp)
add_executable(TestNML    ${CMAKE_CURRENT_LIST_DIR}/util/nml.cpp       )

# tests for include/xtal/*
add_executable(TestRot    ${CMAKE_CURRENT_LIST_DIR}/xtal/rotations.cpp )
add_executable(TestQuat   ${CMAKE_CURRENT_LIST_DIR}/xtal/quaternion.cpp)
add_executable(TestSym    ${CMAKE_CURRENT_LIST_DIR}/xtal/symmetry.cpp  )
add_executable(TestPos    ${CMAKE_CURRENT_LIST_DIR}/xtal/position.cpp  )
add_executable(TestHM     ${CMAKE_CURRENT_LIST_DIR}/xtal/hm.cpp        )

foreach(target IN ITEMS TestXCorr TestDict TestDiag)
    target_link_libraries(${target} PRIVATE EMSphInx::indexing)
endforeach()
foreach(target IN ITEMS TestEBSP TestPattern TestNML)
    target_link_libraries(${target} PRIVATE emsphinx_runtime emsphinx_hdf5)
endforeach()
foreach(target IN ITEMS TestSquare TestFFT)
    target_link_libraries(${target} PRIVATE emsphinx_fft)
endforeach()
foreach(target IN ITEMS TestWigner TestBase64 TestLinAlg TestThread TestTimer TestColor
                        TestRot TestQuat TestSym TestPos TestHM TestOptions TestIndexingRun TestOutputFiles)
    target_link_libraries(${target} PRIVATE emsphinx_runtime)
endforeach()

# TestDict and TestDiag are standalone tools, not self-checking tests.
set(unit_tests TestEBSP TestPattern TestWigner TestSquare TestXCorr TestBase64 TestLinAlg TestThread
               TestTimer TestColor TestNML TestFFT TestOptions TestRot TestQuat TestSym TestPos TestHM TestIndexingRun TestOutputFiles)
if(APPLE)
    add_executable(TestMacFileAccess mac_file_access.cpp)
    target_link_libraries(TestMacFileAccess PRIVATE emsphinx_headers)
    list(APPEND unit_tests TestMacFileAccess)
endif()
foreach(target IN LISTS unit_tests)
    # Each test can generate its own FFTW wisdom and temporary data.
    set(work "${CMAKE_CURRENT_BINARY_DIR}/work/${target}")
    file(MAKE_DIRECTORY "${work}")
    add_test(NAME ${target} COMMAND ${target} WORKING_DIRECTORY "${work}")
    set_tests_properties(${target} PROPERTIES ENVIRONMENT "EMSPHINX_FFTW_CACHE_DIR=${work}")
endforeach()

if(TARGET emsphinx_cuda)
    # Only the FFT implementation tests inspect private device buffers.
    if(EMSPHINX_NATIVE_CUDA)
        set_source_files_properties(util/fft.cpp PROPERTIES LANGUAGE CUDA)
    endif()
    target_include_directories(TestFFT PRIVATE ${PROJECT_SOURCE_DIR}/src)
    target_link_libraries(TestFFT PRIVATE CUDA::cufft CUDA::cudart)
    # Exercise on-the-fly Wigner products and both cached CUDA kernels.
    function(add_gpu_xcorr_test name use_cufft precompute shared)
        set(work "${CMAKE_CURRENT_BINARY_DIR}/work/${name}")
        file(MAKE_DIRECTORY "${work}")
        add_test(NAME ${name} COMMAND TestXCorr WORKING_DIRECTORY "${work}")
        set_tests_properties(${name} PROPERTIES ENVIRONMENT
            "EMSPHINX_FFTW_CACHE_DIR=${work};EMSPHINX_USE_CUFFT=${use_cufft};EMSPHINX_GPU_COMPUTE=1;EMSPHINX_PRECOMP_FM=${precompute};EMSPHINX_GPU_GN_PRE=${shared};EMSPHINX_GPU_BATCHED_FFT=1")
    endfunction()
    add_gpu_xcorr_test(TestXCorrUncached 1 0 0)
    add_gpu_xcorr_test(TestXCorrCached 1 1 0)
    add_gpu_xcorr_test(TestXCorrShared 1 1 1)
    add_gpu_xcorr_test(TestXCorrFftwFallback 0 1 1)
endif()

add_subdirectory(benchmark)
