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

# Keep each test's sources and extra dependencies together. All cases
# get an isolated directory for temporary files and FFTW plans.
function(emsphinx_test name source)
    add_executable(${name} ${source})
    target_link_libraries(${name} PRIVATE emsphinx_runtime ${ARGN})
    set(work "${CMAKE_CURRENT_BINARY_DIR}/work/${name}")
    file(MAKE_DIRECTORY "${work}")
    add_test(NAME ${name} COMMAND ${name} WORKING_DIRECTORY "${work}")
    set_tests_properties(${name} PROPERTIES ENVIRONMENT "EMSPHINX_FFTW_CACHE_DIR=${work}")
endfunction()

emsphinx_test(TestEBSP ebsp.cpp emsphinx_hdf5)
emsphinx_test(TestPattern pattern.cpp emsphinx_hdf5)
emsphinx_test(TestWigner sht/wigner.cpp)
emsphinx_test(TestSquare sht/square_sht.cpp emsphinx_fft)
emsphinx_test(TestXCorr sht/sht_xcorr.cpp EMSphInx::indexing)
emsphinx_test(TestDetector detector.cpp EMSphInx::indexing)
emsphinx_test(TestBase64 util/base64.cpp)
emsphinx_test(TestLinAlg util/linalg.cpp)
emsphinx_test(TestThread util/threadpool.cpp)
emsphinx_test(TestTimer util/timer.cpp)
emsphinx_test(TestColor util/colorspace.cpp)
emsphinx_test(TestNML util/nml.cpp emsphinx_hdf5)
emsphinx_test(TestFFT util/fft.cpp emsphinx_fft)
emsphinx_test(TestOptions util/options.cpp)
emsphinx_test(TestRot xtal/rotations.cpp)
emsphinx_test(TestQuat xtal/quaternion.cpp)
emsphinx_test(TestSym xtal/symmetry.cpp)
emsphinx_test(TestPos xtal/position.cpp)
emsphinx_test(TestHM xtal/hm.cpp)
emsphinx_test(TestIndexingRun ebsd_run.cpp)
emsphinx_test(TestOutputFiles output_files.cpp emsphinx_png)

# Both search paths must check pseudosymmetry, so run this on the CPU and the GPU.
add_executable(TestPseudosymmetry pseudosymmetry.cpp)
target_link_libraries(TestPseudosymmetry PRIVATE emsphinx_runtime EMSphInx::indexing)
foreach(gpu IN ITEMS 0 1)
    if(gpu AND NOT TARGET emsphinx_cuda)
        continue()
    endif()
    set(name TestPseudosymmetry)
    if(gpu)
        set(name TestPseudosymmetryCUDA)
    endif()
    set(work "${CMAKE_CURRENT_BINARY_DIR}/work/${name}")
    file(MAKE_DIRECTORY "${work}")
    add_test(NAME ${name} COMMAND TestPseudosymmetry "${PROJECT_SOURCE_DIR}/data/Ni {20kV 75.7deg}.sht" ${gpu} WORKING_DIRECTORY "${work}")
    set_tests_properties(${name} PROPERTIES ENVIRONMENT
        "EMSPHINX_FFTW_CACHE_DIR=${work};EMSPHINX_USE_CUFFT=${gpu};EMSPHINX_GPU_COMPUTE=${gpu}")
endforeach()

add_executable(TestPatternCenterFit pattern_center_fit.cpp)
target_link_libraries(TestPatternCenterFit PRIVATE emsphinx_runtime EMSphInx::indexing)
foreach(gpu IN ITEMS 0 1)
    if(gpu AND NOT TARGET emsphinx_cuda)
        continue()
    endif()
    set(name TestPatternCenterFit)
    if(gpu)
        set(name TestPatternCenterFitCUDA)
    endif()
    set(work "${CMAKE_CURRENT_BINARY_DIR}/work/${name}")
    file(MAKE_DIRECTORY "${work}")
    add_test(NAME ${name} COMMAND TestPatternCenterFit "${PROJECT_SOURCE_DIR}/data/Ni {20kV 75.7deg}.sht" ${gpu} WORKING_DIRECTORY "${work}")
    set_tests_properties(${name} PROPERTIES ENVIRONMENT
        "EMSPHINX_FFTW_CACHE_DIR=${work};EMSPHINX_USE_CUFFT=${gpu};EMSPHINX_GPU_COMPUTE=${gpu}")
endforeach()

if(APPLE)
    emsphinx_test(TestMacFileAccess mac_file_access.cpp)
endif()

# Standalone tools require user-supplied inputs.
add_executable(TestDict dict.cpp)
add_executable(TestDiag diagram.cpp)
target_link_libraries(TestDict PRIVATE EMSphInx::indexing)
target_link_libraries(TestDiag PRIVATE EMSphInx::indexing)

if(TARGET emsphinx_metal)
    emsphinx_test(TestMetal sht/metal.cpp EMSphInx::indexing)
    set_property(TEST TestMetal APPEND PROPERTY ENVIRONMENT "EMSPHINX_GPU_COMPUTE=1;EMSPHINX_GPU_DEBUG=1")
endif()

if(TARGET emsphinx_cuda)
    # Only the FFT implementation tests inspect private device buffers.
    if(EMSPHINX_NATIVE_CUDA)
        set_source_files_properties(util/fft.cpp PROPERTIES LANGUAGE CUDA)
    endif()
    target_include_directories(TestFFT PRIVATE ${PROJECT_SOURCE_DIR}/src)
    target_link_libraries(TestFFT PRIVATE CUDA::cufft CUDA::cudart)
    # A CUDA build must still run the FFTW tests when no GPU is visible.
    set(work "${CMAKE_CURRENT_BINARY_DIR}/work/TestFFTNoDevice")
    file(MAKE_DIRECTORY "${work}")
    add_test(NAME TestFFTNoDevice COMMAND TestFFT WORKING_DIRECTORY "${work}")
    set_tests_properties(TestFFTNoDevice PROPERTIES ENVIRONMENT
        "EMSPHINX_FFTW_CACHE_DIR=${work};EMSPHINX_USE_CUFFT=1;CUDA_VISIBLE_DEVICES=-1")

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
