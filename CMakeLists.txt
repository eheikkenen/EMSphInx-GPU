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

cmake_minimum_required(VERSION 3.17) # for FindCUDAToolkit when cuFFT is enabled
if(POLICY CMP0135)
	cmake_policy(SET CMP0135 NEW)
endif()
project(EMSphInx)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(EMSPHINX_RELEASE_VERSION "" CACHE STRING "Desktop package version, for example 0.3.0-preview.1")

################################
#       package options        #
################################

include(CMakeDependentOption)
option(EMSPHINX_REFINE_SIMD "Build runtime-selected x86 refinement kernels when supported" ON)
option(EMSPHINX_BUILD_TESTS "Build the test suite" ON)
option(EMSPHINX_BUILD_GUIS "Build the wxWidgets desktop application" OFF)
option(EMSPHINX_BUILD_SHARED "Build bundled dependencies as shared libraries" OFF)
option(EMSPHINX_BUILD_HDF5 "Build HDF5 from source" ON)
option(EMSPHINX_BUILD_FFTW "Build FFTW from source" ON)
cmake_dependent_option(EMSPHINX_BUILD_wxWidgets "Build wxWidgets from source" ON "EMSPHINX_BUILD_GUIS" OFF)
cmake_dependent_option(EMSPHINX_FFTW_SIMD "Enable x86 SSE/SSE2 in bundled FFTW" OFF "EMSPHINX_BUILD_FFTW" OFF)
cmake_dependent_option(EMSPHINX_FFTW_AVX2 "Also enable AVX and AVX2" OFF "EMSPHINX_FFTW_SIMD" OFF)
option(EMSPHINX_FFTW_F "Add single-precision FFTW for mixed transforms" OFF)
option(EMSPHINX_FFTW_L "Add long double FFTW for library users" OFF)
option(EMSPHINX_ENABLE_KOKKOS "Enable Kokkos for performance portability" OFF)
option(EMSPHINX_USE_CUFFT "Enable CUDA acceleration with FFTW fallback" OFF)
option(EMSPHINX_USE_METAL "Enable Metal acceleration for refined normalized indexing on macOS" OFF)
if(EMSPHINX_USE_METAL)
	if(NOT CMAKE_SYSTEM_NAME STREQUAL "Darwin" OR EMSPHINX_USE_CUFFT)
		message(FATAL_ERROR "Metal requires macOS and a separate build from CUDA")
	endif()
	enable_language(OBJCXX)
endif()

# Older caches and build scripts may explicitly select double precision.
if(DEFINED EMSPHINX_FFTW_D AND NOT EMSPHINX_FFTW_D)
	message(FATAL_ERROR "IndexEBSD requires double-precision FFTW. Remove EMSPHINX_FFTW_D=OFF. Use EMSPHINX_FFTW_F=ON to add mixed transforms.")
endif()

set(EMSPHINX_NATIVE_CUDA OFF)
if(EMSPHINX_USE_CUFFT AND NOT (EMSPHINX_ENABLE_KOKKOS AND Kokkos_ENABLE_CUDA))
	# Compile just the accelerator and its white-box test with nvcc. The
	# remaining targets (including wxWidgets) use the platform C++ compiler.
	if(CMAKE_VERSION VERSION_LESS 3.20)
		message(FATAL_ERROR "Native CUDA requires CMake 3.20 or newer. Older builds can use Kokkos with CUDA enabled.")
	endif()
	cmake_policy(SET CMP0119 NEW)
	set(EMSPHINX_NATIVE_CUDA ON)
	set(CMAKE_CUDA_STANDARD 17)
	set(CMAKE_CUDA_STANDARD_REQUIRED ON)
	set(CMAKE_CUDA_RUNTIME_LIBRARY Shared)
	enable_language(CUDA)
endif()

################################
#     external build setup     #
################################

# Older bundled dependencies still declare policy versions below 3.5.
if(CMAKE_VERSION VERSION_GREATER_EQUAL 4.0 AND NOT DEFINED CMAKE_POLICY_VERSION_MINIMUM)
	set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
endif()
if(EMSPHINX_BUILD_FFTW OR EMSPHINX_BUILD_HDF5)
	include(depends/BundledLibraries.cmake)
endif()

################################
# compiler specific adjustment #
################################

# Limit project compiler settings to our targets, including when embedded.
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)
add_library(emsphinx_headers INTERFACE)
target_compile_features(emsphinx_headers INTERFACE cxx_std_17)
target_include_directories(emsphinx_headers INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(emsphinx_headers INTERFACE Threads::Threads)
if(MSVC)
	target_compile_definitions(emsphinx_headers INTERFACE _SCL_SECURE_NO_WARNINGS _CRT_SECURE_NO_WARNINGS)
	target_compile_options(emsphinx_headers INTERFACE "$<$<COMPILE_LANGUAGE:CXX>:/MP;/bigobj;/utf-8>")
	# Match the UTF-8 used in namelists and filenames by the narrow C APIs
	# of HDF5 and FFTW. Have the linker merge this with the GUI manifest.
	target_sources(emsphinx_headers INTERFACE
		"$<$<STREQUAL:$<TARGET_PROPERTY:TYPE>,EXECUTABLE>:${CMAKE_CURRENT_SOURCE_DIR}/programs/utf8.manifest>")
endif()
if(WIN32)
	target_compile_definitions(emsphinx_headers INTERFACE NOMINMAX WIN32_LEAN_AND_MEAN)
	target_link_libraries(emsphinx_headers INTERFACE shell32 advapi32)
endif()
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
	target_link_libraries(emsphinx_headers INTERFACE stdc++fs)
endif()

################################
#        git versioning        #
################################

# Release archives can build without Git metadata.
find_package(Git QUIET)
if(Git_FOUND AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/.git")
	execute_process(COMMAND "${GIT_EXECUTABLE}" rev-parse --abbrev-ref HEAD
		WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" OUTPUT_VARIABLE EMSPHINX_GIT_BRANCH
		OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
	execute_process(COMMAND "${GIT_EXECUTABLE}" rev-parse --short HEAD
		WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" OUTPUT_VARIABLE EMSPHINX_GIT_HASH
		OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
	execute_process(COMMAND "${GIT_EXECUTABLE}" log -1 --format=%ct
		WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" OUTPUT_VARIABLE EMSPHINX_GIT_TIME
		OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
endif()
if(NOT EMSPHINX_GIT_BRANCH OR NOT EMSPHINX_GIT_HASH)
	set(EMSPHINX_GIT_BRANCH archive)
	set(EMSPHINX_GIT_HASH unknown)
	file(STRINGS "${PROJECT_SOURCE_DIR}/packaging/revision.txt" revision LIMIT_COUNT 1)
	if(revision MATCHES "^([0-9a-f]+) ([0-9]+)$")
		set(EMSPHINX_GIT_HASH "${CMAKE_MATCH_1}")
		set(EMSPHINX_GIT_TIME "${CMAKE_MATCH_2}")
	endif()
endif()
if(EMSPHINX_RELEASE_VERSION)
	if(NOT EMSPHINX_RELEASE_VERSION MATCHES "^[0-9]+[.][0-9]+[.][0-9]+(-[a-z0-9.]+)?$")
		message(FATAL_ERROR "Use a numeric release version with an optional suffix such as 0.3.0-preview.1")
	endif()
	if(NOT EMSPHINX_BUILD_GUIS OR NOT EMSPHINX_GIT_TIME)
		message(FATAL_ERROR "Desktop packages require a GUI preset and a Git checkout or git archive with revision.txt")
	endif()
	string(REGEX REPLACE "-.*" "" EMSPHINX_VERSION_NUMBER "${EMSPHINX_RELEASE_VERSION}")
	set(EMSPHINX_GIT_BRANCH "${EMSPHINX_RELEASE_VERSION}")
endif()
target_compile_definitions(emsphinx_headers INTERFACE
	EMSPHINX_GIT_HASH=${EMSPHINX_GIT_HASH} EMSPHINX_GIT_BRANCH=${EMSPHINX_GIT_BRANCH})

include(FetchContent)
# SHTfile only configures one header. Supply its pinned version directly
# so local copies of the sources work without a separate Git checkout.
set(shtfile_revision e49ad6b9229e420f334654918f9c7b0213ffe186)
FetchContent_Declare(SHTfile GIT_REPOSITORY "https://github.com/EMsoft-org/SHTfile"
	GIT_TAG "${shtfile_revision}" SOURCE_SUBDIR header-only)
if(CMAKE_VERSION VERSION_LESS 3.18) # SOURCE_SUBDIR support started in 3.18
	FetchContent_GetProperties(SHTfile)
	if(NOT shtfile_POPULATED)
		FetchContent_Populate(SHTfile)
	endif()
else()
	FetchContent_MakeAvailable(SHTfile)
endif()
string(SUBSTRING "${shtfile_revision}" 0 7 shtfile_short_revision)
set(SHT_FILE_VERS "v${shtfile_short_revision}")
configure_file("${shtfile_SOURCE_DIR}/sht_file.in.hpp" "${shtfile_BINARY_DIR}/sht_file.hpp" @ONLY)

add_library(emsphinx_runtime INTERFACE)
target_link_libraries(emsphinx_runtime INTERFACE emsphinx_headers)
if(WIN32)
	add_library(emsphinx_workers STATIC src/windows_workers.cpp)
	target_link_libraries(emsphinx_workers PRIVATE emsphinx_headers)
	target_link_libraries(emsphinx_runtime INTERFACE emsphinx_workers)
endif()
if(EMSPHINX_ENABLE_KOKKOS)
	include(depends/Kokkos.cmake)
endif()
include(depends/FFTW.cmake)
include(depends/HDF5.cmake)

add_library(emsphinx_fft INTERFACE)
target_link_libraries(emsphinx_fft INTERFACE emsphinx_runtime emsphinx_fftw)

# Only the implementation and its device tests need CUDA headers.
if(EMSPHINX_USE_CUFFT)
	find_package(CUDAToolkit QUIET)
	if(TARGET CUDA::cufft AND TARGET CUDA::cudart)
		if(EMSPHINX_NATIVE_CUDA)
			set_source_files_properties(src/cuda/accelerator.cpp PROPERTIES LANGUAGE CUDA)
		endif()
		add_library(emsphinx_cuda STATIC src/cuda/accelerator.cpp)
		target_compile_definitions(emsphinx_cuda PUBLIC EMSPHINX_USE_CUFFT)
		target_link_libraries(emsphinx_cuda PRIVATE emsphinx_runtime emsphinx_fftw CUDA::cufft CUDA::cudart)
		target_link_libraries(emsphinx_fft INTERFACE emsphinx_cuda)
		message(STATUS "cuFFT acceleration enabled")
	else()
		message(FATAL_ERROR "EMSPHINX_USE_CUFFT=ON requires cuFFT and cudart. Set CUDAToolkit_ROOT to a CUDA Toolkit installation.")
	endif()
endif()

if(EMSPHINX_USE_METAL)
	# Embed the shader so both the CLI and a relocated application can
	# specialize the FFT for the scan's grid without any external resources.
	set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS src/metal/search.metal)
	file(READ src/metal/search.metal EMSPHINX_METAL_SOURCE)
	configure_file(src/metal/shader.hpp.in metal_shader.hpp @ONLY)
	add_library(emsphinx_metal STATIC src/metal/accelerator.mm)
	set_target_properties(emsphinx_metal PROPERTIES OBJCXX_STANDARD 17 OBJCXX_STANDARD_REQUIRED ON)
	target_compile_options(emsphinx_metal PRIVATE -fobjc-arc)
	target_include_directories(emsphinx_metal PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
	target_compile_definitions(emsphinx_metal PUBLIC EMSPHINX_USE_METAL)
	target_link_libraries(emsphinx_metal PRIVATE emsphinx_runtime emsphinx_fftw "-framework Foundation" "-framework Metal")
	target_link_libraries(emsphinx_fft INTERFACE emsphinx_metal)
endif()

# Compile miniz once, outside public headers and the CUDA translation unit.
add_library(emsphinx_png STATIC src/png.cpp)
target_link_libraries(emsphinx_png PRIVATE emsphinx_headers)

add_library(emsphinx_indexing INTERFACE)
include(depends/Refinement.cmake)
add_library(EMSphInx::indexing ALIAS emsphinx_indexing)
target_link_libraries(emsphinx_indexing INTERFACE emsphinx_fft emsphinx_hdf5 emsphinx_png)
target_include_directories(emsphinx_indexing INTERFACE "${shtfile_BINARY_DIR}")

if(EMSPHINX_BUILD_GUIS)
	include(depends/wxWidgets.cmake)
endif()
if(EMSPHINX_BUILD_TESTS)
	enable_testing()
	add_subdirectory(test)
endif()

# Keep the CLI and GUI binaries in the build root.
include(programs/CMakeLists.txt)

################################
#        build installer       #
################################

set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "spherical harmonic based indexing of diffraction patterns https://github.com/emsoft-org/EMSphInx/")
set(CPACK_PACKAGE_NAME "emsphinx")
set(CPACK_PACKAGE_VERSION "${EMSPHINX_GIT_HASH}")
set(CPACK_PACKAGE_VENDOR "emsoft-org")

if(WIN32)
	set(CPACK_GENERATOR "ZIP")
elseif(APPLE)
	set(CPACK_GENERATOR "DragNDrop")
elseif(UNIX)
	find_program(rpmbuild NAMES rpmbuild)
	find_program(dpkg NAMES dpkg)
	if(rpmbuild)
		set(CPACK_GENERATOR "RPM")
	elseif(dpkg)
		set(CPACK_GENERATOR "DEB")
	else()
		set(CPACK_GENERATOR "TGZ")
	endif()
	# Also configure dependency discovery when an RPM-capable host runs
	# cpack -G DEB explicitly.
	if(dpkg)
		set(CPACK_DEBIAN_PACKAGE_MAINTAINER "wlenthe") # required
		set(CPACK_DEBIAN_PACKAGE_VERSION "0+git${EMSPHINX_GIT_HASH}")
		set(CPACK_DEBIAN_PACKAGE_SHLIBDEPS ON)
	endif()

else()
	message(FATAL_ERROR "couldn't determine OS for package building")
endif()

if(EMSPHINX_RELEASE_VERSION)
	include(packaging/Desktop.cmake)
endif()
include(CPack)
