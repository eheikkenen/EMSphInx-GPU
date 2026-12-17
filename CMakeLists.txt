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

################################
#       package options        #
################################

option(EMSPHINX_BUILD_SHARED "should shared or static libraries be preferred"                                           OFF)
option(EMSPHINX_FFTW_F       "enable float templates by linking against fftw_f"                                         OFF)
option(EMSPHINX_FFTW_D       "enable double templates by linking against fftw"                                          ON )
option(EMSPHINX_FFTW_L       "enable long double templates by linking against fftw_l"                                   OFF)
option(EMSPHINX_BUILD_FFTW   "fetch and build FFTW instead of using an existing system installation"                    ON )
option(EMSPHINX_USE_CUFFT    "Enable optional cuFFT acceleration with FFTW fallback at runtime"                     OFF)
option(EMSPHINX_FFTW_SIMD    "Enable SSE/SSE2 in bundled FFTW on x86 targets"                                       OFF)
option(EMSPHINX_FFTW_AVX2    "Also enable AVX and AVX2 in bundled FFTW when FFTW SIMD is enabled"                  OFF)
option(EMSPHINX_BUILD_HDF5   "fetch and build HDF5 instead of using an existing system installation"               ON )
option(EMSPHINX_BUILD_TESTS  "should test programs (/test/*) be built"                                             ON )
option(EMSPHINX_BUILD_GUIS   "should the GUI programs be built (experimental)"                                     OFF)
option(EMSPHINX_ENABLE_KOKKOS "Enable Kokkos for performance portability"                                           OFF)
set(EMSPHINX_CPU_ARCH "" CACHE STRING "Vector instructions for CPU code: empty for the compiler default, AVX2, AVX512 or native")
set_property(CACHE EMSPHINX_CPU_ARCH PROPERTY STRINGS "" AVX2 AVX512 native)
set(EMSPHINX_KOKKOS_GIT_TAG "4.1.00" CACHE STRING "Pinned Kokkos git tag")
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
if(EMSPHINX_BUILD_GUIS)
	option(EMSPHINX_BUILD_wxWidgets "should wxWidgets be built from source" ON)
endif()

################################
#     external build setup     #
################################

set(EMSPHINX_EXTERNAL_CMAKE_ARGS
	"-DCMAKE_C_COMPILER:FILEPATH=${CMAKE_C_COMPILER}"
	"-DCMAKE_CXX_COMPILER:FILEPATH=${CMAKE_CXX_COMPILER}"
	"-DCMAKE_BUILD_TYPE:STRING=${CMAKE_BUILD_TYPE}"
)
if(CMAKE_TOOLCHAIN_FILE)
	list(APPEND EMSPHINX_EXTERNAL_CMAKE_ARGS "-DCMAKE_TOOLCHAIN_FILE:FILEPATH=${CMAKE_TOOLCHAIN_FILE}")
endif()
if(APPLE)
	foreach(setting CMAKE_OSX_ARCHITECTURES CMAKE_OSX_DEPLOYMENT_TARGET CMAKE_OSX_SYSROOT)
		if(${setting})
			list(APPEND EMSPHINX_EXTERNAL_CMAKE_ARGS "-D${setting}:STRING=${${setting}}")
		endif()
	endforeach()
endif()
# Older bundled dependencies still declare policy versions below 3.5.
if(CMAKE_VERSION VERSION_GREATER_EQUAL 4.0 AND NOT DEFINED CMAKE_POLICY_VERSION_MINIMUM)
	set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
endif()
if(DEFINED CMAKE_POLICY_VERSION_MINIMUM)
	list(APPEND EMSPHINX_EXTERNAL_CMAKE_ARGS "-DCMAKE_POLICY_VERSION_MINIMUM=${CMAKE_POLICY_VERSION_MINIMUM}")
endif()
if(CMAKE_VERSION VERSION_LESS 3.26)
	set(EMSPHINX_INSTALL_BYPRODUCTS BUILD_BYPRODUCTS)
else()
	set(EMSPHINX_INSTALL_BYPRODUCTS INSTALL_BYPRODUCTS)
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
# Newton refinement and the other CPU kernels vectorize well. Binaries built
# with a newer instruction set only run on processors that support it.
if(EMSPHINX_CPU_ARCH)
	string(TOUPPER "${EMSPHINX_CPU_ARCH}" emsphinx_arch)
	if(MSVC)
		if(emsphinx_arch STREQUAL "AVX2" OR emsphinx_arch STREQUAL "AVX512")
			set(emsphinx_arch_flags "/arch:${emsphinx_arch}")
		else()
			message(FATAL_ERROR "EMSPHINX_CPU_ARCH must be AVX2 or AVX512 with MSVC")
		endif()
	else()
		# Keep separate multiplies and adds so results match the default build.
		if(emsphinx_arch STREQUAL "AVX2")
			set(emsphinx_arch_flags -mavx2 -mfma -ffp-contract=off)
		elseif(emsphinx_arch STREQUAL "AVX512")
			set(emsphinx_arch_flags -mavx512f -mavx512vl -mavx512dq -mavx2 -mfma -ffp-contract=off)
		elseif(emsphinx_arch STREQUAL "NATIVE")
			set(emsphinx_arch_flags -march=native -ffp-contract=off)
		else()
			message(FATAL_ERROR "EMSPHINX_CPU_ARCH must be AVX2, AVX512 or native")
		endif()
	endif()
	target_compile_options(emsphinx_headers INTERFACE "$<$<COMPILE_LANGUAGE:CXX>:${emsphinx_arch_flags}>")
	message(STATUS "CPU vector instructions: ${EMSPHINX_CPU_ARCH}")
endif()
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

# get prefix/extension for built libraries
if(EMSPHINX_BUILD_SHARED)
	set(LIB_PRE ${CMAKE_SHARED_LIBRARY_PREFIX})
	set(LIB_EXT ${CMAKE_SHARED_LIBRARY_SUFFIX})
else()
	set(LIB_PRE ${CMAKE_STATIC_LIBRARY_PREFIX})
	set(LIB_EXT ${CMAKE_STATIC_LIBRARY_SUFFIX})
endif()

# determine name of files to link against (windows makes .dll for runtime but also keeps .lib for linking) and copy into build directory
if(MSVC)
	set(LNK_EXT ${CMAKE_STATIC_LIBRARY_SUFFIX}) # link against the .lib
	set(CPY_DIR bin) # location to copy shared libraries from
else()
	set(LNK_EXT ${LIB_EXT}) # link against static or dynamic as appropriate
	set(CPY_DIR lib) # location to copy shared libraries from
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
endif()
if(NOT EMSPHINX_GIT_BRANCH OR NOT EMSPHINX_GIT_HASH)
	set(EMSPHINX_GIT_BRANCH archive)
	set(EMSPHINX_GIT_HASH unknown)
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
include(depends/Kokkos.cmake)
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

# Compile miniz once, outside public headers and the CUDA translation unit.
add_library(emsphinx_png STATIC src/png.cpp)
target_link_libraries(emsphinx_png PRIVATE emsphinx_headers)

add_library(emsphinx_indexing INTERFACE)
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
#CPACK_PACKAGE_DESCRIPTION_FILE

if(WIN32 OR MSVC)
	# windows
	set(CPACK_GENERATOR "ZIP") # we could also use NSIS if things get more complicated
elseif(APPLE)
	# osx
	set(CPACK_GENERATOR "DragNDrop") # we could also use PackageMaker, OSXX11, or Bundle
elseif(UNIX)
	# linux, try to determine best package type
	# start by searching for common package builders
	find_program(rpmbuild NAMES rpmbuild)
	find_program(dpkg NAMES dpkg)
	if(rpmbuild)
		# red hat based systems are more likely to have a deb builder than vice versa
		set(CPACK_GENERATOR "RPM")
		# RPM discovers dependencies from linked libraries.
	elseif(dpkg)
		# debian type system
		set(CPACK_GENERATOR "DEB")
		set(CPACK_DEBIAN_PACKAGE_MAINTAINER "wlenthe") # required
		set(CPACK_DEBIAN_PACKAGE_VERSION "0+git${EMSPHINX_GIT_HASH}")
		# Resolve package names from the libraries on the build distribution.
		set(CPACK_DEBIAN_PACKAGE_SHLIBDEPS ON)
	else()
		# some other linux flavor
		set(CPACK_GENERATOR "TGZ")
	endif()

else()
	message(FATAL_ERROR "couldn't determine OS for package building")
endif()

include(CPack)
