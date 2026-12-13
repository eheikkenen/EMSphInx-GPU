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
set(EMSPHINX_KOKKOS_GIT_TAG "4.1.00" CACHE STRING "Pinned Kokkos git tag")
if(EMSPHINX_USE_CUFFT AND NOT (EMSPHINX_ENABLE_KOKKOS AND Kokkos_ENABLE_CUDA))
	message(FATAL_ERROR "EMSPHINX_USE_CUFFT requires EMSPHINX_ENABLE_KOKKOS=ON and Kokkos_ENABLE_CUDA=ON to compile CUDA kernels.")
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
if(CMAKE_VERSION VERSION_LESS 3.26)
	set(EMSPHINX_INSTALL_BYPRODUCTS BUILD_BYPRODUCTS)
else()
	set(EMSPHINX_INSTALL_BYPRODUCTS INSTALL_BYPRODUCTS)
endif()

################################
# compiler specific adjustment #
################################

# visual studio
if(MSVC)
	add_definitions(-D_SCL_SECURE_NO_WARNINGS) # these warnings are annoying and not critical
	add_definitions(-D_CRT_SECURE_NO_WARNINGS) # these warnings are annoying and not critical
	# add_compile_options($<$<CXX_COMPILER_ID:MSVC>:/MP>) # use multi core compiling
	add_compile_options(/MP) # the generator expression version breaks wxWidgets
endif()

# non clang osx
# if(APPLE AND NOT "${CMAKE_CXX_COMPILER_ID}" STREQUAL "AppleClang") # only for gcc, not clang
	# set(CMAKE_INSTALL_RPATH_USE_LINK_PATH OFF) # there seems to be an rpath issue on apple + GCC
# endif()
set(MACOSX_RPATH ON) # still haven't fully resolved this...

################################
#   dynamic library copying    #
################################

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

find_package(Git REQUIRED)
execute_process( # get branch name
	COMMAND ${GIT_EXECUTABLE} rev-parse --abbrev-ref HEAD
	WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
	OUTPUT_VARIABLE EMSPHINX_GIT_BRANCH
	OUTPUT_STRIP_TRAILING_WHITESPACE
)
execute_process( # get abbreviated hash
	COMMAND ${GIT_EXECUTABLE} rev-parse --short HEAD
	WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
	OUTPUT_VARIABLE EMSPHINX_GIT_HASH
	OUTPUT_STRIP_TRAILING_WHITESPACE
)

if("${EMSPHINX_GIT_BRANCH}" STREQUAL "")
	message(FATAL_ERROR "failed to determine git branch)")
endif()
if("${EMSPHINX_GIT_HASH}" STREQUAL "")
	message(FATAL_ERROR "failed to determine git hash)")
endif()

add_definitions("-DEMSPHINX_GIT_HASH=${EMSPHINX_GIT_HASH}")
add_definitions("-DEMSPHINX_GIT_BRANCH=${EMSPHINX_GIT_BRANCH}")

################################
#         dependencies         #
################################

# fetch SHT file format content
# this could be done with a git submodule but the user would have to call:
#   git submodule update
#   git clone --recursive
# which is a bit annoying
include(FetchContent)
FetchContent_Declare(
	SHTfile
	GIT_REPOSITORY "https://github.com/EMsoft-org/SHTfile"
	GIT_TAG        "e49ad6b"
	# GIT_TAG        "v3.1.2" # just get a recent version for now
	# GIT_PROGRESS   TRUE # its currently only 1 file, we probably don't need to print out progress
)
# set(FETCHCONTENT_QUIET NO) # again only 1 file
FetchContent_MakeAvailable(SHTfile)
FetchContent_GetProperties(SHTfile BINARY_DIR SHTfile_BINARY_DIR)
include_directories(${SHTfile_BINARY_DIR})

# compiled dependencies
include(${CMAKE_CURRENT_LIST_DIR}/depends/FFTW.cmake) # build or find existing FFTW
include(${CMAKE_CURRENT_LIST_DIR}/depends/HDF5.cmake) # build or find existing HDF5
include(${CMAKE_CURRENT_LIST_DIR}/depends/Kokkos.cmake) # build or find existing Kokkos

if(EMSPHINX_BUILD_GUIS)
	include(${CMAKE_CURRENT_LIST_DIR}/depends/wxWidgets.cmake)
endif()

set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)
link_libraries(Threads::Threads)

# Compile the kernels once using the Kokkos CUDA compiler launcher.
if(EMSPHINX_USE_CUFFT)
	find_package(CUDAToolkit QUIET)
	if(TARGET CUDA::cufft AND TARGET CUDA::cudart)
		add_library(emsphinx_cuda STATIC src/cuda/accelerator.cpp)
		target_compile_definitions(emsphinx_cuda PUBLIC EMSPHINX_USE_CUFFT)
		target_link_libraries(emsphinx_cuda PRIVATE Kokkos::kokkos CUDA::cufft CUDA::cudart)
		message(STATUS "cuFFT acceleration enabled")
	else()
		message(FATAL_ERROR "EMSPHINX_USE_CUFFT=ON requires cuFFT and cudart. Set CUDAToolkit_ROOT to a CUDA Toolkit installation.")
	endif()
endif()

# png support, for now I've included these files directly due to download issues on some versions of cmake (if libcurl doesn't support https)
set(BuildMiniZ OFF)
if(BuildMiniZ)
	set(MINIZ_VERSION "2.0.8")
	ExternalProject_Add(
		miniz PREFIX "miniz"
		URL https://github.com/richgel999/miniz/releases/download/${MINIZ_VERSION}/miniz-${MINIZ_VERSION}.zip
		URL_HASH MD5=0692c3f080267b24419ab67c1eefc881 # make sure the download wasn't corrupted (/ someone hasn't injected a different version)
		CONFIGURE_COMMAND "" ${CMAKE_COMMAND} -E copy_directory ${CMAKE_BINARY_DIR}/miniz/src/miniz/ ${CMAKE_SOURCE_DIR}/include/miniz # copy everything (source + license are most critical)
		BUILD_COMMAND "" INSTALL_COMMAND ""
	)
endif(BuildMiniZ)

################################
#     add actual components    #
################################

# include headers
include_directories(${CMAKE_CURRENT_LIST_DIR}/include)
include_directories(${CMAKE_CURRENT_LIST_DIR}/icons)

# add test programs if needed
if(EMSPHINX_BUILD_TESTS)
	enable_testing()
	add_subdirectory(${CMAKE_CURRENT_LIST_DIR}/test ${CMAKE_BINARY_DIR}/test) # don't put in /cpp/test
endif()

# add actual programs
include(${CMAKE_CURRENT_LIST_DIR}/programs/CMakeLists.txt) # include instead of add_subdirectory so we don't get a subfolder in the build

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
