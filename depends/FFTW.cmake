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

################################################
#                                              #
#                     FFTW                     #
#                                              #
################################################

add_library(emsphinx_fftw INTERFACE)

if(EMSPHINX_BUILD_FFTW)
	set(EMSPHINX_FFTW_SOURCE_DIR "" CACHE PATH "Local FFTW source tree to build")
	if(EMSPHINX_FFTW_SOURCE_DIR)
		set(FFTW_SOURCE SOURCE_DIR "${EMSPHINX_FFTW_SOURCE_DIR}")
	else()
		set(FFTW_SOURCE URL "https://www.fftw.org/fftw-3.3.7.tar.gz"
			URL_HASH SHA256=3b609b7feba5230e8f6dd8d245ddbefac324c5a6ae4186947670d9ac2cd25573)
	endif()

	string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" FFTW_PROCESSOR)
	if(APPLE AND CMAKE_OSX_ARCHITECTURES)
		# An explicit target architecture overrides the configure host.
		set(FFTW_PROCESSOR "${CMAKE_OSX_ARCHITECTURES}")
	endif()
	set(FFTW_SSE OFF)
	set(FFTW_AVX2 OFF)
	if(EMSPHINX_FFTW_SIMD AND FFTW_PROCESSOR MATCHES "^(x86_64|amd64|x86|i[3-6]86)$")
		set(FFTW_SSE ON)
		set(FFTW_AVX2 "${EMSPHINX_FFTW_AVX2}")
	endif()
else()
	set(FFTW_ROOT "" CACHE PATH "Prefix of an existing FFTW installation")
	set(FFTW_SEARCH_OPTIONS)
	if(FFTW_ROOT)
		set(FFTW_SEARCH_OPTIONS PATHS "${FFTW_ROOT}" NO_DEFAULT_PATH)
	elseif(DEFINED ENV{FFTW_ROOT} AND NOT "$ENV{FFTW_ROOT}" STREQUAL "")
		set(FFTW_SEARCH_OPTIONS PATHS "$ENV{FFTW_ROOT}" NO_DEFAULT_PATH)
	endif()
	find_path(FFTW_INCLUDE NAMES fftw3.h
		PATH_SUFFIXES include ${FFTW_SEARCH_OPTIONS})
	if(NOT FFTW_INCLUDE)
		message(FATAL_ERROR "Could not find fftw3.h. Set FFTW_ROOT or CMAKE_PREFIX_PATH to an FFTW installation.")
	endif()
	target_include_directories(emsphinx_fftw INTERFACE "${FFTW_INCLUDE}")
endif()

set(FFTW_TARGET_F fftwf)
set(FFTW_TARGET_D fftwd)
set(FFTW_TARGET_L fftwl)
set(FFTW_NAME_F fftw3f)
set(FFTW_NAME_D fftw3)
set(FFTW_NAME_L fftw3l)
foreach(precision F D L)
	if(NOT precision STREQUAL "D" AND NOT EMSPHINX_FFTW_${precision})
		continue()
	endif()
	target_compile_definitions(emsphinx_fftw INTERFACE EM_USE_${precision})
	set(name "${FFTW_NAME_${precision}}")
	if(EMSPHINX_BUILD_FFTW)
		set(target "${FFTW_TARGET_${precision}}")
		set(install_dir "${CMAKE_CURRENT_BINARY_DIR}/${target}/install")
		set(library "${install_dir}/lib/${EMSPHINX_LINK_PREFIX}${name}${EMSPHINX_LINK_SUFFIX}")
		set(float OFF)
		set(long_double OFF)
		set(sse OFF)
		set(sse2 OFF)
		set(avx2 OFF)
		if(precision STREQUAL "F")
			set(float ON)
			set(sse "${FFTW_SSE}")
			set(avx2 "${FFTW_AVX2}")
		elseif(precision STREQUAL "D")
			set(sse2 "${FFTW_SSE}")
			set(avx2 "${FFTW_AVX2}")
		else()
			set(long_double ON)
		endif()
		emsphinx_library_paths(fftw_package_args fftw "${CMAKE_CURRENT_BINARY_DIR}/${target}" "${EMSPHINX_FFTW_SOURCE_DIR}")
		ExternalProject_Add(${target} PREFIX ${target} ${FFTW_SOURCE}
			CMAKE_ARGS ${EMSPHINX_EXTERNAL_CMAKE_ARGS} ${fftw_package_args}
				"-DCMAKE_INSTALL_PREFIX=${install_dir}" -DCMAKE_INSTALL_LIBDIR=lib
				-DBUILD_TESTS=OFF
				-DENABLE_FLOAT=${float} -DENABLE_LONG_DOUBLE=${long_double}
				-DENABLE_SSE=${sse} -DENABLE_SSE2=${sse2}
				-DENABLE_AVX=${avx2} -DENABLE_AVX2=${avx2}
			${EMSPHINX_INSTALL_BYPRODUCTS} "${library}"
		)
		if(EMSPHINX_BUILD_SHARED)
			if(WIN32)
				set(runtime_dir bin)
			else()
				set(runtime_dir lib)
			endif()
			ExternalProject_Add_Step(${target} CopyLibs
				COMMAND ${CMAKE_COMMAND} -E copy_directory "${install_dir}/${runtime_dir}" "${CMAKE_CURRENT_BINARY_DIR}"
				DEPENDEES install
			)
		endif()
		target_include_directories(emsphinx_fftw INTERFACE "${install_dir}/include")
		target_link_libraries(emsphinx_fftw INTERFACE "${library}")
		add_dependencies(emsphinx_fftw ${target})
	else()
		find_library(FFTW_LIBRARY_${precision} NAMES "${name}"
			PATH_SUFFIXES lib lib64 ${FFTW_SEARCH_OPTIONS})
		if(NOT FFTW_LIBRARY_${precision})
			message(FATAL_ERROR "Could not find ${name}. Set FFTW_ROOT or CMAKE_PREFIX_PATH to an FFTW installation.")
		endif()
		target_link_libraries(emsphinx_fftw INTERFACE "${FFTW_LIBRARY_${precision}}")
	endif()
endforeach()
