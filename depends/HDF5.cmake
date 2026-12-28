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
#                     HDF5                     #
#                                              #
################################################

add_library(emsphinx_hdf5 INTERFACE)

if(EMSPHINX_BUILD_HDF5)
	set(HDF5_LIBRARIES "")
	set(HDF5_BUILD_DIR "${CMAKE_CURRENT_BINARY_DIR}/hdf5")
	set(EMSPHINX_HDF5_SOURCE_DIR "" CACHE PATH "Local HDF5 source tree to build")
	if(EMSPHINX_HDF5_SOURCE_DIR)
		set(HDF5_SOURCE SOURCE_DIR "${EMSPHINX_HDF5_SOURCE_DIR}")
	else()
		set(HDF5_TAG hdf5-1_8_20)
		if(APPLE)
			# 1.8.23 fixes the invalid pointer return in H5Aint.c rejected by Apple Clang.
			set(HDF5_TAG hdf5-1_8_23)
		endif()
		set(HDF5_SOURCE GIT_REPOSITORY "https://github.com/HDFGroup/hdf5.git"
			GIT_TAG "${HDF5_TAG}" GIT_SHALLOW TRUE UPDATE_DISCONNECTED TRUE)
	endif()

	# The pinned HDF5 library names differ between Windows and Unix.
	if(MSVC)
		if(EMSPHINX_BUILD_SHARED)
			set(HDF5_PRE "") # Windows import libraries omit the static lib prefix.
		else()
			set(HDF5_PRE "lib")
		endif()
		set(HDF5_POST "")
		set(HDF5_DEB "_D")
	else()
		set(HDF5_PRE "${EMSPHINX_LINK_PREFIX}")
		# Upstream uses target names for unnamed configs and output names for standard configs.
		if(EMSPHINX_BUILD_SHARED)
			set(HDF5_TARGET_SUFFIX "-shared")
		else()
			set(HDF5_TARGET_SUFFIX "-static")
		endif()
		set(HDF5_STANDARD_CONFIG "$<OR:$<CONFIG:Debug>,$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>,$<CONFIG:MinSizeRel>>")
		set(HDF5_POST "$<$<NOT:${HDF5_STANDARD_CONFIG}>:${HDF5_TARGET_SUFFIX}>")
		set(HDF5_DEB "_debug")
	endif()

	# The pinned version exports a C++ wrapper and a C library.
	target_include_directories(emsphinx_hdf5 INTERFACE "${HDF5_BUILD_DIR}/install/include")
	foreach(HDF5_LIB hdf5_cpp hdf5)
		list(APPEND HDF5_LIBRARIES "${HDF5_BUILD_DIR}/install/lib/${HDF5_PRE}${HDF5_LIB}${HDF5_POST}$<$<CONFIG:Debug>:${HDF5_DEB}>${EMSPHINX_LINK_SUFFIX}")
	endforeach()
	emsphinx_library_paths(hdf5_package_args hdf5 "${HDF5_BUILD_DIR}" "${EMSPHINX_HDF5_SOURCE_DIR}")
	if(EMSPHINX_RELEASE_VERSION)
		# The configuration summary contains the full installation path.
		list(APPEND hdf5_package_args -DHDF5_ENABLE_EMBEDDED_LIBINFO=OFF)
	endif()
	ExternalProject_Add(hdf5 PREFIX hdf5 ${HDF5_SOURCE}
		CMAKE_ARGS ${EMSPHINX_EXTERNAL_CMAKE_ARGS}
			${hdf5_package_args}
			"-DCMAKE_INSTALL_PREFIX=${HDF5_BUILD_DIR}/install"
			-DBUILD_TESTING=OFF -DHDF5_BUILD_EXAMPLES=OFF -DHDF5_BUILD_TOOLS=OFF
			-DHDF5_DISABLE_COMPILER_WARNINGS=ON -DHDF5_BUILD_HL_LIB=OFF -DHDF5_BUILD_CPP_LIB=ON
		${EMSPHINX_INSTALL_BYPRODUCTS} ${HDF5_LIBRARIES}
	)

	if(EMSPHINX_BUILD_SHARED) # copy shared library to binary directory if needed
		ExternalProject_Add_Step(hdf5 CopyLibs # execute copy command as part of build
			COMMAND ${CMAKE_COMMAND} -E copy_directory ${HDF5_BUILD_DIR}/install/lib/ ${CMAKE_CURRENT_BINARY_DIR} # hdf5 seems to use /lib/ even when /lib64/ is preferred
			COMMENT "Copying HDF5 libraries to the build directory"
			DEPENDEES install # don't copy from install dir until files have been copied into it
		)
	endif()

	add_dependencies(emsphinx_hdf5 hdf5)
	list(APPEND HDF5_LIBRARIES ${CMAKE_DL_LIBS})
else()
	if(NOT HDF5_NO_FIND_PACKAGE_CONFIG_FILE)
		# Older HDF5 releases install their config directly under share/cmake.
		find_package(HDF5 QUIET CONFIG COMPONENTS CXX PATH_SUFFIXES share/cmake)
		if(TARGET hdf5::hdf5_cpp-static AND NOT TARGET hdf5::hdf5_cpp-shared
				AND NOT DEFINED HDF5_USE_STATIC_LIBRARIES)
			set(HDF5_USE_STATIC_LIBRARIES ON)
		endif()
	endif()
	find_package(HDF5 REQUIRED MODULE COMPONENTS CXX)
	target_include_directories(emsphinx_hdf5 INTERFACE ${HDF5_INCLUDE_DIRS})
endif()
target_link_libraries(emsphinx_hdf5 INTERFACE ${HDF5_LIBRARIES})
