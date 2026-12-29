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
#                   wxWidgets                  #
#                                              #
################################################


add_library(emsphinx_wx INTERFACE)
if(EMSPHINX_BUILD_wxWidgets)

	if(APPLE)
		# The libpng in 3.1.2 requires fp.h, absent from current macOS SDKs.
		FetchContent_Declare(wxWidgets
			URL https://github.com/wxWidgets/wxWidgets/releases/download/v3.2.12/wxWidgets-3.2.12.tar.bz2
			URL_HASH SHA256=a62719bb5e1dcc41c1a6fc1eecd499c7ee8521f70402c7b1bb3342a1e16344e0)
	else()
		FetchContent_Declare(wxWidgets
			GIT_REPOSITORY "https://github.com/wxWidgets/wxWidgets"
			GIT_TAG        "v3.1.2"
			GIT_PROGRESS   TRUE
			GIT_SHALLOW    TRUE)
	endif()
	if(NOT EMSPHINX_BUILD_SHARED)
		set(wxBUILD_SHARED OFF CACHE BOOL "Build wx libraries as shared libs")
	endif()

	# wxWidgets 3.1.2 runs cotire in a separate cmake -P process, which
	# does not inherit the project's CMAKE_POLICY_VERSION_MINIMUM.
	if(NOT APPLE AND CMAKE_VERSION VERSION_GREATER_EQUAL 4.0)
		set(wxBUILD_PRECOMP OFF CACHE BOOL "Use precompiled headers for bundled wxWidgets")
	endif()
	if(UNIX AND NOT APPLE) # linux
		# use gtk3 on linux
		set(wxBUILD_TOOLKIT gtk3 CACHE STRING "Toolkit used by wxWidgets")

		# try to find gtk3 (this is based on wxWidget's cmake: wxWidgets/build/cmake/modules/FindGTK3.cmake)
		find_package(PkgConfig REQUIRED)
		pkg_check_modules(GTK3 QUIET gtk+-3.0)
		if(NOT GTK3_FOUND)
			message(FATAL_ERROR "wxWidgets needs gtk3 and libSM, make sure you have it with e.g.:\n"
			                    "\tdebian 'apt-get install libgtk-3-dev libsm-dev build-essential'\n"
			                    "\tcentos 'yum install gtk3-devel libSM-devel'\n")
		endif()

		# static linking has the same issue as hdf5 (the gtk .a file references commands in a .so so -ld is needed)
		if(NOT EMSPHINX_BUILD_SHARED)
			target_link_libraries(emsphinx_wx INTERFACE ${CMAKE_DL_LIBS})
		endif()
	endif()

	if(APPLE)
		set(wxUSE_WEBKIT OFF CACHE BOOL "use wxWebKitCtrl (Mac-only, use wxWebView instead)")
		set(wxUSE_WEBVIEW_WEBKIT OFF CACHE BOOL "use wxWebView WebKit background")
		set(wxUSE_LIBSDL OFF CACHE BOOL "Use SDL for wxSound implementation.")
	endif()

	FetchContent_MakeAvailable(wxWidgets)
	if(APPLE AND EMSPHINX_RELEASE_VERSION)
		# wxWidgets embeds narrow and wide __FILE__ strings in diagnostics.
		# All linked wx libraries and the application consume wxbase.
		target_compile_options(wxbase PUBLIC
			"$<BUILD_INTERFACE:-ffile-prefix-map=${wxwidgets_SOURCE_DIR}=wxWidgets>")
	endif()
	if(NOT wxBUILD_SHARED)
		# Build only the linked libraries and keep wx-config, headers and
		# static archives out of the application install.
		set_property(DIRECTORY "${wxwidgets_SOURCE_DIR}" PROPERTY EXCLUDE_FROM_ALL TRUE)
	endif()
	if(TARGET wx::propgrid)
		target_link_libraries(emsphinx_wx INTERFACE wx::propgrid wx::html wx::core wx::base)
	else()
		target_link_libraries(emsphinx_wx INTERFACE propgrid html core base)
	endif()
else()
	find_package(wxWidgets REQUIRED COMPONENTS propgrid html core base)
	if(TARGET wxWidgets::wxWidgets)
		target_link_libraries(emsphinx_wx INTERFACE wxWidgets::wxWidgets)
	else()
		# FindwxWidgets before CMake 3.27 exposes variables only.
		target_include_directories(emsphinx_wx SYSTEM INTERFACE ${wxWidgets_INCLUDE_DIRS})
		target_compile_definitions(emsphinx_wx INTERFACE ${wxWidgets_DEFINITIONS}
			"$<$<CONFIG:Debug>:${wxWidgets_DEFINITIONS_DEBUG}>")
		target_compile_options(emsphinx_wx INTERFACE ${wxWidgets_CXX_FLAGS})
		target_link_directories(emsphinx_wx INTERFACE ${wxWidgets_LIBRARY_DIRS})
		target_link_libraries(emsphinx_wx INTERFACE ${wxWidgets_LIBRARIES})
	endif()
endif()
