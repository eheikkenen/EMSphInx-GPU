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

add_executable(IndexEBSD     ${CMAKE_CURRENT_LIST_DIR}/index_ebsd.cpp    )
add_executable(MasterXcorr   ${CMAKE_CURRENT_LIST_DIR}/master_xcorr.cpp  )
add_executable(PatternRepack ${CMAKE_CURRENT_LIST_DIR}/pattern_repack.cpp)
add_executable(EBSPDims      ${CMAKE_CURRENT_LIST_DIR}/ebsp_dims.cpp     )
add_executable(mp2sht        ${CMAKE_CURRENT_LIST_DIR}/mp2sht.cpp        )
add_executable(sht2png       ${CMAKE_CURRENT_LIST_DIR}/sht2png.cpp       )
add_executable(ShtWisdom     ${CMAKE_CURRENT_LIST_DIR}/sht_wisdom.cpp    )

set(cli_targets IndexEBSD MasterXcorr PatternRepack EBSPDims mp2sht sht2png ShtWisdom)
install(TARGETS ${cli_targets} RUNTIME DESTINATION bin COMPONENT clt)

foreach(target IN ITEMS IndexEBSD MasterXcorr mp2sht sht2png)
	target_link_libraries(${target} PRIVATE EMSphInx::indexing)
endforeach()
foreach(target IN ITEMS PatternRepack EBSPDims)
	target_link_libraries(${target} PRIVATE emsphinx_runtime emsphinx_hdf5)
endforeach()
target_link_libraries(ShtWisdom PRIVATE emsphinx_fft)

if(EMSPHINX_BUILD_GUIS)
	set(icon_dir "${CMAKE_CURRENT_SOURCE_DIR}/icons")
	add_executable(EMSphInxEBSD WIN32 MACOSX_BUNDLE ${CMAKE_CURRENT_LIST_DIR}/ebsd_wizard.cpp)
	target_include_directories(EMSphInxEBSD PRIVATE "${icon_dir}")
	target_link_libraries(EMSphInxEBSD PRIVATE EMSphInx::indexing emsphinx_wx)
	if(APPLE)
		# CFBundleVersion is numeric even for development builds.
		if(Git_FOUND AND EXISTS "${PROJECT_SOURCE_DIR}/.git")
			execute_process(COMMAND "${GIT_EXECUTABLE}" rev-list --count HEAD
				WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}" OUTPUT_VARIABLE bundle_revision
				OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
		endif()
		if(NOT bundle_revision MATCHES "^[0-9]+$")
			set(bundle_revision 1)
		endif()
		set(bundle_version "0.0.${bundle_revision}")
		if(EMSPHINX_RELEASE_VERSION)
			set(bundle_version "${EMSPHINX_VERSION_NUMBER}")
			set(bundle_revision "${EMSPHINX_GIT_TIME}")
		endif()
		target_sources(EMSphInxEBSD PRIVATE "${icon_dir}/sphinx.icns")
		set_source_files_properties("${icon_dir}/sphinx.icns" PROPERTIES MACOSX_PACKAGE_LOCATION Resources)
		set_target_properties(EMSphInxEBSD PROPERTIES
			MACOSX_BUNDLE_BUNDLE_NAME "EMSphInxEBSD"
			MACOSX_BUNDLE_GUI_IDENTIFIER "org.emsoft.EMSphInxEBSD"
			MACOSX_BUNDLE_ICON_FILE "sphinx.icns"
			MACOSX_BUNDLE_BUNDLE_VERSION "${bundle_revision}"
			MACOSX_BUNDLE_SHORT_VERSION_STRING "${bundle_version}"
			MACOSX_BUNDLE_LONG_VERSION_STRING "${EMSPHINX_GIT_HASH}"
			MACOSX_BUNDLE_INFO_PLIST "${CMAKE_CURRENT_LIST_DIR}/MacOSXBundleInfo.plist.in")
	elseif(WIN32)
		target_sources(EMSphInxEBSD PRIVATE "${icon_dir}/sphinx.rc")
	endif()
	install(TARGETS EMSphInxEBSD
		RUNTIME DESTINATION bin COMPONENT gui
		BUNDLE DESTINATION . COMPONENT gui)
endif()
