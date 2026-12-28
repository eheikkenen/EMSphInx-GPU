# FFTW and HDF5 use separate CMake builds. Keep their toolchain, target
# architecture and installation layout in sync with the host project.
include(ExternalProject)
set(EMSPHINX_EXTERNAL_CMAKE_ARGS
	"-DBUILD_SHARED_LIBS:BOOL=${EMSPHINX_BUILD_SHARED}"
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
if(DEFINED CMAKE_POLICY_VERSION_MINIMUM)
	list(APPEND EMSPHINX_EXTERNAL_CMAKE_ARGS "-DCMAKE_POLICY_VERSION_MINIMUM=${CMAKE_POLICY_VERSION_MINIMUM}")
endif()
# Bundled C libraries use absolute __FILE__ paths in diagnostics. Retain the
# filenames without exposing the build machine's directories in downloads.
function(emsphinx_library_paths out name build source)
	set(args "")
	if(EMSPHINX_RELEASE_VERSION AND NOT MSVC)
		include(CheckCCompilerFlag)
		check_c_compiler_flag("-ffile-prefix-map=/old=/new" EMSPHINX_CAN_MAP_FILE_PATHS)
		if(EMSPHINX_CAN_MAP_FILE_PATHS)
			set(flags "${CMAKE_C_FLAGS}")
			foreach(dir IN ITEMS "${build}" "${source}")
				if(dir)
					string(APPEND flags " -ffile-prefix-map=\"${dir}\"=${name}")
				endif()
			endforeach()
			list(APPEND args "-DCMAKE_C_FLAGS:STRING=${flags}")
		endif()
	endif()
	set(${out} "${args}" PARENT_SCOPE)
endfunction()

if(CMAKE_VERSION VERSION_LESS 3.26)
	set(EMSPHINX_INSTALL_BYPRODUCTS BUILD_BYPRODUCTS)
else()
	set(EMSPHINX_INSTALL_BYPRODUCTS INSTALL_BYPRODUCTS)
endif()

# On Windows the linker consumes an import library for a shared DLL.
if(NOT EMSPHINX_BUILD_SHARED)
	set(EMSPHINX_LINK_PREFIX "${CMAKE_STATIC_LIBRARY_PREFIX}")
	set(EMSPHINX_LINK_SUFFIX "${CMAKE_STATIC_LIBRARY_SUFFIX}")
elseif(WIN32)
	set(EMSPHINX_LINK_PREFIX "${CMAKE_IMPORT_LIBRARY_PREFIX}")
	set(EMSPHINX_LINK_SUFFIX "${CMAKE_IMPORT_LIBRARY_SUFFIX}")
else()
	set(EMSPHINX_LINK_PREFIX "${CMAKE_SHARED_LIBRARY_PREFIX}")
	set(EMSPHINX_LINK_SUFFIX "${CMAKE_SHARED_LIBRARY_SUFFIX}")
endif()
