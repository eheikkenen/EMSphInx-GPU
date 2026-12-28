# Opt-in release staging. Keep normal developer installs unchanged.
if(POLICY CMP0177)
	cmake_policy(SET CMP0177 NEW) # Normalize the relative install paths below.
endif()
set(backend CPU)
if(TARGET emsphinx_cuda)
	set(backend CUDA)
elseif(TARGET emsphinx_metal)
	set(backend Metal)
endif()
foreach(program EMSphInxEBSD IndexEBSD)
	target_compile_definitions(${program} PRIVATE EMSPHINX_DESKTOP_PACKAGE="${backend}")
endforeach()

set(arch "${CMAKE_SYSTEM_PROCESSOR}")
set(platform "${CMAKE_SYSTEM_NAME}")
set(resources ".")
if(WIN32)
	set(arch "${CMAKE_VS_PLATFORM_NAME}")
	if(NOT arch)
		set(arch "${CMAKE_SYSTEM_PROCESSOR}")
	endif()
elseif(APPLE)
	set(platform macOS)
	if(CMAKE_OSX_ARCHITECTURES)
		string(REPLACE ";" "-" arch "${CMAKE_OSX_ARCHITECTURES}")
	endif()
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
	set(resources "share/emsphinx")
	set(EMSPHINX_DISTRO "Linux" CACHE STRING "Target distribution for the package filename")
	set(platform "${EMSPHINX_DISTRO}")
	set(CPACK_DEBIAN_PACKAGE_SECTION science)
	set(EMSPHINX_MAINTAINER "EMSphInx contributors" CACHE STRING "Debian maintainer name and contact")
	set(CPACK_DEBIAN_PACKAGE_MAINTAINER "${EMSPHINX_MAINTAINER}")
	# A prerelease must sort before the corresponding final version.
	string(REPLACE "-" "~" deb_version "${EMSPHINX_RELEASE_VERSION}")
	set(CPACK_DEBIAN_PACKAGE_VERSION "${deb_version}+git${EMSPHINX_GIT_TIME}.${EMSPHINX_GIT_HASH}")
	install(FILES "${PROJECT_SOURCE_DIR}/icons/emsphinx.desktop" DESTINATION share/applications)
	install(FILES "${PROJECT_SOURCE_DIR}/icons/sphinx.png" DESTINATION share/pixmaps RENAME emsphinx.png)
endif()
set(CPACK_PACKAGE_VERSION "${EMSPHINX_RELEASE_VERSION}")
set(CPACK_PACKAGE_FILE_NAME "EMSphInx-${EMSPHINX_RELEASE_VERSION}-g${EMSPHINX_GIT_HASH}-${platform}-${arch}-${backend}")
set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "EMSphInx EBSD indexing tools and desktop application (${backend})")
set(CPACK_PACKAGE_CHECKSUM SHA256)

option(EMSPHINX_BUNDLE_MASTERS "Include the EMsoft EBSD master pattern database" ON)
set(EMSPHINX_TITANIUM_MASTERS "" CACHE PATH "Directory containing the corrected 20 kV alpha and beta titanium masters")
if(EMSPHINX_BUNDLE_MASTERS)
	FetchContent_Declare(SHTdatabase
		URL https://codeload.github.com/EMsoft-org/SHTdatabase/tar.gz/7d41f7617fe0d1a3947b8fa3ef73072b90b011e4
		URL_HASH SHA256=419bda878143d13dea93f47bbc06d8f96f8e3c838d8662d5d48773dfcee875a2)
	FetchContent_MakeAvailable(SHTdatabase)
	set(database "${resources}/SHTdatabase")
	set(database_component "")
	if(APPLE)
		# Stage all of the app's resources in the same component, before signing.
		set(database EMSphInxEBSD.app/Contents/Resources/SHTdatabase)
		set(database_component COMPONENT gui)
	endif()
	# Never fall back to the original 20 kV pair. Its beta master lacks
	# cubic symmetry. The two corrected files are installed separately.
	set(exclusions PATTERN "Ti (alpha-titanium) * {20kV}.sht" EXCLUDE
	               PATTERN "Ti (beta-Titanium) * {20kV}.sht" EXCLUDE)
	set(titanium_note "
The 20 kV alpha and beta titanium masters are omitted. Supply corrected
masters for 20 kV titanium scans.")
	if(EMSPHINX_TITANIUM_MASTERS)
		# Replace only the two known 20 kV files. Keep the fetched tree immutable.
		function(install_titanium symmetry phase digest)
			set(name "${phase} {20kV}.sht")
			set(master "${EMSPHINX_TITANIUM_MASTERS}/${name}")
			file(SHA256 "${master}" actual)
			if(NOT actual STREQUAL digest)
				message(FATAL_ERROR "Unexpected corrected titanium master: ${name}")
			endif()
			install(FILES "${master}" DESTINATION "${database}/EBSD/${symmetry}/${phase}" ${database_component})
		endfunction()
		install_titanium(Hexagonal "Ti (alpha-titanium) [A3]" cb373364ff163a88febfd69349a0230133ca481158b1efd97009533ad50e3c11)
		install_titanium(Cubic "Ti (beta-Titanium) [A2]" c6e87d7c4205df4af994356bbdf8d18c6457d396d2d0130801ab94a44716607a)
		set(titanium_note "
The 20 kV alpha and beta titanium files were replaced with corrected
EMsoft calculations. The other 598 files are unchanged.")
	endif()
	install(DIRECTORY "${shtdatabase_SOURCE_DIR}/EBSD" DESTINATION "${database}"
		${database_component} FILES_MATCHING PATTERN "*.sht" ${exclusions})
	install(FILES "${shtdatabase_SOURCE_DIR}/LICENSE" "${shtdatabase_SOURCE_DIR}/README.md"
		"${shtdatabase_SOURCE_DIR}/DatabaseConventions.md" DESTINATION "${database}" ${database_component})
	target_compile_definitions(EMSphInxEBSD PRIVATE EMSPHINX_BUNDLE_MASTERS)
	set(master_instructions "In File > Wizard, choose Load bundled on the Master Pattern Selection
page. Search for a material and select the voltage used for your scan.

The EBSD files are based on https://github.com/EMsoft-org/SHTdatabase
at revision 7d41f76.${titanium_note}
See SHTdatabase for the license and citation guidance.
On macOS this folder is inside the app under Contents/Resources.
Please cite the references identified by the masters you use.")
else()
	set(master_instructions "Add your own .sht files in the master pattern selection step of File > Wizard.")
endif()

if(APPLE)
	# The arm64 linker signs only the executable. Seal the staged bundle for
	# local use without replacing a developer's signing identity.
	install(CODE [[
		set(app "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/EMSphInxEBSD.app")
		execute_process(COMMAND /usr/bin/codesign --display --verbose=2 "${app}"
			ERROR_VARIABLE signature RESULT_VARIABLE status)
		set(replace_adhoc "")
		if(signature MATCHES "Signature=adhoc")
			set(replace_adhoc --force)
		endif()
		if(NOT status EQUAL 0 OR replace_adhoc)
			execute_process(COMMAND /usr/bin/codesign ${replace_adhoc} --sign - --timestamp=none "${app}"
				RESULT_VARIABLE status)
			if(NOT status EQUAL 0)
				message(FATAL_ERROR "Could not sign the local app bundle at ${app}")
			endif()
		endif()
		execute_process(COMMAND /usr/bin/codesign --verify --strict "${app}" RESULT_VARIABLE status)
		if(NOT status EQUAL 0)
			message(FATAL_ERROR "Invalid code signature for ${app}")
		endif()
	]] COMPONENT gui)
endif()

# Keep all test results, caches and user data outside the install tree.
if(NOT TARGET ebsd_fixtures)
	add_executable(ebsd_fixtures test/benchmark/fixtures.cpp)
	target_link_libraries(ebsd_fixtures PRIVATE emsphinx_headers emsphinx_hdf5)
endif()
set(example "${PROJECT_BINARY_DIR}/example")
file(MAKE_DIRECTORY "${example}/input data")
add_custom_command(OUTPUT "${example}/input data/synthetic β.up2" "${example}/reference.h5"
	COMMAND ebsd_fixtures --index WORKING_DIRECTORY "${example}" DEPENDS ebsd_fixtures VERBATIM)
add_custom_target(desktop_example ALL DEPENDS "${example}/input data/synthetic β.up2" "${example}/reference.h5")
# ZIP tools can decode the regression fixture's Greek beta as a different
# character. Keep the Unicode regression and use an ASCII name in downloads.
set(sample_namelist "${PROJECT_SOURCE_DIR}/test/benchmark/index.nml")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${sample_namelist}")
file(READ "${sample_namelist}" sample_text)
string(REPLACE "synthetic β.up2" "synthetic.up2" sample_text "${sample_text}")
file(GENERATE OUTPUT "${example}/index.nml" CONTENT "${sample_text}")
install(FILES "${example}/index.nml" "${example}/reference.h5"
	DESTINATION "${resources}/example")
install(FILES "${example}/input data/synthetic β.up2"
	DESTINATION "${resources}/example/input data" RENAME synthetic.up2)
install(FILES "${PROJECT_SOURCE_DIR}/data/Ni {20kV 75.7deg}.sht"
	DESTINATION "${resources}/example/input data")

configure_file("${CMAKE_CURRENT_LIST_DIR}/README.txt.in" "${PROJECT_BINARY_DIR}/README.txt" @ONLY)
install(FILES "${PROJECT_BINARY_DIR}/README.txt" DESTINATION "${resources}")
set(notices "${resources}/licenses")
function(emsphinx_notice path name)
	install(FILES "${path}" DESTINATION "${notices}" RENAME "${name}.txt")
endfunction()
emsphinx_notice("${PROJECT_SOURCE_DIR}/license.txt" EMSphInx)
emsphinx_notice("${PROJECT_SOURCE_DIR}/include/miniz/LICENSE" miniz)
emsphinx_notice("${shtfile_SOURCE_DIR}/LICENSE" SHTfile)
foreach(dep FFTW HDF5)
	if(EMSPHINX_BUILD_${dep})
		set(dep_src "${EMSPHINX_${dep}_SOURCE_DIR}")
		if(NOT dep_src)
			if(dep STREQUAL "FFTW")
				set(dep_src "${PROJECT_BINARY_DIR}/fftwd/src/fftwd")
			else()
				set(dep_src "${PROJECT_BINARY_DIR}/hdf5/src/hdf5")
			endif()
		endif()
		emsphinx_notice("${dep_src}/COPYING" "${dep}")
	endif()
endforeach()
if(EMSPHINX_BUILD_wxWidgets)
	emsphinx_notice("${wxwidgets_SOURCE_DIR}/docs/licence.txt" wxWidgets)
	emsphinx_notice("${wxwidgets_SOURCE_DIR}/docs/lgpl.txt" wxWidgets-LGPL)
	emsphinx_notice("${wxwidgets_SOURCE_DIR}/docs/gpl.txt" wxWidgets-GPL)
endif()

if(WIN32)
	if(MSVC)
		set(CMAKE_INSTALL_SYSTEM_RUNTIME_LIBS_SKIP TRUE)
		include(InstallRequiredSystemLibraries)
		foreach(runtime msvcp140 vcruntime140 vcruntime140_1)
			install(FILES "${MSVC_CRT_DIR}/${runtime}.dll" DESTINATION bin)
		endforeach()
	endif()
	if(EMSPHINX_BUILD_wxWidgets)
		emsphinx_notice("${wxwidgets_SOURCE_DIR}/src/png/LICENSE" libpng)
		emsphinx_notice("${wxwidgets_SOURCE_DIR}/src/jpeg/README" jpeg)
		emsphinx_notice("${wxwidgets_SOURCE_DIR}/src/tiff/COPYRIGHT" libtiff)
		emsphinx_notice("${wxwidgets_SOURCE_DIR}/src/regex/COPYRIGHT" regex)
		emsphinx_notice("${wxwidgets_SOURCE_DIR}/src/zlib/README" zlib)
	endif()
	if(TARGET emsphinx_cuda)
		foreach(lib cufft cudart)
			file(GLOB dll "${CUDAToolkit_BIN_DIR}/${lib}64_*.dll" "${CUDAToolkit_BIN_DIR}/x64/${lib}64_*.dll")
			list(LENGTH dll count)
			if(NOT count EQUAL 1)
				message(FATAL_ERROR "Expected one ${lib} runtime DLL under ${CUDAToolkit_BIN_DIR}, found ${count}")
			endif()
			install(FILES ${dll} DESTINATION bin)
		endforeach()
		emsphinx_notice("${CUDAToolkit_BIN_DIR}/../EULA.txt" NVIDIA-CUDA)
	endif()
endif()
