set(EMSPHINX_KOKKOS_GIT_TAG "4.1.00" CACHE STRING "Pinned Kokkos git tag")
FetchContent_Declare(kokkos
	GIT_REPOSITORY https://github.com/kokkos/kokkos.git
	GIT_TAG "${EMSPHINX_KOKKOS_GIT_TAG}")

# Keep Serial available alongside optional OpenMP or CUDA execution.
set(Kokkos_ENABLE_SERIAL ON CACHE BOOL "Enable Kokkos Serial backend")
FetchContent_MakeAvailable(kokkos)
target_link_libraries(emsphinx_runtime INTERFACE Kokkos::kokkos)
target_compile_definitions(emsphinx_runtime INTERFACE EMSPHINX_USE_KOKKOS)
