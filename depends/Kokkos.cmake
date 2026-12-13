# depends/Kokkos.cmake
if(EMSPHINX_ENABLE_KOKKOS)
  message(STATUS "Kokkos is enabled")
  include(FetchContent)
  FetchContent_Declare(
    kokkos
    GIT_REPOSITORY https://github.com/kokkos/kokkos.git
    GIT_TAG ${EMSPHINX_KOKKOS_GIT_TAG}
  )

  set(Kokkos_ENABLE_SERIAL ON CACHE BOOL "Enable Kokkos Serial backend")
  set(Kokkos_ENABLE_OPENMP OFF CACHE BOOL "Enable Kokkos OpenMP backend")
  set(Kokkos_ENABLE_CUDA OFF CACHE BOOL "Enable Kokkos CUDA backend")

  if(Kokkos_ENABLE_CUDA)
    set(Kokkos_ENABLE_CUDA_LAMBDA ON CACHE BOOL "Enable Kokkos CUDA lambda support")
  endif()

  FetchContent_MakeAvailable(kokkos)

  target_link_libraries(emsphinx_runtime INTERFACE Kokkos::kokkos)
  target_compile_definitions(emsphinx_runtime INTERFACE EMSPHINX_USE_KOKKOS)
endif()
