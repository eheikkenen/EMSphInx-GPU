# depends/Kokkos.cmake
option(EMSPHINX_ENABLE_KOKKOS "Enable Kokkos for performance portability" OFF)

if(EMSPHINX_ENABLE_KOKKOS)
  message(STATUS "Kokkos is enabled")
  include(FetchContent)
  FetchContent_Declare(
    kokkos
    GIT_REPOSITORY https://github.com/kokkos/kokkos.git
    GIT_TAG 3.7.02
  )
  set(Kokkos_ENABLE_SERIAL ON CACHE BOOL "Enable Kokkos Serial backend")
  set(Kokkos_ENABLE_OPENMP ON CACHE BOOL "Enable Kokkos OpenMP backend")
  set(Kokkos_ENABLE_CUDA ON CACHE BOOL "Enable Kokkos CUDA backend")
  FetchContent_MakeAvailable(kokkos)
  if(Kokkos_ENABLE_CUDA)
  endif()
  add_definitions(-DEMSPHINX_USE_KOKKOS)
endif()
