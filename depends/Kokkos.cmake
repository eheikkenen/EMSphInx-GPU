# depends/Kokkos.cmake
option(EMSPHINX_ENABLE_KOKKOS "Enable Kokkos for performance portability" OFF)
set(EMSPHINX_KOKKOS_GIT_TAG "4.1.00" CACHE STRING "Pinned Kokkos git tag")
set(EMSPHINX_KOKKOS_CUDA_ARCH "AUTO" CACHE STRING "Kokkos CUDA architecture selector (AUTO or explicit suffix like ADA89)")

set(_EMSPHINX_KOKKOS_NVIDIA_ARCHES
  KEPLER30 KEPLER32 KEPLER35 KEPLER37
  MAXWELL50 MAXWELL52 MAXWELL53
  PASCAL60 PASCAL61
  VOLTA70 VOLTA72
  TURING75
  AMPERE80 AMPERE86
  ADA89
  HOPPER90
)
set_property(CACHE EMSPHINX_KOKKOS_CUDA_ARCH PROPERTY STRINGS AUTO ${_EMSPHINX_KOKKOS_NVIDIA_ARCHES})

function(emsphinx_validate_kokkos_cuda_arch selected_arch)
  if(selected_arch STREQUAL "AUTO")
    return()
  endif()

  set(_valid_arches ${_EMSPHINX_KOKKOS_NVIDIA_ARCHES})
  list(FIND _valid_arches "${selected_arch}" _idx)
  if(_idx EQUAL -1)
    message(FATAL_ERROR
      "Invalid EMSPHINX_KOKKOS_CUDA_ARCH=${selected_arch}. "
      "Use AUTO or one of: ${_valid_arches}"
    )
  endif()
endfunction()

function(emsphinx_configure_kokkos_cuda_arch selected_arch)
  foreach(_arch IN LISTS _EMSPHINX_KOKKOS_NVIDIA_ARCHES)
    if(DEFINED Kokkos_ARCH_${_arch})
      set(Kokkos_ARCH_${_arch} OFF CACHE BOOL "Kokkos CUDA architecture selection" FORCE)
    endif()
  endforeach()

  if(NOT selected_arch STREQUAL "AUTO")
    set(Kokkos_ARCH_${selected_arch} ON CACHE BOOL "Kokkos CUDA architecture selection" FORCE)
    message(STATUS "Kokkos CUDA architecture forced to ${selected_arch}")
  else()
    message(STATUS "Kokkos CUDA architecture set to AUTO (device detection)")
  endif()
endfunction()

function(emsphinx_verify_kokkos_cuda_arch selected_arch)
  if(NOT Kokkos_ENABLE_CUDA)
    return()
  endif()

  set(_enabled_arches "")
  foreach(_arch IN LISTS _EMSPHINX_KOKKOS_NVIDIA_ARCHES)
    if(Kokkos_ARCH_${_arch})
      list(APPEND _enabled_arches ${_arch})
    endif()
  endforeach()

  list(LENGTH _enabled_arches _enabled_count)
  if(_enabled_count EQUAL 0)
    message(FATAL_ERROR "Kokkos CUDA is enabled but no Kokkos_ARCH_* CUDA architecture is active.")
  endif()

  if(NOT selected_arch STREQUAL "AUTO")
    if(NOT Kokkos_ARCH_${selected_arch})
      message(FATAL_ERROR
        "Requested EMSPHINX_KOKKOS_CUDA_ARCH=${selected_arch}, but Kokkos configured: ${_enabled_arches}"
      )
    endif()
  endif()

  if(_enabled_count GREATER 1)
    message(WARNING "Multiple Kokkos CUDA architectures enabled: ${_enabled_arches}")
  endif()

  message(STATUS "Verified Kokkos CUDA architectures: ${_enabled_arches}")
endfunction()

if(EMSPHINX_ENABLE_KOKKOS)
  message(STATUS "Kokkos is enabled")
  include(FetchContent)
  FetchContent_Declare(
    kokkos
    GIT_REPOSITORY https://github.com/kokkos/kokkos.git
    GIT_TAG ${EMSPHINX_KOKKOS_GIT_TAG}
  )

  set(Kokkos_ENABLE_SERIAL ON CACHE BOOL "Enable Kokkos Serial backend")
  set(Kokkos_ENABLE_OPENMP ON CACHE BOOL "Enable Kokkos OpenMP backend")
  set(Kokkos_ENABLE_CUDA ON CACHE BOOL "Enable Kokkos CUDA backend")
  set(Kokkos_ENABLE_CUDA_LAMBDA ON CACHE BOOL "Enable Kokkos CUDA lambda support")

  if(Kokkos_ENABLE_CUDA)
    emsphinx_validate_kokkos_cuda_arch("${EMSPHINX_KOKKOS_CUDA_ARCH}")
    emsphinx_configure_kokkos_cuda_arch("${EMSPHINX_KOKKOS_CUDA_ARCH}")
  endif()

  FetchContent_MakeAvailable(kokkos)

  if(Kokkos_ENABLE_CUDA)
    emsphinx_verify_kokkos_cuda_arch("${EMSPHINX_KOKKOS_CUDA_ARCH}")
  endif()

  add_definitions(-DEMSPHINX_USE_KOKKOS)
endif()
