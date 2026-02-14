#pragma once
#ifdef EMSPHINX_USE_KOKKOS
  #include <Kokkos_Core.hpp>
#endif

inline void ex_init(int& argc, char**& argv) {
#ifdef EMSPHINX_USE_KOKKOS
  Kokkos::initialize(argc, argv);
#endif
}
inline void ex_finalize() {
#ifdef EMSPHINX_USE_KOKKOS
  Kokkos::finalize();
#endif
}
