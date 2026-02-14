#pragma once

#if EMSPHINX_USE_KOKKOS
#include <Kokkos_Core.hpp>
#define EX_INLINE KOKKOS_INLINE_FUNCTION
template<class T> using ex_view1d = Kokkos::View<T*>;
template<class T> using ex_view2d = Kokkos::View<T**>;
#else
#define EX_INLINE inline
#define EX_LAMBDA
#include <vector>
template<class T> using ex_view1d = std::vector<T>;
template<class T> using ex_view2d = std::vector<std::vector<T>>;
#endif