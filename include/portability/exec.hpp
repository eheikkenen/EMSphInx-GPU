// portability/exec.hpp
#pragma once
#if EMSPHINX_USE_KOKKOS
  #include <Kokkos_Core.hpp>
  namespace ex {
    template<class F> inline void parallel_for(std::size_t n, F&& f){
      Kokkos::parallel_for("emsphinx_for", n, KOKKOS_LAMBDA(std::size_t i){ f(i); });
    }
  }
#else
  namespace ex {
    template<class F> inline void parallel_for(std::size_t n, F&& f){
      #pragma omp parallel for if(n>2048)
      for (ptrdiff_t i=0;i<(ptrdiff_t)n;++i) f((std::size_t)i);
    }
  }
#endif
