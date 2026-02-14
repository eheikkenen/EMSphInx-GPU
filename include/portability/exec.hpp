// portability/exec.hpp
#pragma once
#include <type_traits>
#include <utility>
#if EMSPHINX_USE_KOKKOS
  #include <Kokkos_Core.hpp>
  namespace ex {
    template<class F>
    struct ParallelForFunctor {
      F func;
      KOKKOS_INLINE_FUNCTION void operator()(std::size_t i) const {func(i);}
    };

    template<class F> inline void parallel_for(std::size_t n, F&& f){
      using Functor = ParallelForFunctor<typename std::decay<F>::type>;
      Kokkos::parallel_for("emsphinx_for", n, Functor{std::forward<F>(f)});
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
