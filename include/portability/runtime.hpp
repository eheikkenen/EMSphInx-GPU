#pragma once
#include <cstdlib>
#include <cstring>

#ifdef EMSPHINX_USE_KOKKOS
  #include <Kokkos_Core.hpp>
#endif

inline bool ex_env_enabled(const char* key, const bool defaultValue) {
  const char* value = std::getenv(key);
  if(nullptr == value || '\0' == value[0]) return defaultValue;
  return std::strcmp(value, "0") != 0;
}

inline void ex_set_default_env(const char* key, const char* value) {
  if(std::getenv(key) != nullptr) return;
#if defined(_WIN32)
  _putenv_s(key, value);
#else
  setenv(key, value, 0);
#endif
}

inline void ex_init(int& argc, char**& argv) {
#ifdef EMSPHINX_USE_KOKKOS
  // Use sane OpenMP affinity defaults unless disabled or already set by the user.
  if(ex_env_enabled("EMSPHINX_OMP_AFFINITY_DEFAULTS", true)) {
    ex_set_default_env("OMP_PROC_BIND", "spread");
    ex_set_default_env("OMP_PLACES", "threads");
  }
  Kokkos::initialize(argc, argv);
#endif
}
inline void ex_finalize() {
#ifdef EMSPHINX_USE_KOKKOS
  Kokkos::finalize();
#endif
}

// Declare before any objects that might own device memory.
namespace emsphinx {
class Runtime {
public:
    Runtime(int& argc, char**& argv) { ex_init(argc, argv); }
    ~Runtime() { ex_finalize(); }
    Runtime(const Runtime&) = delete;
    Runtime& operator=(const Runtime&) = delete;
};
}
