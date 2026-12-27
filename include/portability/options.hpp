#pragma once

#include <charconv>
#include <stdexcept>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include "portability/refine.hpp"

namespace emsphinx {

enum class FFTBackend { FFTW, CuFFTPreferred };
enum class ComputeBackend { CPU, GPU };
enum class ShtPrecision { Native, Mixed };

// Runtime preferences. Build and device checks still determine availability.
// Scientific inputs and per-run settings are owned by the modality namelist.
struct RuntimeOptions {
    const FFTBackend fftBackend;
    const ComputeBackend computeBackend;
    const ShtPrecision shtPrecision;
    const bool cufftFull3d;
    const bool gpuBatchedFft;
    const int gpuPatterns;
    const unsigned gridSide;
    const bool gpuDebug;
    const bool gpuGnShared;
    const bool precomputeFm;
    const bool gpuNormFast;
    const bool gpuSingle;
    const bool gpuBackproject;
    const bool profileStages;
    const bool ompAffinityDefaults;
    const bool tableRefine;
    const RefineISA refineLimit;
    const int gpuThreadsPerBlock;
    const double batchScale;
    const double memoryLimit; // Gigabytes for CPU searches. Zero is unlimited, negative is automatic.

    // A supplied lookup allows independent resolution without changing the process environment.
    template <typename Lookup>
    explicit RuntimeOptions(Lookup lookup) :
        fftBackend(preferredFft(lookup("EMSPHINX_USE_CUFFT"))),
        computeBackend(isOne(lookup("EMSPHINX_GPU_COMPUTE")) ? ComputeBackend::GPU : ComputeBackend::CPU),
        shtPrecision(isOne(lookup("EMSPHINX_MIXED_SHT")) ? ShtPrecision::Mixed : ShtPrecision::Native),
        cufftFull3d(!isZero(lookup("EMSPHINX_CUFFT_FULL3D"))),
        gpuBatchedFft(!isZero(lookup("EMSPHINX_GPU_BATCHED_FFT"))),
        gpuPatterns(patternsPerLaunch(lookup("EMSPHINX_GPU_PATTERNS"))),
        gridSide(parseGridSide(lookup("EMSPHINX_GRID_SIDE"))),
        gpuDebug(isOne(lookup("EMSPHINX_GPU_DEBUG"))),
        gpuGnShared(!isZero(lookup("EMSPHINX_GPU_GN_PRE"))),
        precomputeFm(!isZero(lookup("EMSPHINX_PRECOMP_FM"))),
        gpuNormFast(!isZero(lookup("EMSPHINX_GPU_NORM_FAST"))),
        gpuSingle(!isZero(lookup("EMSPHINX_GPU_SINGLE"))),
        gpuBackproject(isOne(lookup("EMSPHINX_GPU_BACKPROJECT"))),
        profileStages(isOne(lookup("EMSPHINX_PROFILE_STAGES"))),
        ompAffinityDefaults(!isZero(lookup("EMSPHINX_OMP_AFFINITY_DEFAULTS"))),
        tableRefine(isOne(lookup("EMSPHINX_REFINE_TABLE"))),
        refineLimit(parseRefineLimit(lookup("EMSPHINX_REFINE_CPU"))),
        gpuThreadsPerBlock(threadsPerBlock(lookup("EMSPHINX_GPU_TPB"))),
        batchScale(autoBatchScale(lookup("EMSPHINX_BATCH_SCALE"), computeBackend)),
        memoryLimit(parseMemoryLimit(lookup("EMSPHINX_MEMORY_GB")))
    {}

private:
    static bool isOne(const char* value) { return value && std::strcmp(value, "1") == 0; }
    static bool isZero(const char* value) { return value && std::strcmp(value, "0") == 0; }

    static FFTBackend preferredFft(const char* value) {
#ifdef EMSPHINX_USE_CUFFT
        if(!isZero(value)) return FFTBackend::CuFFTPreferred;
#else
        (void)value;
#endif
        return FFTBackend::FFTW;
    }

    static RefineISA parseRefineLimit(const char* value) {
        if(!value || !*value || !std::strcmp(value, "auto") || !std::strcmp(value, "avx512"))
            return RefineISA::AVX512;
        if(!std::strcmp(value, "avx2")) return RefineISA::AVX2;
        if(!std::strcmp(value, "portable")) return RefineISA::Portable;
        throw std::invalid_argument("EMSPHINX_REFINE_CPU must be auto, portable, avx2 or avx512");
    }

    static unsigned parseGridSide(const char* value) {
        if(!value) return 0;
        unsigned side = 0;
        const auto end = value + std::strlen(value);
        const auto result = std::from_chars(value, end, side);
        if(result.ec != std::errc() || result.ptr != end)
            throw std::invalid_argument("EMSPHINX_GRID_SIDE must be a nonnegative integer");
        return side;
    }

    static double parseMemoryLimit(const char* value) {
        if(!value || !*value) return -1;
        char* end = nullptr;
        const double limit = std::strtod(value, &end);
        if(*end || !std::isfinite(limit) || limit < 0)
            throw std::invalid_argument("EMSPHINX_MEMORY_GB must be a finite nonnegative number");
        return limit;
    }

    static int patternsPerLaunch(const char* value) {
        if(isZero(value)) return 0;
        if(isOne(value)) return 1;
        if(value && std::strcmp(value, "2") == 0) return 2;
        if(value && std::strcmp(value, "4") == 0) return 4;
        return -1; // Select a width from the FFT dimensions.
    }

    static int threadsPerBlock(const char* value) {
        // Retain the legacy numeric prefix syntax.
        const long threads = value ? std::strtol(value, nullptr, 10) : 0;
        if(threads >= 32 && threads <= 1024 && threads % 32 == 0) return static_cast<int>(threads);
        return 256;
    }

    static double autoBatchScale(const char* value, const ComputeBackend backend) {
        const double scale = value ? std::strtod(value, nullptr) : 1.0;
        if(std::isfinite(scale) && scale > 0.0 && scale != 1.0) return scale;
        // The GPU heuristic also applies when the configured scale is exactly one.
        return backend == ComputeBackend::GPU ? 16.0 : 1.0;
    }
};

// The normal entry points resolve preferences at startup. Direct library users
// resolve them lazily on first use.
inline const RuntimeOptions& runtimeOptions() {
    static const RuntimeOptions options([](const char* key) { return std::getenv(key); });
    return options;
}

}
