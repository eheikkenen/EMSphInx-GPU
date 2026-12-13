#include <cstdlib>
#include <iostream>
#include <map>
#include <string>

#include "portability/options.hpp"

int main() {
    using namespace emsphinx;
    std::map<std::string, std::string> env;
    const auto lookup = [&env](const char* key) -> const char* {
        const auto it = env.find(key);
        return it == env.end() ? nullptr : it->second.c_str();
    };

    bool pass = true;
    const auto check = [&pass](bool condition, const char* description) {
        if(condition) return;
        std::cerr << "Runtime options failed check for " << description << '\n';
        pass = false;
    };

    const RuntimeOptions defaults(lookup);
    check(defaults.gridSide == 0, "default correlation grid");
    env["EMSPHINX_GRID_SIDE"] = "240";
    check(RuntimeOptions(lookup).gridSide == 240, "explicit grid size");
    for(const char* invalid : {"-1", "", "3.5", "60x", "4294967296"}) {
        env["EMSPHINX_GRID_SIDE"] = invalid;
        try {
            (void)RuntimeOptions(lookup);
            check(false, "invalid grid size accepted");
        } catch(const std::invalid_argument&) {}
    }
    env.clear();
    check(defaults.gpuPatterns == -1, "automatic GPU group width");
    for(int width : {0, 1, 2, 4}) {
        env["EMSPHINX_GPU_PATTERNS"] = std::to_string(width);
        check(RuntimeOptions(lookup).gpuPatterns == width, "explicit GPU group width");
    }
    env["EMSPHINX_GPU_PATTERNS"] = "3";
    check(RuntimeOptions(lookup).gpuPatterns == -1, "unsupported GPU group width");
#ifdef EMSPHINX_USE_CUFFT
    check(defaults.fftBackend == FFTBackend::CuFFTPreferred, "default cuFFT preference");
#else
    check(defaults.fftBackend == FFTBackend::FFTW, "default FFTW backend");
#endif
    check(defaults.computeBackend == ComputeBackend::CPU, "default compute backend");
    check(defaults.shtPrecision == ShtPrecision::Native, "default SHT precision");
    check(defaults.cufftFull3d && defaults.gpuBatchedFft && defaults.gpuGnShared && defaults.precomputeFm
          && defaults.gpuNormFast && defaults.ompAffinityDefaults, "enabled defaults");
    check(!defaults.gpuDebug && !defaults.gpuBackproject && !defaults.profileStages, "disabled defaults");
    check(defaults.gpuThreadsPerBlock == 256 && defaults.batchScale == 1.0, "default tuning values");

    env = {
        {"EMSPHINX_USE_CUFFT", "0"},
        {"EMSPHINX_GPU_COMPUTE", "1"},
        {"EMSPHINX_GPU_BATCHED_FFT", "0"},
        {"EMSPHINX_MIXED_SHT", "1"},
        {"EMSPHINX_CUFFT_FULL3D", "0"},
        {"EMSPHINX_GPU_DEBUG", "1"},
        {"EMSPHINX_GPU_GN_PRE", "0"},
        {"EMSPHINX_PRECOMP_FM", "0"},
        {"EMSPHINX_GPU_NORM_FAST", "0"},
        {"EMSPHINX_GPU_BACKPROJECT", "1"},
        {"EMSPHINX_PROFILE_STAGES", "1"},
        {"EMSPHINX_OMP_AFFINITY_DEFAULTS", "0"},
        {"EMSPHINX_GPU_TPB", " 128suffix"},
        {"EMSPHINX_BATCH_SCALE", "2.5suffix"},
    };
    const RuntimeOptions configured(lookup);
    check(configured.fftBackend == FFTBackend::FFTW, "cuFFT disable override");
    check(configured.computeBackend == ComputeBackend::GPU, "GPU compute opt-in");
    check(configured.shtPrecision == ShtPrecision::Mixed, "mixed precision opt-in");
    check(!configured.cufftFull3d && !configured.gpuBatchedFft && !configured.gpuGnShared && !configured.precomputeFm
          && !configured.gpuNormFast && !configured.ompAffinityDefaults, "disable overrides");
    check(configured.gpuDebug && configured.gpuBackproject && configured.profileStages, "enable overrides");
    check(configured.gpuThreadsPerBlock == 128 && configured.batchScale == 2.5, "numeric prefixes");

    env["EMSPHINX_GPU_DEBUG"] = "true";
    env["EMSPHINX_PRECOMP_FM"] = "";
    env["EMSPHINX_OMP_AFFINITY_DEFAULTS"] = "false";
    env["EMSPHINX_GPU_TPB"] = "129";
    env["EMSPHINX_BATCH_SCALE"] = "1";
    const RuntimeOptions legacy(lookup);
    check(!legacy.gpuDebug && legacy.precomputeFm && legacy.ompAffinityDefaults, "legacy boolean parsing");
    check(legacy.gpuThreadsPerBlock == 256, "invalid CUDA thread block");
    check(legacy.batchScale == 16.0, "GPU auto-batch heuristic for explicit scale of one");

    for(const char* invalid : {"", "nan", "inf", "invalid", "-3", "0"}) {
        env["EMSPHINX_BATCH_SCALE"] = invalid;
        check(RuntimeOptions(lookup).batchScale == 16.0, "GPU fallback after invalid batch scale");
    }
    for(const char* invalid : {"31", "1056", "99999999999999999999999999999999999"}) {
        env["EMSPHINX_GPU_TPB"] = invalid;
        check(RuntimeOptions(lookup).gpuThreadsPerBlock == 256, "out-of-range CUDA thread block");
    }
    check(configured.batchScale == 2.5 && configured.gpuDebug, "snapshot retained after input changes");
    check(&runtimeOptions() == &runtimeOptions(), "process-wide snapshot");
    return pass ? EXIT_SUCCESS : EXIT_FAILURE;
}
