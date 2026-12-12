#include "util/fft.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

#if defined(EMSPHINX_USE_CUFFT) && defined(EM_USE_D)
// Compare all output samples against the strided inverse, including the
// columns reconstructed by periodicity. Reconfigure one plan repeatedly.
static bool testBatchedInverse(int n) {
    fft::SepRealFFT3D<double> plan(n, fft::flag::Plan::Estimate);
    auto* state = plan.gpuState.get();
    if(!state || !state->ready) return true; // CUDA is optional at runtime.
    const int h = n / 2 + 1;
    const size_t count = size_t(n) * n * h;
    std::vector<double> expected(count), actual(count + 1, -1);
    for(int step : {2, 3, 4, 6, 6, 2}) {
        // An even, padded grid has no Nyquist plane in the assembled data.
        const int planes = ((n + 1) / 2 + step - 1) / step;
        std::vector<std::complex<double>> full(count), packed(size_t(planes) * n * n);
        full[0] = packed[0] = step;
        for(int i = 1; i < planes; ++i) {
            for(int y = 0; y < n; ++y) for(int z = 0; z < n; ++z) {
                const std::complex<double> value((i + 2*y + z) % 7, (3*i + y + 2*z) % 5);
                full[(z*n + y)*h + i*step] = packed[(i*n + y)*n + z] = value;
            }
        }
        if(!state->inverse(full.data(), expected.data(), step) ||
           !state->preparePacked(planes, step) ||
           cudaSuccess != cudaMemcpyAsync(state->dSpec.get(), packed.data(), packed.size() * sizeof(packed[0]),
                                          cudaMemcpyHostToDevice, state->stream.get()) ||
           !state->inverseDevice(actual.data(), step, true, true)) return false;
        if(actual.back() != -1 || !std::equal(expected.begin(), expected.end(), actual.begin(),
                [](double a, double b) { return std::abs(a - b) < 1e-8; })) {
            std::cerr << "Incorrect batched inverse for side " << n << " and stride " << step << '\n';
            return false;
        }
    }
    return true;
}
#endif

int main() {
#if defined(EMSPHINX_USE_CUFFT) && defined(EM_USE_D)
    for(int n : {12, 15, 16, 25, 32, 45}) {
        if(!testBatchedInverse(n)) return 1;
    }
#endif
    for(size_t n : {size_t(0), size_t(1), std::numeric_limits<size_t>::max()}) {
        try {
            fft::SepRealFFT3D<double> invalid(n, fft::flag::Plan::Estimate);
            return 1;
        } catch(const std::invalid_argument&) {}
    }

    // A DC-only spectrum gives a constant unnormalized inverse. Reuse the
    // same plans with a different input, alternating full and strided paths.
    for(size_t n : {7u, 8u}) {
        fft::SepRealFFT3D<double> plan(n, fft::flag::Plan::Estimate);
        const size_t count = n * n * (n / 2 + 1);
        fft::vector<std::complex<double>> spectrum(count);
        fft::vector<double> output(count + 1);
        for(int pass = 1; pass <= 3; ++pass) {
            std::fill(spectrum.begin(), spectrum.end(), std::complex<double>{});
            spectrum.front() = pass;
            std::fill(output.begin(), output.end(), -1.0);
            plan.inverse(spectrum.data(), output.data(), pass == 2 ? 1 : 2);
#ifdef EMSPHINX_USE_CUFFT
            if(auto* state = plan.gpuState.get(); state && state->ready) {
                if(pass == 1 && (state->pXYZ.get() || state->dReal.capacity() != count)) return 1;
                if(state->pXYZ.get() && state->dReal.capacity() < n * n * n) return 1;
            }
#endif
            if(output.back() != -1.0 || !std::all_of(output.begin(), output.end() - 1,
                    [pass](double value) { return std::abs(value - pass) < 1e-10; })) {
                std::cerr << "Incorrect inverse for side " << n << " on pass " << pass << '\n';
                return 1;
            }
        }
    }
}
