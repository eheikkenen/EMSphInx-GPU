#include "util/fft.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

int main() {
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
