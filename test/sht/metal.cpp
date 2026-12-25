// Verify the unrefined GPU samples too: CPU refinement can hide FFT errors.
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

#include "sht/sht_xcorr.hpp"

using namespace emsphinx;
using Coefficients = std::vector<std::complex<double>>;
struct Probe : sphere::NormalizedCorrelator<double> {
    using NormalizedCorrelator::NormalizedCorrelator;
    using Correlator::getXC;
};

static void check(bool ok, const char* failure) {
    if (!ok) throw std::runtime_error(failure);
}

static void compare(Probe& worker, const Coefficients& pattern, size_t side) {
    const auto* peak = worker.waitBatch();
    check(peak && !worker.waitBatch(), "expected exactly one completed search");
    double angles[3];
    worker.correlate(pattern.data(), angles, false);
    const auto& grid = worker.getXC();
    const auto& scale = worker.ncLut->rDen;
    double maximum = 0;
    for (size_t i = 0; i < grid.size(); ++i)
        maximum = std::max(maximum, grid[i] * scale[i]);
    const double tolerance = maximum * 5e-6;
    check(maximum > 0 && std::abs(peak->maximum.value - maximum) <= tolerance, "wrong maximum");
    const size_t key = peak->maximum.key;
    check(key < grid.size() && maximum - grid[key] * scale[key] <= tolerance, "wrong location");
    size_t center[3];
    sphere::detail::extractInds(key, side, center);
    for (int i = 0; i < 27; ++i) {
        const auto j = sphere::detail::neighborhoodIndex(center, side, 1, i / 9, i / 3 % 3, i % 3);
        check(std::abs(peak->neighbors[i] - grid[j] * scale[j]) <= tolerance, "wrong neighbor");
    }
}

static void exercise(size_t bw, size_t side, size_t fold, bool mirror) {
    std::cout << "Testing side " << side << ", fold " << fold << ", mirror " << mirror << std::endl;
    std::mt19937 gen(173);
    std::uniform_real_distribution<double> random(-1, 1);
    Coefficients master(bw * bw), squared(bw * bw), mask(bw * bw), a(bw * bw), b(bw * bw);
    for (size_t m = 0; m < bw; ++m) {
        for (size_t j = m; j < bw; ++j) {
            auto sample = [&] { return std::complex<double>(random(gen), m ? random(gen) : 0); };
            if (m % fold == 0 && (!mirror || (m + j) % 2 == 0)) master[m*bw+j] = sample();
            a[m*bw+j] = sample();
            b[m*bw+j] = sample();
        }
    }
    // A positive denominator that varies with the rotation.
    squared[0] = mask[0] = std::sqrt(4 * std::acos(-1.0));
    squared[2] = mask[2] = 0.15;
    Probe first(bw, master.data(), squared.data(), mirror, fold, mask.data(), side);
    check(first.batchWidth() == 1, "Metal search unavailable");
    check(!first.submitBatch(a.data(), 1, false), "accepted a double search");
    check(!first.submitBatch(a.data(), 2, true), "accepted an invalid count");
    Probe second(first);
    // Leave two commands outstanding on the same scratch buffers. Collect
    // the later one first to expose any accidental result sharing.
    check(first.submitBatch(a.data(), 1, true), "initial submission");
    check(!first.submitBatch(b.data(), 1, true), "overwrote a pending command");
    check(second.submitBatch(b.data(), 1, true), "concurrent submission");
    compare(second, b, side);
    compare(first, a, side);

    std::fill(a.begin(), a.end(), 0);
    check(first.submitBatch(a.data(), 1, true), "blank pattern submission");
    auto blank = first.waitBatch();
    check(blank && blank->maximum.value == 0 && blank->maximum.key == 0 && blank->candidates == 0,
          "blank pattern changed");
    a[0] = master[0];
    check(first.submitBatch(a.data(), 1, true), "tie submission");
    auto tied = first.waitBatch();
    check(tied && tied->candidates > accelerator::peakCandidates, "ambiguous search missed CPU retry");
    double expected[3], actual[3];
    const double ref = first.correlate(a.data(), expected, false);
    check(first.batchPeak(*tied, a.data(), actual) == ref && std::equal(expected, expected + 3, actual),
          "ambiguous search did not restore the CPU result");
}

int main() {
    try {
        check(!accelerator::makePlan(17, 9), "unsupported factor did not select FFTW");
        check(!accelerator::makePlan(1024, 513), "oversized plan accepted");
        exercise(12, 25, 5, true);
        exercise(10, 22, 1, false);
        exercise(13, 26, 2, false);
        exercise(21, 42, 6, true);
        exercise(32, 64, 4, true);
        exercise(32, 63, 3, false);
        // Match the full titanium grids, including the unpaired last row.
        exercise(113, 225, 6, true);
        exercise(113, 225, 4, true);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
