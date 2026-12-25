// Verify the unrefined GPU samples too: CPU refinement can hide FFT errors.
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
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

    // A pattern that single precision cannot hold must not look like a
    // device failure, which would disable Metal for the rest of the worker.
    auto same = [](double x, double y) { return x == y || (std::isnan(x) && std::isnan(y)); };
    const Coefficients invalid(bw * bw, std::numeric_limits<double>::quiet_NaN());
    Coefficients large(b);
    for (auto& v : large) v *= 0x1p200;
    for (const auto& pattern : {invalid, large}) {
        check(first.submitBatch(pattern.data(), 1, true), "unrepresentable pattern disabled Metal");
        check(!first.submitBatch(b.data(), 1, true), "overwrote an unresolved pattern");
        const auto* peak = first.waitBatch();
        check(peak && !first.waitBatch(), "expected exactly one unresolved pattern");
        const double score = first.correlate(pattern.data(), expected, false);
        check(same(first.batchPeak(*peak, pattern.data(), actual), score) &&
              std::equal(expected, expected + 3, actual, same), "unresolved pattern differs from the CPU");
        check(first.submitBatch(b.data(), 1, true), "submission after an unresolved pattern");
        compare(first, b, side);
    }
}

// A unit DC coefficient leaves the grid equal to the supplied normalization.
// Distinct, exactly representable factors let us put a peak at either pole
// and check every wrapped neighbor without relying on a random peak location.
static void exerciseEdges(bool periodic) {
    constexpr size_t side = 105, height = side / 2 + 1, rows = height * side;
    constexpr size_t bw = 3, fold = 3;
    auto plan = accelerator::makePlan(side, height);
    std::vector<double> wigner(bw * bw * bw);
    Coefficients master(wigner.size()), pattern(bw * bw);
    wigner[0] = 1;
    master[0] = pattern[0] = 1;
    auto weights = accelerator::uploadWigner(wigner.data(), bw);
    auto source = accelerator::uploadMaster(plan.get(), weights.get(), master.data(), bw, fold, true);

    // Put the periodic peak in the unpaired last row. Nonperiodic factors
    // force the full transform with the two best samples in one float2.
    const size_t period = periodic ? side / fold : side;
    const size_t row = periodic ? rows - 1 : 1, col = periodic ? 0 : side - 1;
    std::vector<double> factors(rows * side);
    for (size_t i = 0; i < factors.size(); ++i)
        factors[i] = 1 + (i / side) * period + i % period;
    constexpr double best = 1 << 20;
    for (size_t x = col; x < side; x += period) factors[row * side + x] = best;
    if (!periodic) factors[col] = best - 1;
    auto norm = accelerator::uploadNormalization(plan.get(), factors.data(), factors.size(), bw, fold);
    auto search = [&] {
        check(accelerator::submit(plan.get(), weights.get(), source.get(), norm.get(),
                                  pattern.data(), false, 1, true), "edge submission");
        const auto* peak = accelerator::wait(plan.get());
        check(peak != nullptr, "missing edge peak");
        return peak;
    };
    const auto* peak = search();
    check(peak->maximum.key == int(row * side + col) && peak->maximum.value == best, "wrong edge peak");
    check(periodic ? peak->candidates == 1 : peak->candidates > accelerator::peakCandidates,
          "wrong runner-up at the edge");
    const size_t center[3] = {row / side, row % side, col};
    for (size_t i = 0; i < 27; ++i) {
        const size_t j = sphere::detail::neighborhoodIndex(center, side, 1, i / 9, i / 3 % 3, i % 3);
        check(peak->neighbors[i] == factors[j], "wrong reflected neighbor");
    }

    // Zero padding in the final pair would beat every real sample here.
    pattern[0] = -1;
    peak = search();
    check(peak->maximum.key == 0 && peak->maximum.value == -1, "padding won the search");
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
        exerciseEdges(true);
        exerciseEdges(false);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
