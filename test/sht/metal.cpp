// Verify the unrefined GPU samples too: CPU refinement can hide FFT errors.
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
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
    // Only the angle beta matters here. The maximum lies on the poles, where
    // the first row stands for the whole slice. Even grids sample both poles.
    const int ties = int(side / std::gcd(side, fold)) * (side % 2 ? 1 : 2);
    check(tied && std::min(tied->candidates, accelerator::peakCandidates + 1) ==
                  std::min(ties, accelerator::peakCandidates + 1), "wrong number of ties");
    const bool retry = tied->candidates > accelerator::peakCandidates;
    double expected[3], actual[3];
    const double ref = first.correlate(a.data(), expected, false);
    const double settled = first.batchPeak(*tied, a.data(), actual);
    check(std::abs(settled - ref) <= 1e-6 * ref, "tie changed the maximum");
    check(!retry || (settled == ref && std::equal(expected, expected + 3, actual)),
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
// Exactly representable factors let us put a peak at either pole and check
// every wrapped neighbor without relying on a random peak location. They stay
// below the peak on large grids and reach their minimum only at the origin.
static void exerciseEdges(size_t side, bool periodic) {
    const size_t height = side / 2 + 1, rows = height * side;
    constexpr size_t bw = 3, fold = 3;
    auto plan = accelerator::makePlan(side, height);
    std::vector<double> wigner(bw * bw * bw);
    Coefficients master(wigner.size()), pattern(bw * bw);
    wigner[0] = 1;
    master[0] = pattern[0] = 1;
    auto weights = accelerator::uploadWigner(wigner.data(), bw);
    auto source = accelerator::uploadMaster(plan.get(), weights.get(), master.data(), bw, fold, true);

    // Put the periodic peak in the unpaired last row. Nonperiodic factors
    // force the full transform. Their runner-up is in the first polar row,
    // which stands for the same rotations as the row with the peak.
    const size_t period = periodic ? side / fold : side;
    const size_t row = periodic ? rows - 1 : 1, col = periodic ? 0 : side - 1;
    std::vector<double> factors(rows * side);
    for (size_t i = 0; i < factors.size(); ++i) {
        const size_t sample = (i / side) * period + (i % side) % period;
        factors[i] = sample ? 2 + sample % 1000003 : 1;
    }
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
    check(peak->candidates == 1, "wrong runner-up at the edge");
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

// Place known values on a flat grid and compare every listed close call.
static void exerciseClose(size_t side) {
    std::cout << "Testing close calls on side " << side << std::endl;
    const size_t height = side / 2 + 1;
    constexpr size_t bw = 3;
    constexpr double best = 1 << 20, near = best - 8, far = best - 16; // The margin is 10.5.
    auto plan = accelerator::makePlan(int(side), int(height));
    std::vector<double> wigner(bw * bw * bw);
    Coefficients master(wigner.size()), pattern(bw * bw);
    wigner[0] = 1;
    master[0] = pattern[0] = 1;
    auto weights = accelerator::uploadWigner(wigner.data(), bw);
    auto source = accelerator::uploadMaster(plan.get(), weights.get(), master.data(), bw, 1, true);
    auto search = [&](const std::map<size_t, double>& points) {
        std::vector<double> factors(height * side * side, 1);
        for (const auto& [key, value] : points) factors[key] = value;
        auto norm = accelerator::uploadNormalization(plan.get(), factors.data(), factors.size(), bw, 1);
        check(accelerator::submit(plan.get(), weights.get(), source.get(), norm.get(),
                                  pattern.data(), false, 1, true), "close call submission");
        const auto* peak = accelerator::wait(plan.get());
        check(peak != nullptr, "missing close call");
        const size_t key = peak->maximum.key, center[3] = {key / side / side, key / side % side, key % side};
        check(peak->maximum.value == factors[key], "wrong value at the peak");
        for (size_t i = 0; i < 27; ++i)
            check(peak->neighbors[i] == factors[sphere::detail::neighborhoodIndex(center, side, 1, i / 9, i / 3 % 3, i % 3)],
                  "neighborhood is not centered on the peak");
        return *peak;
    };
    // The peak moves to the first candidate, where an exact tie is settled.
    auto expect = [&](const std::map<size_t, double>& points, std::vector<int> keys) {
        auto peak = search(points);
        check(peak.candidates == int(keys.size()), "wrong number of close calls");
        std::sort(peak.keys, peak.keys + keys.size());
        check(std::equal(keys.begin(), keys.end(), peak.keys) && peak.maximum.key == keys.front(), "wrong close calls");
    };
    // Two samples of one float2, neighbors along X, another row and one
    // sample just outside the margin.
    const size_t row = 4 * side + side % 2;
    const int a = int(row * side + 7), b = int(a + side), c = a + 1, d = int((row + 90) * side + 50);
    expect({{a, near}, {b, best}, {c, near}, {d, near}, {d + side, far}}, {a, c, b, d});
    std::map<size_t, double> points;
    std::vector<int> keys;
    for (int i = 0; i < accelerator::peakCandidates; ++i) {
        keys.push_back(int((row + 5 * i) * side + 3 * i));
        points[keys.back()] = i == 9 ? best : near;
    }
    expect(points, keys);
    // One more in a new row overflows the list of rows, one more in the
    // same row only the list of samples.
    for (size_t extra : {(row + 200) * side, size_t(keys[4] + 1)}) {
        auto more = points;
        more[extra] = near;
        check(search(more).candidates > accelerator::peakCandidates, "too many close calls were not reported");
    }
    // Every other row at a pole repeats the rotations in the first one.
    for (size_t k : {size_t(0), side / 2}) {
        if (k && side % 2) continue;
        points.clear();
        for (size_t n = 0; n < side; ++n) points[(k * side + n) * side + (side + 5 - n) % side] = best;
        check(search(points).candidates == 1, "repeated polar rotations were listed");
    }
}

// Crystals with two fold axes normal to z repeat every rotation on an even
// grid. Both copies must settle on the first one without a CPU search.
static void exerciseCopies(size_t bw, size_t side, size_t fold) {
    std::cout << "Testing symmetric copies on side " << side << ", fold " << fold << std::endl;
    std::mt19937 gen(29);
    std::uniform_real_distribution<double> random(-1, 1);
    Coefficients master(bw * bw), squared(bw * bw), mask(bw * bw), pattern(bw * bw);
    for (size_t m = 0; m < bw; m += fold)
        for (size_t j = m; j < bw; ++j)
            if ((m + j) % 2 == 0) master[m*bw+j] = random(gen);
    squared[0] = mask[0] = std::sqrt(4 * std::acos(-1.0));
    squared[2] = mask[2] = 0.15;
    Probe worker(bw, master.data(), squared.data(), true, fold, mask.data(), side);
    for (int trial = 0; trial < 6; ++trial) {
        for (size_t m = 0; m < bw; ++m)
            for (size_t j = m; j < bw; ++j) pattern[m*bw+j] = {random(gen), m ? random(gen) : 0};
        check(worker.submitBatch(pattern.data(), 1, true), "symmetric submission");
        const auto* found = worker.waitBatch();
        check(found && found->candidates == (side % 2 ? 1 : 2), "wrong number of symmetric copies");
        auto peak = *found;
        double first[3], second[3], angles[3];
        worker.batchPeak(peak, pattern.data(), first);
        if (peak.candidates == 2) {
            // Swapping the candidates and centering on the other copy must not matter.
            std::swap(peak.keys[0], peak.keys[1]);
            peak.maximum.key = std::max(peak.keys[0], peak.keys[1]);
            std::fill_n(peak.neighbors, 27, 0.0);
            worker.batchPeak(peak, pattern.data(), second);
            check(std::equal(first, first + 3, second, [](double x, double y) { return std::abs(x - y) < 1e-4; }),
                  "tie was not settled on the first copy");
        }
        const double score = worker.refinePeak(pattern.data(), first);
        const double reference = worker.correlate(pattern.data(), angles, true);
        check(std::abs(score - reference) <= 1e-10 * std::abs(reference), "symmetric copy changed the score");
    }
}

int main() {
    try {
        check(!accelerator::makePlan(17, 9), "unsupported factor did not select FFTW");
        const int largest = int(fft::fastSize(2 * 384 - 1));
        check(accelerator::makePlan(largest, largest / 2 + 1) != nullptr, "largest plan declined");
        check(!accelerator::makePlan(780, 391), "oversized plan accepted");
        exercise(12, 25, 5, true);
        exercise(10, 22, 1, false);
        exercise(13, 26, 2, false);
        exercise(21, 42, 6, true);
        exercise(32, 64, 4, true);
        exercise(32, 63, 3, false);
        // Match the full titanium grids, including the unpaired last row.
        exercise(113, 225, 6, true);
        exercise(113, 225, 4, true);
        // The larger side is the grid for bandwidth 263. A complete search
        // there would need several gigabytes for the CPU comparison.
        for (size_t side : {105, 525}) {
            exerciseEdges(side, true);
            exerciseEdges(side, false);
        }
        exerciseClose(104);
        exerciseClose(105);
        exerciseCopies(32, 64, 4);
        exerciseCopies(32, 64, 6);
        exerciseCopies(32, 63, 4);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
