#include "util/fft.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <future>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <thread>
#include <utility>
#include <vector>

#if defined(EMSPHINX_USE_CUFFT) && defined(EM_USE_D)
#include "cuda/fft.cuh"

// Compare all output samples against the strided inverse, including the
// columns reconstructed by periodicity. Reconfigure one plan repeatedly.
static bool testBatchedInverse(int n) {
    fft::SepRealFFT3D<double> plan(n, fft::flag::Plan::Estimate);
    auto* state = plan.gpuState.get();
    if(!state || !state->ready) return true; // CUDA is optional at runtime.
    const int h = n / 2 + 1;
    const size_t count = size_t(n) * n * h;
    // Starting in compact mode must not allocate the generic plans or a
    // full input spectrum. The first general inverse below grows it.
    if(state->dSpec.capacity() || state->dReal.capacity() || state->pX.get()) return false;
    if(n % 2) {
        // Pairing on odd sides uses the real buffer for the last inverse.
        // The spectrum only needs to hold the active orders of two patterns.
        // Groups use the queue's buffers instead of this worker's own.
        const int planes = (h + 3) / 4;
        if(!state->preparePacked(planes, 4, 2, true) || state->dSpec.capacity() || state->dReal.capacity() ||
           state->queue->spectrum.capacity() != size_t(2) * planes * n * n) return false;
    }
    if(n >= 12 && n % 3 == 0) {
        const int planes = ((n + 1) / 2 + 2) / 3;
        const size_t previousWork = state->packedWork.capacity();
        if(!state->preparePacked(planes, 3, 1, true) || state->pX.get() ||
           state->dSpec.capacity() || state->queue->spectrum.capacity() >= count ||
           state->packedWork.capacity() != std::max({previousWork, state->packedX.workspaceBytes(),
               state->packedY.workspaceBytes(), state->packedZ.workspaceBytes()})) return false;
    }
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

        // Exercise the compact peak search with distinct patterns. The first
        // is zero everywhere and must pick index zero, even across tied blocks.
        const int period = n / std::gcd(n, step);
        const int batch = step == 2 ? 4 : 2;
        std::vector<std::complex<double>> group(batch * packed.size());
        std::vector<double> scale(count);
        for(size_t i = 0; i < count; ++i) scale[i] = 1.0 + (i / n + i % period) * 0.001;
        for(int b = 1; b < batch; ++b) {
            std::copy(packed.begin(), packed.end(), group.begin() + b * packed.size());
            group[b * packed.size()] += b;
        }
        emsphinx::cuda::DeviceBuffer<double> deviceScale;
        const auto stream = state->stream.get();
        if(!state->preparePacked(planes, step, batch, true) ||
           deviceScale.reserve(count) != cudaSuccess ||
           cudaMemcpyAsync(deviceScale.get(), scale.data(), count * sizeof(double), cudaMemcpyHostToDevice, stream)) return false;
        auto turn = state->beginGroup();
        if(!turn || cudaMemcpyAsync(state->queue->spectrum.get(), group.data(), group.size() * sizeof(group[0]),
                                    cudaMemcpyHostToDevice, state->queue->stream.get()) ||
           !state->enqueuePeaks(deviceScale.get())) return false;
        turn.unlock();
        const auto* peaks = state->waitPeaks();
        if(!peaks) return false;
        for(int b = 0; b < batch; ++b) {
            auto value = [&](int i) { return b ? (actual[i] + b) * scale[i] : 0.0; };
            int best = 0;
            for(int i = 1; i < int(count); ++i) if(value(i) > value(best)) best = i;
            if(peaks[b].maximum.key != best || !(std::abs(peaks[b].maximum.value - value(best)) < 1e-8)) {
                std::cerr << "Incorrect batch peak for side " << n << " and stride " << step << '\n';
                return false;
            }
            for(int i = 0; i < 27; ++i) {
                int z = (best / (n*n) + i / 9 - 1 + n) % n;
                const int shift = z >= h ? n / 2 : 0;
                if(z >= h) z = n - z;
                const int y = (best / n + i / 3 % 3 - 1 + shift + n) % n;
                const int x = (best + i % 3 - 1 + shift + n) % n;
                if(!(std::abs(peaks[b].neighbors[i] - value((z*n+y)*n+x)) < 1e-8)) {
                    std::cerr << "Incorrect peak neighborhood for side " << n << " and stride " << step << '\n';
                    return false;
                }
            }
        }

        // The single-precision search may pick another point within rounding
        // error, but it has to list every point inside the margin.
        constexpr float margin = 0.02f;
        constexpr double rounding = 1e-5;
        std::vector<std::complex<float>> groupF(group.size());
        std::vector<float> scaleF(count);
        std::transform(group.begin(), group.end(), groupF.begin(), [](const std::complex<double>& v) {
            return std::complex<float>(float(v.real()), float(v.imag())); });
        std::transform(scale.begin(), scale.end(), scaleF.begin(), [](double v) { return float(v); });
        emsphinx::cuda::DeviceBuffer<float> deviceScaleF;
        if(!state->preparePacked<float>(planes, step, batch, true) || state->enqueuePeaks(deviceScale.get()) ||
           deviceScaleF.reserve(count) != cudaSuccess ||
           cudaMemcpyAsync(deviceScaleF.get(), scaleF.data(), count * sizeof(float), cudaMemcpyHostToDevice, stream)) return false;
        turn = state->beginGroup();
        if(!turn || cudaMemcpyAsync(state->queue->spectrum.get(), groupF.data(), groupF.size() * sizeof(groupF[0]),
                                    cudaMemcpyHostToDevice, state->queue->stream.get()) ||
           !state->enqueuePeaks(deviceScaleF.get(), margin)) return false;
        turn.unlock();
        if(!(peaks = state->waitPeaks())) return false;
        for(int b = 0; b < batch; ++b) {
            const auto& peak = peaks[b];
            auto value = [&](int i) { return b ? (actual[i] + b) * scale[i] : 0.0; };
            double best = 0;
            for(int i = 0; i < int(count); ++i) best = std::max(best, value(i));
            // The compact search visits one period of each row and skips
            // points that stand for the same rotation on a real correlation grid.
            auto listed = [&](int i) { return i % n < period && !emsphinx::accelerator::repeatsRotation(i, n); };
            int least = 0, most = 0;
            if(b) for(int i = 0; i < int(count); ++i) if(listed(i)) {
                least += value(i) >= best * (1 - margin + rounding);
                most += value(i) >= best * (1 - margin - rounding);
            }
            bool pass = std::abs(peak.maximum.value - best) <= best * rounding &&
                        value(peak.maximum.key) >= best * (1 - rounding) &&
                        (b || !peak.maximum.key) && peak.candidates >= least && peak.candidates <= most;
            std::vector<int> keys(peak.keys, peak.keys + std::min(peak.candidates, emsphinx::accelerator::peakCandidates));
            std::sort(keys.begin(), keys.end());
            pass = pass && std::adjacent_find(keys.begin(), keys.end()) == keys.end() &&
                   std::all_of(keys.begin(), keys.end(), [&](int i) {
                       return i >= 0 && i < int(count) && listed(i) && value(i) >= best * (1 - margin - rounding); });
            if(!pass) {
                std::cerr << "Incorrect single-precision peak for side " << n << " and stride " << step << '\n';
                return false;
            }
        }
    }
    return true;
}

// The workers' streams don't wait for the default stream, where cuFFT sets up
// new plans. Starting a transform before that is done can crash. Another busy
// thread, like the other workers in a scan, makes most plans finish late.
static bool testPlanSetup() {
    emsphinx::cuda::Stream stream;
    emsphinx::cuda::DeviceBuffer<char> buffer;
    constexpr size_t bytes = size_t(1) << 28;
    if(stream.create(cudaStreamNonBlocking) != cudaSuccess || buffer.reserve(bytes) != cudaSuccess) return false;
    std::atomic<bool> stop{false};
    std::thread other([&] {
        while(!stop) {
            for(int i = 0; i < 4; ++i) cudaMemsetAsync(buffer.get(), i, bytes, stream.get());
            cudaStreamSynchronize(stream.get());
        }
    });
    bool pass = true;
    int length[] = {32}, spectrum[] = {17};
    for(int i = 0; i < 40 && pass; ++i) {
        emsphinx::accelerator::CufftPlan plan;
        const auto result = i % 2 ? plan.plan3d(32, CUFFT_Z2D)
                                  : plan.planMany(1, length, spectrum, 1, 17, length, 1, 32, CUFFT_Z2D, 32, true);
        pass = result == CUFFT_SUCCESS && cudaStreamQuery(cudaStreamLegacy) == cudaSuccess;
    }
    stop = true;
    other.join();
    return pass;
}

// Workers of different sizes submit back to back on the shared queue. Every
// result has to match the one found while no other worker was running.
static bool testSharedQueue() {
    using emsphinx::accelerator::Peak;
    constexpr int step = 3, batch = 2;
    struct Worker {
        emsphinx::accelerator::Handle<emsphinx::accelerator::Plan> plan;
        std::vector<std::complex<float>> spectra[2];
        std::vector<Peak> expected[2];
        emsphinx::cuda::DeviceBuffer<float> scales[2], scale;
        int planes;

        explicit Worker(int n) : plan(emsphinx::accelerator::makePlan(n, n / 2 + 1)),
                                 planes(((n + 1) / 2 + step - 1) / step) {}

        void upload(int seed) {
            const int n = plan->vN;
            std::mt19937 gen(seed);
            std::uniform_real_distribution<float> dist(-1, 1);
            for(int i = 0; i < 2; ++i) {
                spectra[i].resize(size_t(batch) * planes * n * n);
                for(auto& v : spectra[i]) v = {dist(gen), dist(gen)};
                std::vector<float> values(size_t(n) * n * (n / 2 + 1));
                for(auto& v : values) v = 2 + dist(gen);
                if(scale.reserve(values.size()) != cudaSuccess || scales[i].reserve(values.size()) != cudaSuccess ||
                   cudaMemcpyAsync(scales[i].get(), values.data(), values.size() * sizeof(float),
                                   cudaMemcpyHostToDevice, plan->stream.get()) != cudaSuccess ||
                   cudaStreamSynchronize(plan->stream.get()) != cudaSuccess)
                    throw std::runtime_error("Failed to upload scales");
            }
        }

        const Peak* run(int i) {
            auto& state = *plan;
            // Deliver part of the input late. The group has to wait for it.
            const auto late = [](void*) {
                const auto end = std::chrono::steady_clock::now() + std::chrono::microseconds(200);
                while(std::chrono::steady_clock::now() < end);
            };
            if(!state.preparePacked<float>(planes, step, batch, true) ||
               cudaLaunchHostFunc(state.stream.get(), late, nullptr) != cudaSuccess ||
               cudaMemcpyAsync(scale.get(), scales[i].get(), scales[i].capacity() * sizeof(float),
                               cudaMemcpyDeviceToDevice, state.stream.get()) != cudaSuccess) return nullptr;
            auto turn = state.beginGroup();
            if(!turn ||
               cudaMemcpyAsync(state.queue->spectrum.get(), spectra[i].data(), spectra[i].size() * sizeof(spectra[i][0]),
                               cudaMemcpyHostToDevice, state.queue->stream.get()) != cudaSuccess ||
               !state.enqueuePeaks(scale.get())) return nullptr;
            turn.unlock();
            return state.waitPeaks();
        }
    };

    std::vector<std::unique_ptr<Worker>> workers;
    // Only skip when CUDA is unavailable from the start, before any uploads.
    for(int n : {12, 15, 25, 45, 32, 45, 15, 25}) {
        auto worker = std::make_unique<Worker>(n);
        if(!worker->plan || !worker->plan->ready) return workers.empty();
        workers.push_back(std::move(worker));
    }

    // Start together so ThreadSanitizer can check concurrent buffer growth.
    std::vector<std::thread> threads;
    threads.reserve(workers.size());
    std::atomic<size_t> ready{0}, done{0};
    for(auto& worker : workers) {
        threads.emplace_back([&, w = worker.get()] {
            ++ready;
            while(ready.load() != workers.size()) std::this_thread::yield();
            if(w->plan->preparePacked<float>(w->planes, step, batch, true)) ++done;
        });
    }
    for(auto& thread : threads) thread.join();
    if(done != workers.size()) return false;

    int seed = 0;
    for(auto& worker : workers) {
        if(worker->plan->queue != workers.front()->plan->queue) return false;
        worker->upload(seed++);
        for(int i = 0; i < 2; ++i) {
            const auto* peaks = worker->run(i);
            if(!peaks) return false;
            worker->expected[i].assign(peaks, peaks + batch);
        }
    }
    std::vector<std::future<bool>> results;
    auto repeat = [=](Worker* worker) {
        for(int i = 0; i < 200; ++i) {
            const auto* peaks = worker->run(i % 2);
            if(!peaks || !std::equal(peaks, peaks + batch, worker->expected[i % 2].begin(), [](const Peak& a, const Peak& b) {
                return a.maximum.key == b.maximum.key && a.maximum.value == b.maximum.value &&
                       std::equal(a.neighbors, a.neighbors + 27, b.neighbors); })) return false;
        }
        return true;
    };
    for(auto& worker : workers) results.push_back(std::async(std::launch::async, repeat, worker.get()));
    bool pass = true;
    for(auto& result : results) pass = result.get() && pass;
    return pass;
}

static bool testReadbackFallback() {
    constexpr size_t n = 12, count = n * n * (n / 2 + 1);
    fft::SepRealFFT3D<double> plan(n, fft::flag::Plan::Estimate);
    auto* state = plan.gpuState.get();
    if(!state || !state->ready) return true;
    fft::vector<std::complex<double>> spectrum(count);
    fft::vector<double> result(count);
    spectrum.front() = 2;
    // An invalid read destination must drain pending work and retire this
    // plan. The next input on the same object should run through FFTW.
    if(state->inverse(spectrum.data(), nullptr, 2, true) || state->ready ||
       state->dSpec.capacity() || state->dReal.capacity() || state->stream.get()) return false;
    spectrum.front() = 3;
    plan.inverse(spectrum.data(), result.data(), 2);
    return std::all_of(result.begin(), result.end(), [](double v) { return std::abs(v - 3) < 1e-10; });
}
#endif

int main() {
    // Metal retries discard large real and complex grids by swapping with an empty vector.
    fft::vector<double> grid(8, 2.0);
    fft::vector<double>().swap(grid);
    if(grid.capacity() != 0) return 1;
#if defined(EMSPHINX_USE_CUFFT) && defined(EM_USE_D)
    int devices = 0;
    if(cudaGetDeviceCount(&devices) == cudaSuccess && devices > 0 && !testPlanSetup()) {
        std::cerr << "A new FFT plan was returned before its setup was done\n";
        return 1;
    }
    if(!testSharedQueue()) {
        std::cerr << "Shared FFT queue setup or peak comparison failed\n";
        return 1;
    }
    for(int n : {12, 15, 16, 25, 32, 45}) {
        if(!testBatchedInverse(n)) {
            std::cerr << "Batched inverse failed for side " << n << '\n';
            return 1;
        }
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
#if defined(EMSPHINX_USE_CUFFT) && defined(EM_USE_D)
    if(!testReadbackFallback()) {
        std::cerr << "FFT fallback failed after a rejected readback\n";
        return 1;
    }
#endif
}
