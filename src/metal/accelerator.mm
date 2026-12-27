// Metal implements the refined, normalized batch search. All scalar
// correlation and all scientific inputs and outputs stay in double precision.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include "metal_shader.hpp"
#include "portability/accelerator.hpp"
#include "portability/options.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <mutex>
#include <numeric>

namespace emsphinx::accelerator {
namespace {

using Buffer = id<MTLBuffer>;
using Pipeline = id<MTLComputePipelineState>;
using Complex = std::complex<float>;

// Keep in sync with Best and Result in search.metal.
struct Partial {
    float value, second;
    uint32_t key;
};
struct Result {
    Partial best;
    float neighbors[27];
    uint32_t pairCount, candidates;
    uint32_t closePairs[peakCandidates], keys[peakCandidates];
};
static_assert(sizeof(Complex) == 8 && sizeof(Partial) == 12 && sizeof(Result) == 256);
constexpr size_t lanes = 32;
constexpr size_t maxSide = 770; // The default grid for bandwidth 384.

bool requested() {
    const auto& options = runtimeOptions();
    return options.computeBackend == ComputeBackend::GPU && options.gpuSingle &&
           options.gpuPatterns && options.gpuNormFast && options.precomputeFm;
}

void fallback(const char* reason) {
    static std::once_flag once;
    std::call_once(once, [=] {
        std::fprintf(stderr, "warning: Metal search unavailable (%s), falling back to FFTW\n", reason);
    });
}

id<MTLDevice> device() {
    static id<MTLDevice> gpu = MTLCreateSystemDefaultDevice();
    return gpu;
}

Buffer allocate(size_t bytes, MTLResourceOptions options = MTLResourceStorageModeShared) {
    auto gpu = device();
    // Scratch is shared across all workers of a phase. Leave space for
    // the double host tables, FFTW retries and the rest of the application.
    const auto budget = gpu.recommendedMaxWorkingSetSize / 2;
    if (bytes > gpu.maxBufferLength || bytes > budget || gpu.currentAllocatedSize > budget - bytes) {
        fallback("memory budget");
        return nil;
    }
    auto buffer = [gpu newBufferWithLength:bytes options:options];
    if (!buffer) fallback("buffer allocation");
    return buffer;
}

size_t alignLanes(size_t count) {
    return (count + lanes - 1) / lanes * lanes;
}

// The first Stockham pass uses the smallest radix and needs the most
// threads. Decline grids with other prime factors without changing them.
size_t fftThreads(size_t length) {
    size_t threads = lanes;
    for (unsigned radix : {2, 3, 5, 7, 11, 13}) {
        if (length % radix) continue;
        threads = std::max(threads, alignLanes(length / radix));
        while (length > 1 && length % radix == 0) length /= radix;
    }
    return length == 1 ? threads : 0;
}

Pipeline compile(id<MTLLibrary> library, NSString* name, size_t threads) {
    auto function = [library newFunctionWithName:name];
    if (!function) {
        fallback("missing compute function");
        return nil;
    }
    NSError* error = nil;
    auto pipeline = [device() newComputePipelineStateWithFunction:function error:&error];
    if (!pipeline || pipeline.threadExecutionWidth != lanes ||
        pipeline.maxTotalThreadsPerThreadgroup < threads ||
        pipeline.staticThreadgroupMemoryLength > device().maxThreadgroupMemoryLength) {
        fallback(error ? error.localizedDescription.UTF8String : "unsupported threadgroup");
        return nil;
    }
    return pipeline;
}

} // namespace

// The queue owns an ordered stream of whole searches. Its tracked buffers
// can be reused by the next command buffer as soon as the peak is gathered.
// Only the input and the small result need to be private to each worker.
struct Plan {
    size_t side;
    Buffer pattern, result;
    id<MTLCommandBuffer> pending;
    bool unresolved; // The outstanding pattern never reached the GPU.
    Peak peak;
};

struct Wigner { Buffer values; size_t bandwidth; };
struct Master { Buffer values; size_t bandwidth, fold; };
struct Normalization {
    size_t bandwidth, fold, orders, side, xThreads;
    id<MTLCommandQueue> queue;
    Pipeline assemble, yz, search, reduce, list, gather;
    Buffer roots, scale, spectrum, intermediate, maxima;
};

void Destroy::operator()(Plan* p) const noexcept { delete p; }
void Destroy::operator()(Wigner* p) const noexcept { delete p; }
void Destroy::operator()(Master* p) const noexcept { delete p; }
void Destroy::operator()(Normalization* p) const noexcept { delete p; }

Handle<Plan> makePlan(int side, int half) {
    if (!requested()) return {};
    if (side < 2 || size_t(side) > maxSide || half != side / 2 + 1 || !fftThreads(side)) {
        fallback("unsupported grid");
        return {};
    }
    @autoreleasepool {
        if (!device()) {
            fallback("no Metal device");
            return {};
        }
        Handle<Plan> plan(new Plan{});
        plan->side = size_t(side);
        return plan;
    }
}

// Reorder [k][order][j] into [active order][j][k]. Zero-filled slots
// outside the triangle let all 32 lanes start at the same degree.
template<class T, class U>
static Buffer pack(const U* src, size_t bw, size_t step) {
    const size_t pitch = alignLanes(bw);
    const size_t orders = (bw + step - 1) / step;
    auto buffer = allocate(orders * bw * pitch * sizeof(T));
    if (!buffer) return nil;
    auto dst = static_cast<T*>(buffer.contents);
    std::fill_n(dst, orders * bw * pitch, T{});
    for (size_t k = 0; k < bw; ++k)
        for (size_t m = 0; m < bw; m += step)
            for (size_t j = std::max(k, m); j < bw; ++j)
                dst[(m / step * bw + j) * pitch + k] = T(src[(k * bw + m) * bw + j]);
    return buffer;
}

Handle<Wigner> uploadWigner(const double* values, size_t bw) {
    if (!requested() || !values || !bw || bw > maxSide / 2) return {};
    @autoreleasepool {
        if (!device()) return {};
        auto buffer = pack<float>(values, bw, 1);
        return buffer ? Handle<Wigner>(new Wigner{buffer, bw}) : Handle<Wigner>{};
    }
}

Handle<Master> uploadMaster(Plan* plan, const Wigner* wigner, const std::complex<double>* values,
                            size_t bw, size_t fold, bool precomputed) {
    if (!plan || !wigner || wigner->bandwidth != bw || !values || !precomputed || !fold || fold > bw ||
        bw > (plan->side + 1) / 2) return {};
    @autoreleasepool {
        auto buffer = pack<Complex>(values, bw, fold);
        return buffer ? Handle<Master>(new Master{buffer, bw, fold}) : Handle<Master>{};
    }
}

Handle<Normalization> uploadNormalization(Plan* plan, const double* factors, size_t count,
                                           size_t bw, size_t fold) {
    if (!plan || !factors || !fold || fold > bw || bw > (plan->side + 1) / 2) return {};
    const size_t side = plan->side, rows = (side / 2 + 1) * side;
    if (count != rows * side) return {};
    const size_t orders = (bw + fold - 1) / fold;
    // The spectrum is periodic along X. Only shorten the transform when
    // the normalization is periodic too, otherwise search every column.
    size_t period = side / std::gcd(side, fold);
    if (period < side) {
        for (size_t i = 0; i < count; i += side) {
            if (!std::equal(factors + i + period, factors + i + side, factors + i)) {
                period = side;
                break;
            }
        }
    }
    const size_t pairs = (rows + 1) / 2;
    const size_t xThreads = fftThreads(period);
    const size_t groupsPerPair = xThreads / lanes;

    @autoreleasepool {
        auto gpu = device();
        Handle<Normalization> n(new Normalization{});
        n->bandwidth = bw;
        n->fold = fold;
        n->side = side;
        n->xThreads = xThreads;
        n->orders = orders;
        n->queue = [gpu newCommandQueue];
        n->scale = allocate(pairs * period * sizeof(Complex));
        n->roots = allocate(side * sizeof(Complex));
        if (!n->queue) {
            fallback("command queue allocation");
            return {};
        }
        if (!n->scale || !n->roots) return {};
        auto scale = static_cast<float*>(n->scale.contents);
        // The fused search reads both factors as a float2. Give the unused
        // component of an unpaired row a finite value before masking it.
        for (size_t row = 0; row < 2 * pairs; ++row) {
            for (size_t x = 0; x < period; ++x) {
                const float factor = row < rows ? float(factors[row * side + x]) : 1.f;
                if (!(factor > 0) || !std::isfinite(factor)) {
                    fallback("invalid normalization");
                    return {};
                }
                scale[2 * (row / 2 * period + x) + row % 2] = factor;
            }
        }
        auto roots = static_cast<Complex*>(n->roots.contents);
        for (size_t i = 0; i < side; ++i)
            roots[i] = Complex(std::polar(1.0, i * (2 * std::acos(-1.0) / side)));

        MTLCompileOptions* options = [MTLCompileOptions new];
        options.preprocessorMacros = @{@"SIDE": @(side), @"PERIOD": @(period),
                                       @"BANDWIDTH": @(bw), @"FOLD": @(fold),
                                       @"GROUPS_PER_PAIR": @(groupsPerPair),
                                       @"CANDIDATES": @(peakCandidates)};
        NSError* error = nil;
        auto library = [gpu newLibraryWithSource:[NSString stringWithUTF8String:shaderSource]
                                         options:options error:&error];
        if (!library) {
            fallback(error ? error.localizedDescription.UTF8String : "shader compilation");
            return {};
        }
        n->assemble = compile(library, @"assemble", 128);
        n->yz = compile(library, @"inverseYZ", fftThreads(side));
        n->search = compile(library, @"searchPairs", xThreads);
        n->reduce = compile(library, @"reducePeaks", 256);
        n->list = compile(library, @"listCandidates", xThreads);
        n->gather = compile(library, @"gatherNeighbors", xThreads);
        if (!n->assemble || !n->yz || !n->search || !n->reduce || !n->list || !n->gather) return {};

        n->spectrum = allocate(orders * side * side * sizeof(Complex), MTLResourceStorageModePrivate);
        n->intermediate = allocate(orders * rows * sizeof(Complex), MTLResourceStorageModePrivate);
        n->maxima = allocate(pairs * groupsPerPair * sizeof(Partial), MTLResourceStorageModePrivate);
        if (!n->spectrum || !n->intermediate || !n->maxima) return {};
        if (runtimeOptions().gpuDebug)
            std::fprintf(stderr, "gpu-debug: Metal %s, side %zu, period %zu, %zu active orders\n",
                         gpu.name.UTF8String, side, period, orders);
        return n;
    }
}

int batchWidth(const Plan* plan, const Master* master, const Normalization* norm) {
    return plan && master && norm && plan->side == norm->side &&
           master->bandwidth == norm->bandwidth && master->fold == norm->fold ? 1 : 0;
}

void reportBatchFallback() {
    fallback("GPU pattern pipeline unavailable");
}

bool submit(Plan* plan, const Wigner* wigner, const Master* master, const Normalization* n,
            const std::complex<double>* patterns, bool mirror, int count, bool single) {
    if (!single || count != 1 || !patterns || !wigner || !batchWidth(plan, master, n) ||
        wigner->bandwidth != n->bandwidth || plan->pending || plan->unresolved) return false;
    @autoreleasepool {
        const auto bw = n->bandwidth, side = n->side, height = side / 2 + 1;
        const auto rows = height * side;
        if (plan->pattern.length < bw * bw * sizeof(Complex))
            plan->pattern = allocate(bw * bw * sizeof(Complex));
        if (!plan->result) plan->result = allocate(sizeof(Result));
        if (!plan->pattern || !plan->result) return false;
        auto dest = static_cast<Complex*>(plan->pattern.contents);
        for (size_t i = 0; i < bw * bw; ++i) {
            dest[i] = Complex(patterns[i]);
            // Only this pattern is unusable. Failing here would stop the
            // worker from using Metal for the rest of the scan.
            if (!std::isfinite(dest[i].real()) || !std::isfinite(dest[i].imag())) {
                plan->unresolved = true;
                return true;
            }
        }

        auto& result = *static_cast<Result*>(plan->result.contents);
        result.pairCount = result.candidates = 0;

        auto command = [n->queue commandBuffer];
        auto encoder = [command computeCommandEncoder];
        if (!encoder) return false;
        auto dispatch = [&](Pipeline kernel, std::initializer_list<Buffer> buffers,
                            size_t width, MTLSize groups, const uint32_t* flag = nullptr) {
            [encoder setComputePipelineState:kernel];
            NSUInteger slot = 0;
            for (auto buffer : buffers) {
                [encoder setBuffer:buffer offset:0 atIndex:slot];
                ++slot;
            }
            if (flag) [encoder setBytes:flag length:sizeof(*flag) atIndex:slot];
            [encoder dispatchThreadgroups:groups threadsPerThreadgroup:MTLSizeMake(width, 1, 1)];
        };
        const uint32_t reflect = mirror, transpose = 1, contiguous = 0;
        dispatch(n->assemble, {master->values, wigner->values, plan->pattern, n->spectrum},
                 128, MTLSizeMake((height + 127) / 128, height, n->orders), &reflect);
        dispatch(n->yz, {n->spectrum, n->intermediate, n->roots},
                 fftThreads(side), MTLSizeMake(side * n->orders, 1, 1), &transpose);
        dispatch(n->yz, {n->intermediate, n->spectrum, n->roots},
                 fftThreads(side), MTLSizeMake(height * n->orders, 1, 1), &contiguous);
        dispatch(n->search, {n->spectrum, n->scale, n->roots, n->maxima},
                 n->xThreads, MTLSizeMake((rows + 1) / 2, 1, 1));
        dispatch(n->reduce, {n->maxima, plan->result}, 256, MTLSizeMake(1, 1, 1));
        dispatch(n->list, {n->spectrum, n->scale, n->roots, plan->result},
                 n->xThreads, MTLSizeMake(peakCandidates, 1, 1));
        dispatch(n->gather, {n->spectrum, n->scale, n->roots, plan->result},
                 n->xThreads, MTLSizeMake(9, 1, 1));
        [encoder endEncoding];
        plan->pending = command;
        [command commit];
        return true;
    }
}

const Peak* wait(Plan* plan) {
    if (!plan) return nullptr;
    if (plan->unresolved) {
        // No candidates makes batchPeak settle the pattern on the CPU. It
        // keeps these samples if the double-precision input is invalid too.
        constexpr double nan = std::numeric_limits<double>::quiet_NaN();
        plan->unresolved = false;
        plan->peak.maximum = {0, nan};
        plan->peak.candidates = 0;
        std::fill_n(plan->peak.neighbors, 27, nan);
        return &plan->peak;
    }
    if (!plan->pending) return nullptr;
    @autoreleasepool {
        auto command = plan->pending;
        [command waitUntilCompleted];
        plan->pending = nil;
        if (command.status != MTLCommandBufferStatusCompleted) {
            fallback(command.error ? command.error.localizedDescription.UTF8String : "command failed");
            return nullptr;
        }
        const auto& result = *static_cast<const Result*>(plan->result.contents);
        const auto best = result.best;
        if (!std::isfinite(best.value) || best.key >= plan->side * plan->side * (plan->side / 2 + 1))
            return nullptr;
        auto& peak = plan->peak;
        peak.maximum = {int(best.key), best.value};
        // Leave the list empty for blank patterns. Too many close row pairs
        // also mean too many candidates to rank individually.
        if (!(best.value > 0)) peak.candidates = 0;
        else if (!result.pairCount) peak.candidates = 1;
        else if (result.pairCount > peakCandidates) peak.candidates = peakCandidates + 1;
        else peak.candidates = int(std::min<uint32_t>(result.candidates, peakCandidates + 1));
        if (peak.candidates > 1 && peak.candidates <= peakCandidates) {
            std::copy_n(result.keys, peak.candidates, peak.keys);
            const int first = *std::min_element(peak.keys, peak.keys + peak.candidates);
            peak.maximum = {first, result.neighbors[13]}; // See gatherNeighbors.
        }
        for (size_t i = 0; i < 27; ++i) {
            if (!std::isfinite(result.neighbors[i])) return nullptr;
            peak.neighbors[i] = result.neighbors[i];
        }

        if (runtimeOptions().gpuDebug) {
            static std::once_flag once;
            std::call_once(once, [] {
                std::fprintf(stderr, "gpu-debug: GPU cross-correlation assembly path active (Metal)\n"
                                     "gpu-debug: GPU pattern pipeline active, patterns per launch = 1, single-precision search\n");
            });
        }
        return &peak;
    }
}

} // namespace emsphinx::accelerator
