// Device types, kernels and allocations stay behind the C++ accelerator interface.
#include "fft.cuh"
#include "spectrum.cuh"
#include <chrono>
#include <type_traits>
#include <vector>

namespace emsphinx::accelerator {

struct Wigner {
	cuda::DeviceBuffer<double> values;
	cuda::DeviceBuffer<float> single;
};

struct Master {
	cuda::DeviceBuffer<cufftDoubleComplex> values;
	cuda::DeviceBuffer<cufftComplex> single;
	bool precomputed;
};

struct Normalization {
	cuda::DeviceBuffer<double> values;
	cuda::DeviceBuffer<float> single;
	int bandwidth, step, width = 0;
};

void Destroy::operator()(Plan* p) const noexcept { delete p; }
void Destroy::operator()(Wigner* p) const noexcept { delete p; }
void Destroy::operator()(Master* p) const noexcept { delete p; }
void Destroy::operator()(Normalization* p) const noexcept { delete p; }

static void debug(const std::string& message) {
	if(runtimeOptions().gpuDebug) std::cerr << "gpu-debug: " << message << '\n';
}

void reportBatchFallback() {
	debug("GPU pattern pipeline unavailable, retrying individually");
}

static bool useAssembly() {
	const auto& options = runtimeOptions();
	return options.computeBackend == ComputeBackend::GPU && options.fftBackend == FFTBackend::CuFFTPreferred;
}

Handle<Plan> makePlan(int side, int half) {
	if(runtimeOptions().fftBackend != FFTBackend::CuFFTPreferred) return {};
	return Handle<Plan>(new Plan(side, half));
}

size_t workerCount(size_t concurrency, size_t patterns, size_t side, size_t phases, size_t physicalCores) {
	size_t freeBytes, totalBytes;
	if(!useAssembly() || cudaMemGetInfo(&freeBytes, &totalBytes) != cudaSuccess) return concurrency;
	// Budget a spectrum, real output and workspace per phase. Reserve a
	// quarter of available memory for shared tables and other allocations.
	const size_t cells = side * side * (side / 2 + 1);
	const size_t perWorker = cells * sizeof(double) * 4 * phases;
	const size_t memoryLimit = (freeBytes - freeBytes / 4) / perWorker;
	// Only estimate two hardware threads per core when topology is unknown.
	const size_t cpuLimit = physicalCores ? physicalCores : (concurrency + 1) / 2;
	return std::max<size_t>(1, std::min({patterns, cpuLimit, memoryLimit}));
}

template<class T, class U>
static bool upload(cuda::DeviceBuffer<T>& buffer, const U* input, size_t count, cudaStream_t stream) {
	static_assert(sizeof(T) == sizeof(U));
	return buffer.reserve(count) == cudaSuccess &&
	       cudaMemcpyAsync(buffer.get(), input, count * sizeof(T), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
	       cudaStreamSynchronize(stream) == cudaSuccess;
}

// The grouped search can run in single precision. Leave its tables empty if
// that is disabled or fails, which selects the double-precision search.
static bool useSingle() {
	const auto& options = runtimeOptions();
	return options.gpuSingle && options.gpuPatterns && options.gpuGnShared && options.precomputeFm;
}

static float toSingle(double v) { return float(v); }
static cufftComplex toSingle(const std::complex<double>& v) { return {float(v.real()), float(v.imag())}; }

static size_t lanePitch(size_t bandwidth) {
	return (bandwidth + spectrumLanes - 1) / spectrumLanes * spectrumLanes;
}

// Reorder a [k][order][j] table to [order/step][j][k] for buildSpectrumLanesKernel.
// Entries that no degree reaches stay zero, whatever the input holds there.
template<class T, class U>
static void uploadLanes(cuda::DeviceBuffer<T>& buffer, const U* input, size_t bw, size_t step, cudaStream_t stream) {
	if(!useSingle()) return;
	const size_t orders = (bw + step - 1) / step, pitch = lanePitch(bw);
	std::vector<T> lanes(orders * bw * pitch, T{});
	for(size_t k = 0; k < bw; ++k)
		for(size_t i = 0; i < orders; ++i)
			for(size_t j = std::max(k, i * step); j < bw; ++j)
				lanes[(i*bw + j)*pitch + k] = toSingle(input[(k*bw + i*step)*bw + j]);
	if(!upload(buffer, lanes.data(), lanes.size(), stream)) buffer.reset();
}

Handle<Wigner> uploadWigner(const double* table, size_t bandwidth) {
	if(!useAssembly()) return {};
	Handle<Wigner> result(new Wigner);
	if(upload(result->values, table, bandwidth * bandwidth * bandwidth, nullptr)) {
		uploadLanes(result->single, table, bandwidth, 1, nullptr);
		return result;
	}
	warnCufftFallback("failed to upload Wigner coefficients");
	return {};
}

Handle<Master> uploadMaster(Plan* plan, const Wigner* wigner, const std::complex<double>* coefficients,
                            size_t bandwidth, size_t fold, bool precomputed) {
	if(!wigner || !plan || !plan->ready || plan->assemblyFailed) return {};
	Handle<Master> result(new Master);
	result->precomputed = precomputed;
	// Each warp reads the same degree for adjacent active orders. Keep
	// [k][j][m/fold] contiguous and omit symmetry-forbidden orders.
	const size_t bw = bandwidth;
	size_t count = precomputed ? bw * bw * bw : bw * bw;
	std::vector<std::complex<double>> packed;
	if(precomputed && runtimeOptions().gpuGnShared) {
		const size_t step = std::clamp(fold, size_t(1), bw);
		const size_t orders = (bw + step - 1) / step;
		uploadLanes(result->single, coefficients, bw, step, plan->stream.get());
		count = bw * bw * orders;
		packed.resize(count);
		for(size_t k = 0; k < bw; ++k)
			for(size_t mi = 0; mi < orders; ++mi)
				for(size_t j = std::max(k, mi * step); j < bw; ++j)
					packed[(k*bw + j)*orders + mi] = coefficients[(k*bw + mi*step)*bw + j];
		coefficients = packed.data();
	}
	if(upload(result->values, coefficients, count, plan->stream.get())) return result;
	plan->assemblyFailed = true;
	warnCufftFallback("failed to upload master coefficients");
	return {};
}

// A compact search is valid only if the normalization repeats exactly.
static int chooseWidth(int side, size_t bandwidth, size_t fold, const double* factors, size_t count) {
	const auto& options = runtimeOptions();
	if(!options.gpuPatterns || !options.gpuBatchedFft || !options.gpuGnShared ||
	   fold < 1 || fold > bandwidth) return 0;
	const size_t n = size_t(side);
	const size_t period = n / std::gcd(n, fold);
	for(size_t i = period; period < n && i < count; i += n) {
		if(!std::equal(factors + i, factors + i + n - period, factors + i - period)) return 0;
	}
	if(options.gpuPatterns > 0) return options.gpuPatterns;
	// Pair patterns only when the compact transforms fit the original buffers.
	const size_t orders = (bandwidth + fold - 1) / fold;
	const size_t half = n / 2 + 1;
	return 2 * (period / 2 + 1) <= half && 4 * orders <= half ? 2 : 1;
}

Handle<Normalization> uploadNormalization(Plan* plan, const double* factors, size_t count,
                                          size_t bandwidth, size_t fold) {
	if(!runtimeOptions().gpuNormFast || !plan || !plan->ready) return {};
	Handle<Normalization> result(new Normalization);
	result->bandwidth = int(bandwidth);
	result->step = int(fold);
	result->width = chooseWidth(plan->vN, bandwidth, fold, factors, count);
	if(upload(result->values, factors, count, plan->stream.get())) {
		if(result->width && useSingle()) {
			const std::vector<float> rounded(factors, factors + count);
			if(!upload(result->single, rounded.data(), count, plan->stream.get())) result->single.reset();
		}
		return result;
	}
	warnCufftFallback("failed to upload normalized denominator");
	return {};
}

bool inverse(Plan* plan, std::complex<double>* spectrum, double* output, size_t stride) {
	if(!plan) return false;
	plan->resident = false;
	if(!plan->inverse(spectrum, output, stride, output != nullptr)) return false;
	plan->resident = !output;
	plan->downloaded = false;
	return true;
}

bool download(Plan* plan, double* output) {
	if(!plan || !plan->resident || plan->downloaded) return true;
	plan->downloaded = plan->copyToHost(output);
	return plan->downloaded;
}

bool maximum(Plan* plan, size_t& index) {
	double value;
	return plan && plan->resident && plan->maxIndex(index, value);
}

bool neighborhood(Plan* plan, size_t index, double* samples) {
	return plan && plan->resident && plan->gatherNeighborhood(index, nullptr, samples);
}

bool normalizedPeak(Plan* plan, const Normalization* norm, size_t& index, double* samples) {
	double value;
	return plan && plan->resident && norm &&
	       plan->maxScaledNeighborhood(norm->values.get(), index, value, samples);
}

template<class T>
static cudaError_t uploadPatterns(Plan& plan, const std::complex<double>* patterns, size_t count) {
	using Complex = typename FFTTypes<T>::Complex;
	constexpr bool single = std::is_same_v<T, float>;
	const auto error = plan.dGln.reserve(single ? (count + 1) / 2 : count);
	if(error != cudaSuccess) return error;
	const void* input = patterns;
	if constexpr(single) {
		plan.singleGln.resize(count);
		std::transform(patterns, patterns + count, plan.singleGln.begin(),
		               [](const std::complex<double>& v) { return Complex{float(v.real()), float(v.imag())}; });
		input = plan.singleGln.data();
	}
	return cudaMemcpyAsync(plan.dGln.get(), input, count * sizeof(Complex), cudaMemcpyHostToDevice, plan.stream.get());
}

// Single-pattern and grouped transforms share the assembly logic.
// Grouped transforms always use the packed, precomputed shared-memory kernel.
static cudaError_t assemble(Plan& plan, const Wigner& wigner, const Master& master,
                            int bw, int step, bool mirror, bool packed, int batch, bool grouped) {
	const int side = plan.vN, half = plan.vH;
	const int orders = (bw + step - 1) / step;
	const size_t count = size_t(batch) * bw * bw;
	if(!packed && !plan.prepareSpectrum()) return cudaErrorMemoryAllocation;
	const auto target = plan.scratch(grouped);
	const auto stream = target.stream;
	auto* spectrum = target.spectrum;
	const auto& options = runtimeOptions();
	const bool shared = master.precomputed && options.gpuGnShared;
	// The shared kernel also writes the padding of a packed spectrum.
	// Other layouts can contain inactive planes that still need clearing.
	if((side > 2 * bw - 1 && !(packed && shared)) || (!packed && step > 1)) {
		const size_t cells = size_t(batch) * side * side * (packed ? orders : half);
		const auto error = cudaMemsetAsync(spectrum, 0, cells * sizeof(*spectrum), stream);
		if(error != cudaSuccess) return error;
	}

	const auto* fm = master.values.get();
	const auto* wigD = wigner.values.get();
	const auto* gln = plan.dGln.get();
	const int threads = options.gpuThreadsPerBlock;
	if(shared) {
		// One warp per n in grouped transforms. Threads handle additional
		// active orders by looping when there are more than 32.
		const int limit = std::min(threads, 128);
		const unsigned rows = grouped ? limit / 32 : 1;
		const unsigned extent = packed ? half : bw;
		const dim3 grid{(extent + rows - 1) / rows, extent, unsigned(batch)};
		const dim3 block{rows == 1 ? unsigned(limit) : 32u, rows, 1};
		buildSpectrumFmPreGnSharedKernel<<<grid, block, rows * bw * sizeof(*spectrum), stream>>>(
			fm, gln, wigD, spectrum, bw, side, half, step, mirror, packed);
	} else {
		const int blocks = int((count * orders + threads - 1) / threads);
		if(master.precomputed) {
			buildSpectrumFmPreKernel<<<blocks, threads, 0, stream>>>(
				fm, gln, wigD, spectrum, bw, side, half, step, mirror, packed);
		} else {
			buildSpectrumNaiveKernel<<<blocks, threads, 0, stream>>>(
				fm, gln, wigD, spectrum, bw, side, half, step, mirror, packed);
		}
	}
	return cudaGetLastError();
}

// Single-precision assembly of a packed group.
static cudaError_t assembleSingle(Plan& plan, const Wigner& wigner, const Master& master,
                                  int bw, int step, bool mirror, int batch) {
	const auto target = plan.scratch(true);
	// Warps share the sums over m. More of them only leaves some idle.
	const dim3 grid(plan.vH, (plan.vH + spectrumLanes - 1) / spectrumLanes, batch);
	const dim3 block(spectrumLanes, 16);
	buildSpectrumLanesKernel<<<grid, block, 0, target.stream>>>(
		master.single.get(), reinterpret_cast<const cufftComplex*>(plan.dGln.get()), wigner.single.get(),
		reinterpret_cast<cufftComplex*>(target.spectrum), bw, int(lanePitch(bw)), plan.vN, plan.vH, step, mirror);
	return cudaGetLastError();
}

bool correlate(Plan* plan, const Wigner* wigner, const Master* master, const std::complex<double>* pattern,
               size_t bandwidth, size_t fold, bool mirror, double* output) {
	if(!plan || !plan->ready || !master || !wigner || plan->assemblyFailed) return false;
	const int step = int(std::min(fold, bandwidth));
	const int orders = (int(bandwidth) + step - 1) / step;
	const bool packed = step > 1 && runtimeOptions().gpuBatchedFft && plan->preparePacked(orders, step);
	auto error = uploadPatterns<double>(*plan, pattern, bandwidth * bandwidth);
	if(error == cudaSuccess) error = assemble(*plan, *wigner, *master, int(bandwidth), step, mirror, packed, 1, false);
	if(error == cudaSuccess && plan->inverseDevice(output, step, output != nullptr, packed)) {
		static std::once_flag active;
		std::call_once(active, [=]() {
			const char* mode = !master->precomputed ? "device spectrum" :
			                   (runtimeOptions().gpuGnShared ? "fm-pre+gn-shared" : "fm-pre");
			debug(std::string("GPU cross-correlation assembly path active (") + mode +
			      (packed ? " + batched inverse)" : " + device inverse)"));
		});
		plan->resident = !output;
		plan->downloaded = false;
		return true;
	}
	if(plan->ready) cudaStreamSynchronize(plan->stream.get());
	plan->dGln.reset();
	plan->assemblyFailed = true;
	warnCufftFallback(std::string("GPU cross-correlation assembly disabled: ") +
	                  (error == cudaSuccess ? "inverse failed" : cudaGetErrorString(error)));
	return false;
}

int batchWidth(const Plan* plan, const Master* master, const Normalization* norm) {
	return plan && plan->ready && !plan->assemblyFailed && master && master->precomputed && norm
	       ? norm->width : 0;
}

// Relative distance from the maximum at which single precision could rank
// two grid points incorrectly.
constexpr float singleMargin = 1e-5f;

static bool prepareGroup(Plan& plan, const Normalization& norm, const std::complex<double>* patterns,
                         int count, bool single) {
	const int bw = norm.bandwidth, step = norm.step, orders = (bw + step - 1) / step;
	const size_t cells = size_t(count) * bw * bw;
	plan.resident = false;
	if(single) return plan.preparePacked<float>(orders, step, count, true) &&
	                  uploadPatterns<float>(plan, patterns, cells) == cudaSuccess;
	return plan.preparePacked<double>(orders, step, count, true) &&
	       uploadPatterns<double>(plan, patterns, cells) == cudaSuccess;
}

// The input must stay unchanged until the last queued search finishes.
static bool enqueueGroup(Plan& plan, const Wigner& wigner, const Master& master,
                         const Normalization& norm, bool mirror) {
	const int bw = norm.bandwidth, step = norm.step, count = plan.packedBatch;
	const auto turn = plan.beginGroup();
	if(turn) {
		if(plan.packedSingle) {
			if(assembleSingle(plan, wigner, master, bw, step, mirror, count) == cudaSuccess &&
			   plan.enqueuePeaks(norm.single.get(), singleMargin)) return true;
		} else if(assemble(plan, wigner, master, bw, step, mirror, true, count, true) == cudaSuccess &&
		          plan.enqueuePeaks(norm.values.get())) return true;
	}
	plan.drain();
	return false;
}

static bool hasSingle(const Wigner* wigner, const Master* master, const Normalization* norm) {
	return wigner->single.get() && master->single.get() && norm->single.get();
}

bool submit(Plan* plan, const Wigner* wigner, const Master* master, const Normalization* norm,
            const std::complex<double>* patterns, bool mirror, int count, bool single) {
	if(!wigner || count <= 0 || count > batchWidth(plan, master, norm)) return false;
	single = single && hasSingle(wigner, master, norm);
	if(!prepareGroup(*plan, *norm, patterns, count, single) ||
	   !enqueueGroup(*plan, *wigner, *master, *norm, mirror)) return false;
	static std::once_flag active;
	std::call_once(active, [=]() {
		debug("GPU pattern pipeline active, patterns per launch = " + std::to_string(count) +
		      (single ? ", single-precision search" : ", double-precision search"));
	});
	return true;
}

void tuneBatchWidth(const Plan* plan, const Wigner* wigner, const Master* master, Normalization* norm,
                    bool mirror, bool single) {
	if(runtimeOptions().gpuPatterns > 0 || !wigner || !batchWidth(plan, master, norm)) return;
	using Clock = std::chrono::steady_clock;
	single = single && hasSingle(wigner, master, norm);
	const size_t bw = norm->bandwidth, side = plan->vN, half = plan->vH;
	const size_t orders = (bw + norm->step - 1) / norm->step;
	// Bound the shared buffers of one pattern, so that trying a large group
	// cannot exhaust a small device.
	const size_t cell = single ? sizeof(float) : sizeof(double);
	const size_t bytes = (4 * orders * side + 2 * half * side) * side * cell;
	size_t freeBytes = 0, totalBytes = 0;
	if(cudaMemGetInfo(&freeBytes, &totalBytes) != cudaSuccess) return;

	// Temporary plans release the buffers of the sizes that are not kept.
	constexpr int patterns = 16, rounds = 4;
	struct Trial { int width; Handle<Plan> plan; double seconds; };
	std::vector<Trial> trials;
	for(int width : {1, 2, 4})
		if(width == 1 || width * bytes <= freeBytes / 4)
			trials.push_back({width, makePlan(int(side), int(half)), std::numeric_limits<double>::max()});
	const std::vector<std::complex<double>> blank(trials.back().width * bw * bw);
	// Upload once per width during warmup. Later launches can then reuse the
	// same input without the upload stream overwriting it during assembly.
	for(int round = 0; round < rounds; ++round) {
		for(auto& trial : trials) {
			auto* worker = trial.plan.get();
			if(!round && (!worker || !prepareGroup(*worker, *norm, blank.data(), trial.width, single))) return;
			const auto start = Clock::now();
			for(int i = 0; i < patterns; i += trial.width) {
				if(!enqueueGroup(*worker, *wigner, *master, *norm, mirror)) return;
			}
			if(!worker->waitPeaks()) return;
			if(round) trial.seconds = std::min(trial.seconds, std::chrono::duration<double>(Clock::now() - start).count());
		}
	}
	// Break ties in favor of larger groups. Workers that launch at the same
	// time pay more for each launch than this single thread does.
	double best = std::numeric_limits<double>::max();
	for(const auto& trial : trials) best = std::min(best, trial.seconds);
	std::string report;
	for(const auto& trial : trials) {
		if(trial.seconds <= 1.03 * best) norm->width = trial.width;
		report += (report.empty() ? "" : ", ") + std::to_string(trial.width) + ": " +
		          std::to_string(int(1e6 * trial.seconds / patterns)) + " us";
	}
	debug("time per pattern by group size (" + report + "), using " + std::to_string(norm->width));
}

const Peak* wait(Plan* plan) {
	return plan ? plan->waitPeaks() : nullptr;
}

} // namespace emsphinx::accelerator
