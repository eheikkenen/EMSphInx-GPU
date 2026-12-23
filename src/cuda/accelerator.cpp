// Device types, kernels and allocations stay behind the C++ accelerator interface.
#include "fft.cuh"
#include "spectrum.cuh"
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

size_t workerCount(size_t concurrency, size_t patterns, size_t side, size_t phases) {
	size_t freeBytes, totalBytes;
	if(!useAssembly() || cudaMemGetInfo(&freeBytes, &totalBytes) != cudaSuccess) return concurrency;
	// Budget a spectrum, real output and workspace per phase. Reserve a
	// quarter of available memory for shared tables and other allocations.
	const size_t cells = side * side * (side / 2 + 1);
	const size_t perWorker = cells * sizeof(double) * 4 * phases;
	const size_t memoryLimit = (freeBytes - freeBytes / 4) / perWorker;
	return std::max<size_t>(1, std::min({patterns, (concurrency + 1) / 2, memoryLimit}));
}

template<class T, class U>
static bool upload(cuda::DeviceBuffer<T>& buffer, const U* input, size_t count, cudaStream_t stream) {
	static_assert(sizeof(T) == sizeof(U));
	return buffer.reserve(count) == cudaSuccess &&
	       cudaMemcpyAsync(buffer.get(), input, count * sizeof(T), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
	       cudaStreamSynchronize(stream) == cudaSuccess;
}

// The grouped search can run in single precision. Leave the table empty if
// that is disabled or fails, which selects the double-precision search.
template<class T>
static void uploadSingle(cuda::DeviceBuffer<T>& buffer, const double* input, size_t count, cudaStream_t stream) {
	const auto& options = runtimeOptions();
	if(!options.gpuSingle || !options.gpuPatterns || !options.gpuGnShared || !options.precomputeFm) return;
	std::vector<float> rounded(count * (sizeof(T) / sizeof(float)));
	std::transform(input, input + rounded.size(), rounded.begin(), [](double v) { return float(v); });
	if(!upload(buffer, reinterpret_cast<const T*>(rounded.data()), count, stream)) buffer.reset();
}

Handle<Wigner> uploadWigner(const double* table, size_t count) {
	if(!useAssembly()) return {};
	Handle<Wigner> result(new Wigner);
	if(upload(result->values, table, count, nullptr)) {
		uploadSingle(result->single, table, count, nullptr);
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
		count = bw * bw * orders;
		packed.resize(count);
		for(size_t k = 0; k < bw; ++k)
			for(size_t mi = 0; mi < orders; ++mi)
				for(size_t j = std::max(k, mi * step); j < bw; ++j)
					packed[(k*bw + j)*orders + mi] = coefficients[(k*bw + mi*step)*bw + j];
		coefficients = packed.data();
	}
	if(upload(result->values, coefficients, count, plan->stream.get())) {
		uploadSingle(result->single, reinterpret_cast<const double*>(coefficients), count, plan->stream.get());
		return result;
	}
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
		if(result->width) uploadSingle(result->single, factors, count, plan->stream.get());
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
// Grouped transforms always use the packed, precomputed shared-memory kernel,
// which is the only one available in single precision.
template<class T>
static cudaError_t assemble(Plan& plan, const Wigner& wigner, const Master& master,
                            int bw, int step, bool mirror, bool packed, int batch, bool grouped) {
	using Complex = typename FFTTypes<T>::Complex;
	constexpr bool single = std::is_same_v<T, float>;
	const int side = plan.vN, half = plan.vH;
	const int orders = (bw + step - 1) / step;
	const size_t count = size_t(batch) * bw * bw;
	if(!packed && !plan.prepareSpectrum()) return cudaErrorMemoryAllocation;
	const auto target = plan.scratch(grouped);
	const auto stream = target.stream;
	auto* spectrum = reinterpret_cast<Complex*>(target.spectrum);
	const auto& options = runtimeOptions();
	const bool shared = master.precomputed && options.gpuGnShared;
	// The shared kernel also writes the padding of a packed spectrum.
	// Other layouts can contain inactive planes that still need clearing.
	if((side > 2 * bw - 1 && !(packed && shared)) || (!packed && step > 1)) {
		const size_t cells = size_t(batch) * side * side * (packed ? orders : half);
		const auto error = cudaMemsetAsync(spectrum, 0, cells * sizeof(*spectrum), stream);
		if(error != cudaSuccess) return error;
	}

	const Complex* fm;
	const T* wigD;
	if constexpr(single) {
		fm = master.single.get();
		wigD = wigner.single.get();
	} else {
		fm = master.values.get();
		wigD = wigner.values.get();
	}
	const auto* gln = reinterpret_cast<const Complex*>(plan.dGln.get());
	const int threads = options.gpuThreadsPerBlock;
	if(shared) {
		// One warp per n in grouped transforms. Threads handle additional
		// active orders by looping when there are more than 32.
		const int limit = std::min(threads, 128);
		const unsigned rows = grouped ? limit / 32 : 1;
		const unsigned extent = packed ? half : bw;
		const dim3 grid{(extent + rows - 1) / rows, extent, unsigned(batch)};
		const dim3 block{rows == 1 ? unsigned(limit) : 32u, rows, 1};
		buildSpectrumFmPreGnSharedKernel<T><<<grid, block, rows * bw * sizeof(Complex), stream>>>(
			fm, gln, wigD, spectrum, bw, side, half, step, mirror, packed);
	} else if constexpr(!single) {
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

bool correlate(Plan* plan, const Wigner* wigner, const Master* master, const std::complex<double>* pattern,
               size_t bandwidth, size_t fold, bool mirror, double* output) {
	if(!plan || !plan->ready || !master || !wigner || plan->assemblyFailed) return false;
	const int step = int(std::min(fold, bandwidth));
	const int orders = (int(bandwidth) + step - 1) / step;
	const bool packed = step > 1 && runtimeOptions().gpuBatchedFft && plan->preparePacked(orders, step);
	auto error = uploadPatterns<double>(*plan, pattern, bandwidth * bandwidth);
	if(error == cudaSuccess) error = assemble<double>(*plan, *wigner, *master, int(bandwidth), step, mirror, packed, 1, false);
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

template<class T>
static bool submitGroup(Plan* plan, const Wigner* wigner, const Master* master, const Normalization* norm,
                        const T* scale, const std::complex<double>* patterns, bool mirror, int count) {
	const int bw = norm->bandwidth, step = norm->step;
	plan->resident = false;
	if(!plan->preparePacked<T>((bw + step - 1) / step, step, count, true)) return false;
	if(uploadPatterns<T>(*plan, patterns, size_t(count) * bw * bw) != cudaSuccess) return false;
	constexpr bool single = std::is_same_v<T, float>;
	if(const auto turn = plan->beginGroup(); !turn ||
	   assemble<T>(*plan, *wigner, *master, bw, step, mirror, true, count, true) != cudaSuccess ||
	   !plan->enqueuePeaks(scale, single ? T(singleMargin) : T(0))) {
		plan->drain();
		return false;
	}
	static std::once_flag active;
	std::call_once(active, [=]() {
		debug("GPU pattern pipeline active, patterns per launch = " + std::to_string(count) +
		      (single ? ", single-precision search" : ", double-precision search"));
	});
	return true;
}

bool submit(Plan* plan, const Wigner* wigner, const Master* master, const Normalization* norm,
            const std::complex<double>* patterns, bool mirror, int count, bool single) {
	if(!wigner || count <= 0 || count > batchWidth(plan, master, norm)) return false;
	if(single && wigner->single.get() && master->single.get() && norm->single.get())
		return submitGroup(plan, wigner, master, norm, norm->single.get(), patterns, mirror, count);
	return submitGroup(plan, wigner, master, norm, norm->values.get(), patterns, mirror, count);
}

const Peak* wait(Plan* plan) {
	return plan ? plan->waitPeaks() : nullptr;
}

} // namespace emsphinx::accelerator
