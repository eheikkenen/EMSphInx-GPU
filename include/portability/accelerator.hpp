#pragma once

#include <complex>
#include <cstddef>
#include <memory>
#include <type_traits>

// Optional acceleration of double-precision indexers. This interface needs only C++17.
// The FFTW path remains available when a plan or an operation is unavailable.
namespace emsphinx::accelerator {

template<class Real>
inline constexpr bool supportsScalar =
#if defined(EMSPHINX_USE_CUFFT) && defined(EM_USE_D)
	std::is_same_v<Real, double>;
#else
	false;
#endif

// Metal only supplies the single-precision search that feeds CPU
// refinement. Scalar operations, including a retry, always use FFTW there.
template<class Real>
inline constexpr bool supported =
#if defined(EMSPHINX_USE_METAL) && defined(EM_USE_D)
	std::is_same_v<Real, double>;
#else
	supportsScalar<Real>;
#endif

// Each worker owns a plan. The read-only tables live with their respective
// correlator constants and may be used concurrently by several plans.
struct Plan;
struct Wigner;
struct Master;
struct Normalization;

struct Destroy {
	void operator()(Plan*) const noexcept;
	void operator()(Wigner*) const noexcept;
	void operator()(Master*) const noexcept;
	void operator()(Normalization*) const noexcept;
};
template<class T> using Handle = std::unique_ptr<T, Destroy>;
template<class Real, class T>
using Storage = std::conditional_t<supported<Real>, Handle<T>, std::nullptr_t>;

// A single-precision search also lists the grid points too close to the
// maximum to rank reliably. The caller settles those in double precision.
inline constexpr int peakCandidates = 16;
struct Peak {
	struct { int key; double value; } maximum;
	double neighbors[27];
	int candidates;           // Points in contention, including the maximum. May exceed the list.
	int keys[peakCandidates]; // Their grid indices, in no particular order.
};

Handle<Plan> makePlan(int side, int half);
size_t workerCount(size_t concurrency, size_t patterns, size_t side, size_t phases, size_t physicalCores = 0);
Handle<Wigner> uploadWigner(const double* table, size_t bandwidth);
Handle<Master> uploadMaster(Plan*, const Wigner*, const std::complex<double>* coefficients,
                            size_t bandwidth, size_t fold, bool precomputed);
Handle<Normalization> uploadNormalization(Plan*, const double* factors, size_t count,
                                          size_t bandwidth, size_t fold);

// Scalar backends only. A null output leaves the grid resident until
// download or the next transform.
bool inverse(Plan*, std::complex<double>* spectrum, double* output, size_t stride);
bool correlate(Plan*, const Wigner*, const Master*, const std::complex<double>* pattern,
               size_t bandwidth, size_t fold, bool mirror, double* output);
bool download(Plan*, double* output);
bool maximum(Plan*, size_t& index);
bool neighborhood(Plan*, size_t index, double* samples);
bool normalizedPeak(Plan*, const Normalization*, size_t& index, double* samples);

// At most one batch may be outstanding per plan. Keep the input alive until
// wait returns. The returned peaks remain valid until the next submission.
// Request single precision only if refinement follows. CUDA can retry
// in double on the device. Metal declines double searches for CPU retry.
int batchWidth(const Plan*, const Master*, const Normalization*);
// Time each group size on this device and keep the fastest. The best one depends
// on the device cache, the launch overhead, the bandwidth and the symmetry.
// Results do not depend on it. Call this before indexing starts.
void tuneBatchWidth(const Plan*, const Wigner*, const Master*, Normalization*, bool mirror, bool single);
bool submit(Plan*, const Wigner*, const Master*, const Normalization*,
            const std::complex<double>* patterns, bool mirror, int count, bool single = false);
const Peak* wait(Plan*);
void reportBatchFallback();

} // namespace emsphinx::accelerator
