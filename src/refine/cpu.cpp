// SPDX-License-Identifier: GPL-2.0-or-later
// This translation unit must always use the baseline instruction set.
#include "portability/refine.hpp"
#ifdef _MSC_VER
#include <intrin.h>
#else
#include <cpuid.h>
#endif

namespace emsphinx::sphere::detail {
namespace {
struct Registers {unsigned a, b, c, d;};

Registers cpuid(unsigned leaf) {
#ifdef _MSC_VER
	int r[4];
	__cpuidex(r, static_cast<int>(leaf), 0);
	return {unsigned(r[0]), unsigned(r[1]), unsigned(r[2]), unsigned(r[3])};
#else
	Registers r;
	__cpuid_count(leaf, 0, r.a, r.b, r.c, r.d);
	return r;
#endif
}

std::uint64_t readXcr0() {
#ifdef _MSC_VER
	return _xgetbv(0);
#else
	unsigned low, high;
	__asm__ volatile("xgetbv" : "=a"(low), "=d"(high) : "c"(0));
	return (std::uint64_t(high) << 32) | low;
#endif
}
} // namespace

RefineISA detectRefinement(RefineISA limit) {
	if(limit == RefineISA::Portable || cpuid(0).a < 7 || cpuid(0x80000000u).a < 0x80000001u)
		return RefineISA::Portable;
	const unsigned basic = cpuid(1).c;
	// XGETBV itself faults unless hardware and OS both enable XSAVE.
	if((basic & CpuFeatures::xsave) != CpuFeatures::xsave) return RefineISA::Portable;
	const CpuFeatures cpu{basic, cpuid(0x80000001u).c, cpuid(7).b, readXcr0()};
#ifdef EMSPHINX_REFINE_AVX2
	constexpr bool avx2 = true;
#else
	constexpr bool avx2 = false;
#endif
#ifdef EMSPHINX_REFINE_AVX512
	constexpr bool avx512 = true;
#else
	constexpr bool avx512 = false;
#endif
	return cpu.select(limit, avx2, avx512);
}
} // namespace emsphinx::sphere::detail
