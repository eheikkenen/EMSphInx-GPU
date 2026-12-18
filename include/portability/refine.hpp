// SPDX-License-Identifier: GPL-2.0-or-later
#pragma once

#include <cstdint>

namespace emsphinx {
enum class RefineISA { Portable, AVX2, AVX512 };
}

namespace emsphinx::sphere::detail {

// Compilers may emit related instructions alongside AVX.
// Require the complete feature set of each build, including register state
// enabled by the OS. Keep this decision independent of the host for tests.
struct CpuFeatures {
	std::uint32_t basic, extended, structured; // CPUID 1:ECX, 80000001:ECX, 7.0:EBX
	std::uint64_t xcr0;

	static constexpr std::uint32_t xsave = (1u << 26) | (1u << 27);
	static constexpr std::uint32_t base = xsave | (1u << 28) | (1u << 12) | (1u << 29) // AVX, FMA, F16C
		| (1u << 0) | (1u << 9) | (1u << 19) | (1u << 20) | (1u << 23); // SSE3 through SSE4.2, POPCNT
	static constexpr std::uint32_t lzcnt = 1u << 5;
	static constexpr std::uint32_t avx2 = (1u << 5) | (1u << 3) | (1u << 8); // AVX2, BMI1, BMI2
	static constexpr std::uint32_t avx512 = (1u << 16) | (1u << 17) | (1u << 28) | (1u << 30) | (1u << 31); // F,DQ,CD,BW,VL

	constexpr RefineISA select(RefineISA limit, bool built256, bool built512) const {
		if(limit == RefineISA::Portable || (basic & base) != base || !(extended & lzcnt) ||
		   (structured & avx2) != avx2 || (xcr0 & 0x6) != 0x6) return RefineISA::Portable;
		if(limit == RefineISA::AVX512 && built512 && (structured & avx512) == avx512 &&
		   (xcr0 & 0xe6) == 0xe6) return RefineISA::AVX512;
		return built256 ? RefineISA::AVX2 : RefineISA::Portable;
	}
};

#if defined(EMSPHINX_REFINE_AVX2) || defined(EMSPHINX_REFINE_AVX512)
RefineISA detectRefinement(RefineISA limit);
#endif

} // namespace emsphinx::sphere::detail
