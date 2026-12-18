// SPDX-License-Identifier: GPL-2.0-or-later
// Compile this file once per ISA. It must contain no startup code.
#include "sht/detail/refine_kernel.hpp"

namespace emsphinx::sphere::detail {

template<RefineISA Target>
std::array<double, 2> runVariant(const LaneSums<double>& sums, bool derivatives, bool pair) {
	if(derivatives) return sums.run<true, false, Target>();
	if(pair) return sums.run<false, true, Target>();
	return sums.run<false, false, Target>();
}

template std::array<double, 2> runVariant<RefineISA::EMSPHINX_REFINE_TARGET>(
	const LaneSums<double>&, bool, bool);

} // namespace emsphinx::sphere::detail
