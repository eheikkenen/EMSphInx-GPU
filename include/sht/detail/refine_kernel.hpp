// SPDX-License-Identifier: GPL-2.0-or-later
#pragma once

// Keep this numerical kernel independent of FFTW, CUDA and application
// startup. Only the explicitly compiled variants may use newer instructions.
#include <algorithm>
#include <array>
#include <complex>
#include <cstddef>
#include "portability/refine.hpp"

#if defined(_MSC_VER)
#define EMSPHINX_REFINE_RESTRICT __restrict
#elif defined(__GNUC__)
#define EMSPHINX_REFINE_RESTRICT __restrict__
#else
#define EMSPHINX_REFINE_RESTRICT
#endif

// Each row occupies a separate padded range of the scratch buffer.
// Compilers cannot always infer this for the simultaneous accumulators.
#if defined(__GNUC__) && !defined(__clang__)
#define EMSPHINX_INDEPENDENT_ROWS _Pragma("GCC ivdep")
#elif defined(_MSC_VER) && !defined(__clang__)
#define EMSPHINX_INDEPENDENT_ROWS __pragma(loop(ivdep))
#else
#define EMSPHINX_INDEPENDENT_ROWS
#endif

namespace emsphinx::sphere::detail {

// All allocation, angle evaluation and table ownership stay with the
// portable caller. No compiler-specific vector types cross this boundary.
template<typename Real>
struct LaneSums {
	const size_t mBW, S, L, fold;
	const bool mirror, nB, isType0;
	const Real t, csc, t0, tN;
	const std::complex<Real> *flm, *flm2, *gln, *alphaPhase, *gammaPhase;
	const Real *pc2, *ps2, *betaScale, *rootJX, *invRoot, *seedKM, *pE;
	Real *scratch, *jac, *hes;

	static constexpr size_t nState = 4, nConst = 8, nFixed = 5;
	template<bool Derivatives, bool Pair>
	static constexpr size_t nSum = Derivatives ? 12 : (Pair ? 8 : 4);
	template<bool Derivatives, bool Pair>
	static constexpr size_t nTotal = Derivatives ? 10 : (Pair ? 2 : 1);

	template<bool Derivatives, bool Pair>
	static size_t scratchSize(size_t stride, size_t lanes) {
		return lanes * (2 * stride + nState + nConst + nFixed + nSum<Derivatives, Pair> + nTotal<Derivatives, Pair>);
	}

	// Give each variant distinct template and lambda symbols even when
	// the compiler decides against inlining.
	template<bool Derivatives, bool Pair, RefineISA Target = RefineISA::Portable>
	std::array<Real, 2> run() const {
		// Each chain uses u_jkm_0 (x = 1-c) when c = cos >= 0, otherwise u_jkm_2 (x = c):
		//   u_jkm_0 = -x * J - (KM - J), u_jkm_2 = x * J - KM with J = j (j-1).
		// The forward chain has c = t and the reflected chain (pi - beta) has c = -t.
		const int B = static_cast<int>(mBW);
		const Real sxP = isType0 ? -t0 : t0;
		const Real sxN = isType0 ? tN : -tN;
		const bool jP  = isType0;//forward chain subtracts KM - J
		const bool jN  = !isType0;//reflected chain subtracts KM - J

		//scratch: transposed spectrum, recursion state, per order constants and sums
		constexpr int partial = nSum<Derivatives, Pair>;
		constexpr int totals = nTotal<Derivatives, Pair>;
		// Rows are padded to whole vectors. Rows that are not active yet hold
		// zeros and the padded table entries are zero, so they contribute
		// nothing and the loops run without scalar remainders.
		auto vecEnd = [](int count) {return (count + 7) / 8 * 8;};
		Real* const gRe = scratch;
		Real* const gIm = gRe + S * L;
		Real* const lane = gIm + S * L;
		Real* const dP  = lane +  0 * L;//d^j_{m,n}(beta) * sign
		Real* const dPm = lane +  1 * L;//previous degree
		Real* const dN  = lane +  2 * L;//d^j_{m,n}(pi - beta) * sign
		Real* const dNm = lane +  3 * L;//previous degree
		Real* const mnL = lane +  4 * L;//m * n
		Real* const sgn = lane +  5 * L;//sign relating this row to the recursion for max(m,n), min(m,n)
		Real* const wPL = lane +  6 * L;//second derivative weights
		Real* const wNL = lane +  7 * L;
		Real* const agR = lane +  8 * L;//alpha and gamma phases for +n
		Real* const agI = lane +  9 * L;
		Real* const anR = lane + 10 * L;//alpha and gamma phases for -n
		Real* const anI = lane + 11 * L;
		Real* const sum = lane + (nState + nConst) * L;
		Real* const gmR = sum + partial * L;//gamma phases
		Real* const gmI = gmR + L;
		Real* const nV  = gmI + L;//n
		Real* const nPr = nV  + L;//(-1)^n
		Real* const nNz = nPr + L;//1 for n > 0
		Real* const tot = nNz + L;//per row totals over all orders
		EMSPHINX_INDEPENDENT_ROWS
		for(int n = 0; n < int(L); ++n) {
			const bool live = n < B;
			gmR[n] = live ? gammaPhase[n].real() : Real(0);
			gmI[n] = live ? gammaPhase[n].imag() : Real(0);
			nV [n] = Real(n);
			nPr[n] = n % 2 ? Real(-1) : Real(1);
			nNz[n] = n ? Real(1) : Real(0);
		}
		std::fill(tot, tot + totals * L, Real(0));

		// Transpose to [degree][order]. Padded lanes read entries with order > degree,
		// which the spectra leave unspecified, so store zeros there.
		for(int j = 0; j < B; ++j) {
			Real* const re = gRe + j * L;
			Real* const im = gIm + j * L;
			for(int n = 0; n <= j; ++n) {
				re[n] = gln[n * S + j].real();
				im[n] = gln[n * S + j].imag();
			}
			std::fill(re + j + 1, re + L, Real(0));
			std::fill(im + j + 1, im + L, Real(0));
		}

		const int flmFold = static_cast<int>(std::max(size_t(1), std::min(mBW, fold)));
		for(int m = 0; m < B; m += flmFold) {
			//per order constants, padded rows stay finite and inactive
			std::fill(dP, dP + nState * L, Real(0));
			{
				const Real aR = alphaPhase[m].real(), aI = alphaPhase[m].imag();
				const Real mV = Real(m);
				const Real mPr = m % 2 ? Real(-1) : Real(1);
				const Real low = nB ? Real(1) : Real(0);//rows with n > m take the sign when beta >= 0
				const Real csc2 = csc * csc;
				EMSPHINX_INDEPENDENT_ROWS
				for(int n = 0; n < int(L); ++n) {
					//detail::conjMult(alpha_m, gamma_n), negated for odd m + n and odd m respectively
					const Real rr = aR * gmR[n], ii = aI * gmI[n];
					const Real ri = aR * gmI[n], ir = aI * gmR[n];
					const Real par = mPr * nPr[n];
					agR[n] = (rr - ii) * par;
					agI[n] = (ir + ri) * par;
					anR[n] = (rr + ii) * mPr;
					anI[n] = (ir - ri) * mPr;
					mnL[n] = mV * nV[n];
					const Real flip = nV[n] <= mV ? low : Real(1) - low;
					sgn[n] = flip * par + (Real(1) - flip);
					if constexpr(Derivatives) {
						const Real d = mV - nV[n];
						wPL[n] = (d * d + Real(2) * mnL[n] * (1-t)) * csc2;
						wNL[n] = (d * d + Real(2) * mnL[n] * (1+t)) * csc2;
					}
				}
			}
			std::fill(sum, sum + partial * L, Real(0));

			//first and second recursion terms for d^j_{K,M} with K = max(m,n), M = min(m,n)
			auto seed1 = [&](const int n) {
				const int K = std::max(m, n), M = std::min(m, n);
				const Real e = pE[K * S + M];
				dP [n] = pc2[K+M] * ps2[K-M] * e * sgn[n];
				dN [n] = ps2[K+M] * pc2[K-M] * e * sgn[n];
				dPm[n] = 0;
				dNm[n] = 0;
			};
			auto seed2 = [&](const int n) {
				const int K = std::max(m, n), M = std::min(m, n);
				const Real s = seedKM[K * S + M];
				const Real u0 = -t0 * (K + 1) - (M - 1 - K);//wigner::u_km_0
				const Real u2 =  t0 * (K + 1) -  M         ;//wigner::u_km_2
				const Real v0 = -tN * (K + 1) - (M - 1 - K);
				const Real v2 =  tN * (K + 1) -  M         ;
				const Real aP = s * (isType0 ? u0 : u2);
				const Real aN = s * (isType0 ? v2 : v0);
				dPm[n] = dP[n];
				dNm[n] = dN[n];
				dP[n] *= aP;
				dN[n] *= aN;
			};

			for(int j = m; j < B; ++j) {
				//advance every active row to degree j
				if(j == m) {
					for(int n = 0; n <= m; ++n) seed1(n);
				} else if(j == m + 1) {
					for(int n = 0; n <= m; ++n) seed2(n);
					seed1(j);
				} else {
					const Real J    = Real((j - 1) * j);
					const Real tw   = Real(2 * j - 1);
					const Real wM   = invRoot[j * L + m] / Real(j - 1);
					const Real bM   = rootJX[(j - 1) * L + m] * Real(j);
					const Real offP = jP ? J : Real(0);
					const Real offN = jN ? J : Real(0);
					const Real sxPJ = sxP * J;
					const Real sxNJ = sxN * J;
					const Real* const EMSPHINX_REFINE_RESTRICT wRow = invRoot + j * L;
					const Real* const EMSPHINX_REFINE_RESTRICT bRow = rootJX + (j - 1) * L;
					Real* const EMSPHINX_REFINE_RESTRICT p0 = dP;
					Real* const EMSPHINX_REFINE_RESTRICT p1 = dPm;
					Real* const EMSPHINX_REFINE_RESTRICT q0 = dN;
					Real* const EMSPHINX_REFINE_RESTRICT q1 = dNm;
					const Real* const EMSPHINX_REFINE_RESTRICT km = mnL;
					// Rows j-1 and j are seeded below. The padded loop also passes over
					// them, so take the second seed from the value before the loop.
					const Real keepP = dP[j - 1], keepN = dN[j - 1];
					const int nEnd = vecEnd(j - 1);
					EMSPHINX_INDEPENDENT_ROWS
					for(int n = 0; n < nEnd; ++n) {
						const Real w  = wRow[n] * wM;
						const Real b  = w * (bRow[n] * bM);
						const Real aP = w * ((sxPJ - (km[n] - offP)) * tw);
						const Real aN = w * ((sxNJ - (km[n] - offN)) * tw);
						const Real nP = aP * p0[n] - b * p1[n];
						const Real nN = aN * q0[n] - b * q1[n];
						p1[n] = p0[n];
						q1[n] = q0[n];
						p0[n] = nP;
						q0[n] = nN;
					}
					dP[j - 1] = keepP;
					dN[j - 1] = keepN;
					seed2(j - 1);
					seed1(j);
				}

				//accumulate this degree for all rows with max(m, n) <= j
				if(mirror && (j + m) % 2) continue;
				const Real fr = flm[m * S + j].real();
				const Real fi = flm[m * S + j].imag();
				const Real sv = (j + m) % 2 ? Real(-1) : Real(1);//sign of f^j_m g^j_n
				const Real* const EMSPHINX_REFINE_RESTRICT gr = gRe + j * L;
				const Real* const EMSPHINX_REFINE_RESTRICT gi = gIm + j * L;
				const Real* const EMSPHINX_REFINE_RESTRICT p0 = dP;
				const Real* const EMSPHINX_REFINE_RESTRICT q0 = dN;
				const int nEnd = vecEnd(j + 1);
				if constexpr(Derivatives) {
					const Real jj    = Real(j * j);
					const Real c1    = jj * t;
					const Real jj1   = Real(j * (j + 1));
					const Real scale = betaScale[j];
					const Real tcsc  = t * csc;
					const Real qM    = rootJX[j * L + m];
					const Real* const EMSPHINX_REFINE_RESTRICT qRow = rootJX + j * L;
					const Real* const EMSPHINX_REFINE_RESTRICT p1 = dPm;
					const Real* const EMSPHINX_REFINE_RESTRICT q1 = dNm;
					const Real* const EMSPHINX_REFINE_RESTRICT km = mnL;
					const Real* const EMSPHINX_REFINE_RESTRICT wp = wPL;
					const Real* const EMSPHINX_REFINE_RESTRICT wn = wNL;
					Real* const EMSPHINX_REFINE_RESTRICT s0 = sum + 0 * L;
					Real* const EMSPHINX_REFINE_RESTRICT s1 = sum + 1 * L;
					Real* const EMSPHINX_REFINE_RESTRICT s2 = sum + 2 * L;
					Real* const EMSPHINX_REFINE_RESTRICT s3 = sum + 3 * L;
					Real* const EMSPHINX_REFINE_RESTRICT s4 = sum + 4 * L;
					Real* const EMSPHINX_REFINE_RESTRICT s5 = sum + 5 * L;
					Real* const EMSPHINX_REFINE_RESTRICT s6 = sum + 6 * L;
					Real* const EMSPHINX_REFINE_RESTRICT s7 = sum + 7 * L;
					Real* const EMSPHINX_REFINE_RESTRICT s8 = sum + 8 * L;
					Real* const EMSPHINX_REFINE_RESTRICT s9 = sum + 9 * L;
					Real* const EMSPHINX_REFINE_RESTRICT sA = sum + 10 * L;
					Real* const EMSPHINX_REFINE_RESTRICT sB = sum + 11 * L;
					EMSPHINX_INDEPENDENT_ROWS
					for(int n = 0; n < nEnd; ++n) {
						const Real rr = fr * gr[n], ii = fi * gi[n];
						const Real ri = fr * gi[n], ir = fi * gr[n];
						const Real vcr = rr + ii, vci = ir - ri;
						const Real vpr = (rr - ii) * sv, vpi = (ir + ri) * sv;
						const Real Q   = qM * qRow[n];
						const Real d0P = p0[n], d0N = q0[n];
						const Real d1P = ((c1 - km[n]) * d0P - Q * p1[n]) * scale;
						const Real d1N = ((c1 + km[n]) * d0N + Q * q1[n]) * scale;
						const Real d2P = (wp[n] - jj1) * d0P - tcsc * d1P;
						const Real d2N = (wn[n] - jj1) * d0N - tcsc * d1N;
						s0[n] += vcr * d0P; s1[n] += vci * d0P;
						s2[n] += vpr * d0N; s3[n] += vpi * d0N;
						s4[n] += vcr * d1P; s5[n] += vci * d1P;
						s6[n] += vpr * d1N; s7[n] += vpi * d1N;
						s8[n] += vcr * d2P; s9[n] += vci * d2P;
						sA[n] += vpr * d2N; sB[n] += vpi * d2N;
					}
				} else {
					const auto accumulate = [](const int count, const Real ar, const Real ai, const Real sign, const size_t stride,
					                           const Real* const EMSPHINX_REFINE_RESTRICT gr, const Real* const EMSPHINX_REFINE_RESTRICT gi,
					                           const Real* const EMSPHINX_REFINE_RESTRICT p0, const Real* const EMSPHINX_REFINE_RESTRICT q0,
					                           Real* const s) {
						Real* const EMSPHINX_REFINE_RESTRICT s0 = s + 0 * stride;
						Real* const EMSPHINX_REFINE_RESTRICT s1 = s + 1 * stride;
						Real* const EMSPHINX_REFINE_RESTRICT s2 = s + 2 * stride;
						Real* const EMSPHINX_REFINE_RESTRICT s3 = s + 3 * stride;
						EMSPHINX_INDEPENDENT_ROWS
						for(int n = 0; n < count; ++n) {
							const Real rr = ar * gr[n], ii = ai * gi[n];
							const Real ri = ar * gi[n], ir = ai * gr[n];
							s0[n] += (rr + ii) * p0[n];
							s1[n] += (ir - ri) * p0[n];
							s2[n] += (rr - ii) * sign * q0[n];
							s3[n] += (ir + ri) * sign * q0[n];
						}
					};
					accumulate(nEnd, fr, fi, sv, L, gr, gi, p0, q0, sum);
					if constexpr(Pair) accumulate(nEnd, flm2[m * S + j].real(), flm2[m * S + j].imag(), sv, L, gr, gi, p0, q0, sum + 4 * L);
				}
			}

			//combine the per row sums with the alpha and gamma phases, keeping a total per row
			{
				const Real mV  = Real(m);
				const Real mNz = m ? Real(1) : Real(0);
				const int nEnd = vecEnd(B);
				if constexpr(Derivatives) {
					const Real* const EMSPHINX_REFINE_RESTRICT s0 = sum;
					Real* const EMSPHINX_REFINE_RESTRICT w0 = tot;
					EMSPHINX_INDEPENDENT_ROWS
					for(int n = 0; n < nEnd; ++n) {
						const Real pr = agR[n], pi = agI[n], nr = anR[n], ni = anI[n];
						const Real rp0 = pr * s0[ 0*L+n] - pi * s0[ 1*L+n], ip0 = pi * s0[ 0*L+n] + pr * s0[ 1*L+n];
						const Real rn0 = nr * s0[ 2*L+n] - ni * s0[ 3*L+n], in0 = ni * s0[ 2*L+n] + nr * s0[ 3*L+n];
						const Real rp1 = pr * s0[ 4*L+n] - pi * s0[ 5*L+n], ip1 = pi * s0[ 4*L+n] + pr * s0[ 5*L+n];
						const Real rn1 = nr * s0[ 6*L+n] - ni * s0[ 7*L+n], in1 = ni * s0[ 6*L+n] + nr * s0[ 7*L+n];
						const Real rp2 = pr * s0[ 8*L+n] - pi * s0[ 9*L+n];
						const Real rn2 = nr * s0[10*L+n] - ni * s0[11*L+n];
						const Real both   = mNz + nNz[n] - mNz * nNz[n];//1 if m or n is nonzero
						const Real weight = Real(1) + mNz * nNz[n];//2 if both are nonzero
						const Real wm = weight * mV, wn = weight * nV[n];
						const Real value = weight * (rp0 + both * rn0);
						w0[0*L+n] += value;
						w0[1*L+n] -= wm * (ip0 + in0);
						w0[2*L+n] += weight * (rp1 + both * rn1);
						w0[3*L+n] -= wn * (ip0 - in0);
						w0[4*L+n] -= mV * mV * value;
						w0[5*L+n] += weight * (rp2 + both * rn2);
						w0[6*L+n] -= nV[n] * nV[n] * value;
						w0[7*L+n] -= wm * (ip1 + in1);
						w0[8*L+n] -= wn * (ip1 - in1);
						w0[9*L+n] -= wm * nV[n] * (rp0 - rn0);
					}
				} else {
					for(int k = 0; k < totals; ++k) {
						const Real* const EMSPHINX_REFINE_RESTRICT s0 = sum + 4 * k * L;
						Real* const EMSPHINX_REFINE_RESTRICT w0 = tot + k * L;
						EMSPHINX_INDEPENDENT_ROWS
						for(int n = 0; n < nEnd; ++n) {
							const Real p = agR[n] * s0[n] - agI[n] * s0[L+n];
							const Real q = anR[n] * s0[2*L+n] - anI[n] * s0[3*L+n];
							const Real weight = Real(1) + mNz * nNz[n];
							w0[n] += weight * p + (nNz[n] + mNz) * q;
						}
					}
				}
			}
		}

		Real wrk[10] = {};
		for(int k = 0; k < totals; ++k) {
			for(int n = 0; n < B; ++n) wrk[k] += tot[k * L + n];
		}
		const Real secondary = Pair ? wrk[1] : Real(0);

		//copy result to outputs and return correlation
		if constexpr(Derivatives) {
			std::copy(wrk + 1, wrk + 4, jac);
			hes[0] = wrk[4+0]; hes[1] = wrk[4+3]; hes[2] = wrk[4+5];
			                   hes[4] = wrk[4+1]; hes[5] = wrk[4+4];
			                                      hes[8] = wrk[4+2];
			hes[3] = hes[1];
			hes[6] = hes[2]; hes[7] = hes[5];
		}
		return {wrk[0], secondary};
	}
};

template<RefineISA Target>
std::array<double, 2> runVariant(const LaneSums<double>& sums, bool derivatives, bool pair);

} // namespace emsphinx::sphere::detail

#undef EMSPHINX_INDEPENDENT_ROWS
#undef EMSPHINX_REFINE_RESTRICT
