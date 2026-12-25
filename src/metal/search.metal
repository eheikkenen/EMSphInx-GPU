// Single-precision search only. The host supplies SIDE, PERIOD, FOLD and
// BANDWIDTH when compiling the shader for a normalized master pattern.
#include <metal_stdlib>
using namespace metal;

constant uint height = SIDE / 2 + 1;
constant uint rows = height * SIDE;
constant uint pairs = (rows + 1) / 2;
constant uint pitch = (BANDWIDTH + 31) / 32 * 32;

// Assemble just the active orders. The table layout is [order][degree][k],
// with zeroes for k > degree. Adjacent lanes write adjacent k frequencies.
kernel void assemble(device const float2* master [[buffer(0)]],
                     device const float* wigner [[buffer(1)]],
                     device const float2* pattern [[buffer(2)]],
                     device float2* spectrum [[buffer(3)]],
                     constant uint& mirror [[buffer(4)]],
                     uint3 pos [[thread_position_in_grid]]) {
    const uint k = pos.x, n = pos.y, m = pos.z * FOLD;
    if (k >= height) return;

    float4 even(0), odd(0);
    // The negative n sum changes the sign of degrees with odd j + m.
    uint start = max(max(k & ~31u, n), m);
    if (mirror) start += (start + m) & 1;
    if (k < BANDWIDTH && n < BANDWIDTH) {
        for (uint j = start; j < BANDWIDTH; j += mirror ? 2 : 1) {
            float2 f = master[(pos.z * BANDWIDTH + j) * pitch + k];
            float2 g = pattern[n * BANDWIDTH + j] * wigner[(n * BANDWIDTH + j) * pitch + k];
            if ((j + m) & 1) odd += f.xyxy * g.xyyx;
            else            even += f.xyxy * g.xyyx;
        }
    }
    const float4 a = even + odd, b = even - odd;
    const float2 v = float2(a.x + a.y, a.w - a.z);
    const float2 w = float2(b.x - b.y, b.w + b.z) * ((k & 1) ? -1.f : 1.f);
    const float sign = ((m + n) & 1) ? -1.f : 1.f;

    // Include all padding, writing the DC and Nyquist frequencies only once.
    spectrum += pos.z * SIDE * SIDE;
    spectrum[n * SIDE + k] = v;
    const bool negK = k && 2 * k != SIDE, negN = n && 2 * n != SIDE;
    if (negK)         spectrum[n * SIDE + SIDE - k] = v * sign;
    if (negN)         spectrum[(SIDE - n) * SIDE + k] = w * sign;
    if (negK && negN) spectrum[(SIDE - n) * SIDE + SIDE - k] = w;
}

inline float2 product(float2 a, float2 b) {
    return float2(a.x * b.x - a.y * b.y, a.y * b.x + a.x * b.y);
}

// Unscaled inverse Stockham transform. P is the product of completed
// radices. Specializing each pass makes all the small DFT bounds constant.
// The same table of SIDE roots of unity serves both transform lengths.
template<uint N, uint P = 1>
struct Inverse {
    static threadgroup float2* run(threadgroup float2* src, threadgroup float2* dst,
                                   constant float2* roots, uint t) {
        constexpr uint left = N / P;
        constexpr uint R = left % 2 == 0 ? 2 : left % 3 == 0 ? 3 : left % 5 == 0 ? 5 :
                           left % 7 == 0 ? 7 : left % 11 == 0 ? 11 : 13;
        if (t < N / R) {
            float2 a[R];
            #pragma unroll
            for (uint r = 0; r < R; ++r) {
                a[r] = src[t + r * (N / R)];
                if (r && P > 1) a[r] = product(a[r], roots[(SIDE / (R * P)) * r * (t % P)]);
            }
            #pragma unroll
            for (uint j = 0; j < R; ++j) {
                float2 sum = a[0];
                #pragma unroll
                for (uint r = 1; r < R; ++r)
                    sum += j == 0 ? a[r] : product(a[r], roots[((r * j) % R) * (SIDE / R)]);
                dst[(t / P) * (P * R) + t % P + j * P] = sum;
            }
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        return Inverse<N, P * R>::run(dst, src, roots, t);
    }
};

template<uint N>
struct Inverse<N, N> {
    static threadgroup float2* run(threadgroup float2* src, threadgroup float2*,
                                   constant float2*, uint) { return src; }
};

// Z transposes the required half of the output into contiguous Y rows.
// Y leaves them in [active order][k][n] order for the last inverse.
kernel void inverseYZ(device const float2* input [[buffer(0)]],
                      device float2* output [[buffer(1)]],
                      constant float2* roots [[buffer(2)]],
                      constant uint& transpose [[buffer(3)]],
                      uint t [[thread_index_in_threadgroup]],
                      uint width [[threads_per_threadgroup]],
                      uint row [[threadgroup_position_in_grid]]) {
    threadgroup float2 a[SIDE], b[SIDE];
    for (uint i = t; i < SIDE; i += width) a[i] = input[row * SIDE + i];
    threadgroup_barrier(mem_flags::mem_threadgroup);
    threadgroup float2* result = Inverse<SIDE>::run(a, b, roots, t);
    if (transpose) {
        for (uint i = t; i < height; i += width)
            output[(row / SIDE * height + i) * SIDE + row % SIDE] = result[i];
    } else {
        for (uint i = t; i < SIDE; i += width) output[row * SIDE + i] = result[i];
    }
}

// The nonzero frequencies are multiples of FOLD. Two real rows share
// one complex transform by forming A + iB from their Hermitian spectra.
kernel void inverseX(device const float2* input [[buffer(0)]],
                     device float2* grid [[buffer(1)]],
                     constant float2* roots [[buffer(2)]],
                     uint t [[thread_index_in_threadgroup]],
                     uint width [[threads_per_threadgroup]],
                     uint pair [[threadgroup_position_in_grid]]) {
    threadgroup float2 a[PERIOD], b[PERIOD];
    constexpr uint step = FOLD / (SIDE / PERIOD);
    for (uint m = t; m <= PERIOD / 2; m += width) {
        float2 f(0), g(0);
        if (m % step == 0 && (m / step) * FOLD < BANDWIDTH) {
            uint i = (m / step) * rows + 2 * pair;
            f = input[i];
            if (2 * pair + 1 < rows) g = input[i + 1];
        }
        if (m == 0 || 2 * m == PERIOD) a[m] = float2(f.x, g.x);
        else {
            a[m] = float2(f.x - g.y, f.y + g.x);
            a[PERIOD - m] = float2(f.x + g.y, g.x - f.y);
        }
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    threadgroup float2* result = Inverse<PERIOD>::run(a, b, roots, t);
    for (uint i = t; i < PERIOD; i += width) grid[pair * PERIOD + i] = result[i];
}

struct Best {
    float value, second;
    uint key;
};

inline void consider(thread Best& top, Best candidate) {
    top.second = max(top.second, max(candidate.second, min(top.value, candidate.value)));
    if (candidate.value > top.value) {
        top.value = candidate.value;
        top.key = candidate.key;
    }
}

// Retain the runner-up, including exact ties, to detect ambiguous searches.
inline Best reduceBest(Best top, uint lane) {
    const float best = simd_max(top.value);
    const uint winner = simd_min(top.value == best ? lane : 32u);
    const uint key = simd_broadcast(top.key, ushort(winner));
    const float second = simd_max(lane == winner ? top.second : top.value);
    return Best{best, second, key};
}

constant uint cells = 2 * pairs * PERIOD;
constant uint tile = 512;
kernel void partialPeaks(device const float* grid [[buffer(0)]],
                         device const float* scale [[buffer(1)]],
                         device Best* partials [[buffer(2)]],
                         uint lane [[thread_index_in_simdgroup]],
                         uint idx [[thread_position_in_grid]]) {
    const uint group = idx / 32;
    Best top = {-INFINITY, -INFINITY, 0};
    for (uint i = group * tile + lane; i < min((group + 1) * tile, cells); i += 32) {
        // A final unpaired row leaves its imaginary component unused.
        if ((rows & 1) && i >= cells - 2 * PERIOD && (i & 1)) continue;
        consider(top, Best{grid[i] * scale[i], -INFINITY, i});
    }
    const Best result = reduceBest(top, lane);
    if (!lane) partials[group] = result;
}

// Only a peak and its neighborhood leave the shared GPU workspace.
struct Result {
    float value, second;
    uint key;
    float neighbors[27];
};

kernel void finishPeak(device const float* grid [[buffer(0)]],
                       device const float* scale [[buffer(1)]],
                       device const Best* partials [[buffer(2)]],
                       device Result* result [[buffer(3)]],
                       uint t [[thread_index_in_threadgroup]],
                       uint lane [[thread_index_in_simdgroup]],
                       uint group [[simdgroup_index_in_threadgroup]]) {
    threadgroup Best winners[8];
    Best top = {-INFINITY, -INFINITY, 0};
    for (uint i = t; i < (cells + tile - 1) / tile; i += 256) consider(top, partials[i]);
    top = reduceBest(top, lane);
    if (!lane) winners[group] = top;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (group) return;
    top = reduceBest(lane < 8 ? winners[lane] : Best{-INFINITY, -INFINITY, 0}, lane);
    const uint row = top.key / (2 * PERIOD) * 2 + top.key % 2;
    const uint col = top.key / 2 % PERIOD;
    if (!lane) {
        result->value = top.value;
        result->second = top.second;
        result->key = row * SIDE + col;
    }
    // Reflect across the Euler pole on the original grid before reducing X.
    if (lane < 27) {
        uint z = (row / SIDE + SIDE - 1 + lane / 9) % SIDE;
        const uint shift = z >= height ? SIDE / 2 : 0;
        const uint y = (row % SIDE + SIDE - 1 + lane / 3 % 3 + shift) % SIDE;
        const uint x = (col + SIDE - 1 + lane % 3 + shift) % SIDE;
        if (z >= height) z = SIDE - z;
        const uint r = z * SIDE + y;
        const uint i = 2 * ((r / 2) * PERIOD + x % PERIOD) + r % 2;
        result->neighbors[lane] = grid[i] * scale[i];
    }
}
