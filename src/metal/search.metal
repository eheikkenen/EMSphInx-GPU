// Single-precision search only. The host supplies SIDE, PERIOD, FOLD,
// BANDWIDTH and GROUPS_PER_PAIR for a normalized master pattern.
#include <metal_stdlib>
using namespace metal;

constant uint height = SIDE / 2 + 1;
constant uint rows = height * SIDE;
constant uint pairs = (rows + 1) / 2;
constant uint pitch = (BANDWIDTH + 31) / 32 * 32;

// Matches the CUDA search, which lists close calls in the same way.
constant float margin = 1e-5f;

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
inline threadgroup float2* inverseX(device const float2* input, constant float2* roots,
                                   uint pair, uint t, uint width,
                                   threadgroup float2* a, threadgroup float2* b) {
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
    return Inverse<PERIOD>::run(a, b, roots, t);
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

// Normalize while both rows are still in threadgroup memory. Only the
// two best samples per SIMD group need to reach the global reduction.
kernel void searchPairs(device const float2* input [[buffer(0)]],
                        device const float2* scale [[buffer(1)]],
                        constant float2* roots [[buffer(2)]],
                        device Best* partials [[buffer(3)]],
                        uint t [[thread_index_in_threadgroup]],
                        uint width [[threads_per_threadgroup]],
                        uint pair [[threadgroup_position_in_grid]],
                        uint lane [[thread_index_in_simdgroup]],
                        uint group [[simdgroup_index_in_threadgroup]]) {
    threadgroup float2 a[PERIOD], b[PERIOD];
    threadgroup float2* values = inverseX(input, roots, pair, t, width, a, b);
    Best top = {-INFINITY, -INFINITY, 0};
    for (uint x = t; x < PERIOD; x += width) {
        float2 v = values[x] * scale[pair * PERIOD + x];
        // Exclude the padded component from both first and second place.
        if (2 * pair + 1 >= rows) v.y = -INFINITY;
        const uint row = 2 * pair + uint(v.y > v.x);
        consider(top, Best{max(v.x, v.y), min(v.x, v.y), row * SIDE + x});
    }
    const Best result = reduceBest(top, lane);
    if (!lane) partials[pair * GROUPS_PER_PAIR + group] = result;
}

// Only a peak, its neighborhood and any close calls leave the shared GPU
// workspace. The host clears both counters, which may exceed their lists.
struct Result {
    Best best;
    float neighbors[27];
    atomic_uint pairCount, candidates;
    uint closePairs[CANDIDATES], keys[CANDIDATES];
};

// At beta = 0 and pi only the sum or difference of alpha and gamma matters,
// so every row of the slice repeats the rotations in its first row.
inline bool repeatsRotation(uint row) {
    const uint k = row / SIDE;
    return (k == 0 || 2 * k == SIDE) && row % SIDE;
}

// Find the maximum. If the runner-up is within the margin, also list the
// row pairs that listCandidates has to transform again.
kernel void reducePeaks(device const Best* partials [[buffer(0)]],
                        device Result* result [[buffer(1)]],
                        uint t [[thread_index_in_threadgroup]],
                        uint lane [[thread_index_in_simdgroup]],
                        uint group [[simdgroup_index_in_threadgroup]]) {
    threadgroup Best winners[8];
    Best top = {-INFINITY, -INFINITY, 0};
    for (uint i = t; i < pairs * GROUPS_PER_PAIR; i += 256) consider(top, partials[i]);
    top = reduceBest(top, lane);
    if (!lane) winners[group] = top;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (!group) {
        top = reduceBest(lane < 8 ? winners[lane] : Best{-INFINITY, -INFINITY, 0}, lane);
        if (!lane) winners[0] = result->best = top;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    top = winners[0];
    const float limit = top.value - margin * top.value;
    if (top.value <= 0 || top.second < limit) return;
    for (uint i = t; i < pairs * GROUPS_PER_PAIR; i += 256) {
        if (partials[i].value < limit) continue;
        const uint pair = i / GROUPS_PER_PAIR;
        bool listed = repeatsRotation(2 * pair) && repeatsRotation(2 * pair + 1);
        for (uint j = pair * GROUPS_PER_PAIR; j < i; ++j) listed |= partials[j].value >= limit;
        if (listed) continue;
        const uint slot = atomic_fetch_add_explicit(&result->pairCount, 1, memory_order_relaxed);
        if (slot < CANDIDATES) result->closePairs[slot] = pair;
    }
}

// List every rotation that rounding could have ranked below the maximum.
// Each threadgroup handles one of the listed row pairs, if there are any.
kernel void listCandidates(device const float2* input [[buffer(0)]],
                           device const float2* scale [[buffer(1)]],
                           constant float2* roots [[buffer(2)]],
                           device Result* result [[buffer(3)]],
                           uint t [[thread_index_in_threadgroup]],
                           uint width [[threads_per_threadgroup]],
                           uint slot [[threadgroup_position_in_grid]]) {
    if (slot >= atomic_load_explicit(&result->pairCount, memory_order_relaxed)) return;
    const uint pair = result->closePairs[slot];
    const float limit = result->best.value - margin * result->best.value;
    threadgroup float2 a[PERIOD], b[PERIOD];
    threadgroup float2* values = inverseX(input, roots, pair, t, width, a, b);
    for (uint x = t; x < PERIOD; x += width) {
        const float2 v = values[x] * scale[pair * PERIOD + x];
        for (uint i = 0; i < 2; ++i) {
            const uint row = 2 * pair + i;
            if (row >= rows || v[i] < limit || repeatsRotation(row)) continue;
            const uint n = atomic_fetch_add_explicit(&result->candidates, 1, memory_order_relaxed);
            if (n < CANDIDATES) result->keys[n] = row * SIDE + x;
        }
    }
}

// Recompute the nine rows through the 3x3x3 neighborhood. Each threadgroup
// repeats one paired transform and keeps three samples from the desired row.
// Exact ties go to the first candidate, so center close calls there.
kernel void gatherNeighbors(device const float2* input [[buffer(0)]],
                            device const float2* scale [[buffer(1)]],
                            constant float2* roots [[buffer(2)]],
                            device Result* result [[buffer(3)]],
                            uint t [[thread_index_in_threadgroup]],
                            uint width [[threads_per_threadgroup]],
                            uint line [[threadgroup_position_in_grid]]) {
    uint key = result->best.key;
    const uint count = atomic_load_explicit(&result->candidates, memory_order_relaxed);
    const bool complete = atomic_load_explicit(&result->pairCount, memory_order_relaxed) <= CANDIDATES &&
                          count <= CANDIDATES;
    if (complete && count > 1) {
        key = result->keys[0];
        for (uint i = 1; i < count; ++i) key = min(key, result->keys[i]);
    }
    const uint row = key / SIDE, col = key % SIDE;
    // Reflect across the Euler pole on the original grid before reducing X.
    uint z = (row / SIDE + SIDE - 1 + line / 3) % SIDE;
    const uint shift = z >= height ? SIDE / 2 : 0;
    const uint y = (row % SIDE + SIDE - 1 + line % 3 + shift) % SIDE;
    if (z >= height) z = SIDE - z;
    const uint r = z * SIDE + y;
    const uint pair = r / 2, component = r % 2;
    threadgroup float2 a[PERIOD], b[PERIOD];
    threadgroup float2* values = inverseX(input, roots, pair, t, width, a, b);
    if (t < 3) {
        const uint x = ((col + SIDE - 1 + t + shift) % SIDE) % PERIOD;
        result->neighbors[3 * line + t] = values[x][component] * scale[pair * PERIOD + x][component];
    }
}
