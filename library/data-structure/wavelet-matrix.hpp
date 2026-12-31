#pragma once
#include <immintrin.h>
#include <numeric>
#include <type_traits>
#include "library/misc/radix-sort.hpp"

struct bit_vector {
    using u32 = uint32_t;
    using u64 = uint64_t;
    static constexpr u32 w = 64;
    vector<u64> block;
    vector<u32> count;
    u32 n, zeros;

    bit_vector() = default;
    bit_vector(int size) { init(size); }
    void init(int size) {
        n = zeros = size;
        block.resize(n / w + 1);
        count.resize(block.size());
    }
    u32 get(u32 i) const { return (block[i / w] >> (i % w)) & 1; }
    void set(u32 i) { block[i / w] |= 1ULL << (i % w); }
    __attribute__((target("bmi2,popcnt"))) void build() {
        for (u32 i = 1; i < block.size(); ++i)
            count[i] = count[i - 1] + _mm_popcnt_u64(block[i - 1]);
        zeros = rank0(n);
    }
    u32 rank0(u32 i) const { return i - rank1(i); }
    __attribute__((target("bmi2,popcnt"))) u32 rank1(u32 i) const {
        return count[i / w] + _mm_popcnt_u64(_bzhi_u64(block[i / w], i % w));
    }
    __attribute__((target("bmi2,popcnt"))) array<u32, 4> split(u32 l, u32 r) const {
        u32 x = rank1(l), y = rank1(r);
        return {l - x, r - y, zeros + x, zeros + y};
    }
};

// 負の数が出てこないようにする
template <class T, bool EnableSum = false>
struct WaveletMatrix {
    using u32 = uint32_t;
    using u64 = uint64_t;
    int n, lg;
    T max_value = 0;
    vector<T> a;
    vector<bit_vector> bv;
    vector<vector<T>> pref;
    vector<T> orig_pref;

    WaveletMatrix(u32 size) : n(size), a(n) {}
    WaveletMatrix(const vector<T>& v) : n(v.size()), a(v) { build(); }
    void set(u32 i, const T& x) { assert(x >= 0); a[i] = x; }
    void build() {
        max_value = n ? *max_element(a.begin(), a.end()) : T(0);
        lg = n ? max(1, width(max_value)) : 0;
        if constexpr (EnableSum) {
            orig_pref.assign(n + 1, 0);
            partial_sum(a.begin(), a.end(), orig_pref.begin() + 1);
            pref.resize(lg);
        } else {
            keys.clear(), bucket.clear();
            positions.clear(), offsets.clear();
            if (lg > width(n - 1) + 4) return build_levels(compress());
            if constexpr (sizeof(T) > 4)
                if (lg <= 32) return build_levels(vector<u32>(a.begin(), a.end()));
        }
        build_levels(a);
    }

    pair<u32, u32> succ0(int l, int r, int h) const {
        return {bv[h].rank0(l), bv[h].rank0(r)};
    }
    pair<u32, u32> succ1(int l, int r, int h) const {
        auto& b = bv[h];
        return {b.zeros + b.rank1(l), b.zeros + b.rank1(r)};
    }
    __attribute__((target("bmi2,popcnt"))) T access(u32 k) const {
        T x = 0;
        for (int h = lg - 1; h >= 0; --h) {
            auto& b = bv[h];
            bool bit = b.get(k);
            x = x * 2 + bit;
            k = bit ? b.rank1(k) + b.zeros : b.rank0(k);
        }
        return decode(x);
    }

    T kth_smallest(u32 l, u32 r, u32 k) const {
        if (!max_value) return 0;
        array<int, 3> q{int(l), int(r), int(k)};
        return kth<1>(&q)[0];
    }
    T kth_largest(int l, int r, int k) const { return kth_smallest(l, r, r - l - 1 - k); }

    // 各 {l, r, k} に対し [l, r) の小さい方から k 番目 (0-indexed) を入力順に返す。
    // 0 <= l < r <= n, 0 <= k < r - l。
    vector<T> kth_smallest_batch(const vector<array<int, 3>>& queries) const {
        vector<T> ans(queries.size());
        if (!max_value) return ans;
        size_t i = 0;
        for (; i + 4 <= queries.size(); i += 4)
            copy_n(kth<4>(queries.data() + i).begin(), 4, ans.begin() + i);
        for (; i < queries.size(); ++i) ans[i] = kth<1>(&queries[i])[0];
        return ans;
    }

    int range_freq(int l, int r, T upper) const { return less_than<false>(l, r, upper); }
    int range_freq(int l, int r, T lower, T upper) const {
        if (lower < upper && lower + 1 == upper) return count(l, r, lower);
        return range_freq(l, r, upper) - range_freq(l, r, lower);
    }
    // [l, r) にある x の個数を返す。0 <= l <= r <= n。
    __attribute__((target("bmi2,popcnt"))) int count(int l, int r, T x) const {
        if (l >= r || x < T(0) || x > max_value) return 0;
        if (!keys.empty()) {
            u32 code = encode(x);
            if (keys[code] != x) return 0;
            if (!positions.empty()) return count_positions(code, l, r);
            x = code;
        }
        for (int h = lg - 1; h >= 0; --h) {
            auto [l0, r0, l1, r1] = bv[h].split(l, r);
            u32 mask = 0u - u32((x >> h) & 1);
            l = l0 + ((l1 - l0) & mask);
            r = r0 + ((r1 - r0) & mask);
        }
        return r - l;
    }

    T range_sum(int l, int r, T upper) const {
        static_assert(EnableSum, "range_sum requires WaveletMatrix<T, true>");
        return less_than<true>(l, r, upper);
    }
    T range_sum(int l, int r, T lower, T upper) const {
        return range_sum(l, r, upper) - range_sum(l, r, lower);
    }
    __attribute__((target("bmi2,popcnt"))) T topk_sum(int l, int r, int k) const {
        static_assert(EnableSum, "topk_sum requires WaveletMatrix<T, true>");
        if (k <= 0 || l >= r) return 0;
        if (k >= r - l) return orig_pref[r] - orig_pref[l];
        T ret = 0, value = 0;
        for (int h = lg - 1; h >= 0; --h) {
            auto [l0, r0, l1, r1] = bv[h].split(l, r);
            if (int(r1 - l1) <= k) {
                ret += pref[h][r1] - pref[h][l1];
                k -= r1 - l1;
                l = l0, r = r0;
            } else {
                value |= T(1) << h;
                l = l1, r = r1;
            }
        }
        return ret + value * T(k);
    }
    T prev_value(int l, int r, T upper) const {
        int k = range_freq(l, r, upper);
        return k ? kth_smallest(l, r, k - 1) : T(-1);
    }
    T next_value(int l, int r, T lower) const {
        int k = range_freq(l, r, lower);
        return k == r - l ? T(-1) : kth_smallest(l, r, k);
    }

private:
    vector<T> keys;
    vector<u32> bucket, positions, offsets;
    int shift = 0;

    static int width(auto x) {
        int bits = 0;
        for (; x > 0; x >>= 1) ++bits;
        return bits;
    }
    template <class U>
    void build_levels(vector<U> cur) {
        bv.assign(lg, bit_vector(n));
        if (!lg) return;
        if constexpr (EnableSum) {
            for (int h = lg - 1; h >= 0; --h) {
                pref[h].resize(n + 1);
                build_level<true>(cur, pref[h], h);
            }
        } else {
            vector<U> ones(lg > 1 ? n : 0);
            for (int h = lg - 1; h > 0; --h) build_level<true>(cur, ones, h);
            build_level<false>(cur, ones, 0);
        }
    }

    static constexpr auto shuffle_masks = [] {
        array<array<uint8_t, 16>, 16> masks{};
        for (int m = 0; m < 16; ++m)
            for (int b = 0, k = 0; b < 16; ++b)
                if (m >> (b / 4) & 1) masks[m][k++] = b;
        return masks;
    }();

    template <bool Partition, class U>
    __attribute__((target("ssse3,popcnt"))) void build_level(vector<U>& cur, vector<U>& ones, int h) {
        auto& level = bv[h];
        u32 zero_count = 0, ones_count = 0;
        for (u32 i = 0; i < u32(n); i += bit_vector::w) {
            u64 bits = 0;
            u32 j = i, end = min(i + bit_vector::w, u32(n));
            if constexpr (is_integral_v<U> && sizeof(U) == 4) {
                for (; j + 4 <= end; j += 4) {
                    auto v = _mm_loadu_si128((const __m128i*)(cur.data() + j));
                    u32 m = _mm_movemask_ps(_mm_castsi128_ps(_mm_slli_epi32(v, 31 - h)));
                    bits |= u64(m) << (j - i);
                    if constexpr (Partition) {
                        auto m0 = _mm_loadu_si128((const __m128i*)shuffle_masks[15 - m].data());
                        auto m1 = _mm_loadu_si128((const __m128i*)shuffle_masks[m].data());
                        _mm_storeu_si128((__m128i*)(cur.data() + zero_count), _mm_shuffle_epi8(v, m0));
                        _mm_storeu_si128((__m128i*)(ones.data() + ones_count), _mm_shuffle_epi8(v, m1));
                        u32 cnt = _mm_popcnt_u32(m);
                        ones_count += cnt, zero_count += 4 - cnt;
                    }
                }
            }
            for (; j < end; ++j) {
                U x = cur[j];
                u32 bit = (x >> h) & 1;
                bits |= u64(bit) << (j - i);
                if constexpr (Partition) {
                    cur[zero_count] = ones[ones_count] = x;
                    ones_count += bit, zero_count += 1 - bit;
                }
            }
            level.block[i / bit_vector::w] = bits;
        }
        level.build();
        if constexpr (Partition) copy_n(ones.begin(), ones_count, cur.begin() + zero_count);
        if constexpr (EnableSum) {
            ones[0] = 0;
            partial_sum(cur.begin(), cur.end(), ones.begin() + 1);
        }
    }

    vector<u32> compress() {
        auto it = find_if(a.begin(), a.end(), [&](T x) { return x != max_value; });
        if (it == a.end()) {
            keys = {max_value};
            lg = 0;
            return {};
        }
        vector<u32> cur(n);
        T low = *it;
        if (all_of(it, a.end(), [&](T x) { return x == low || x == max_value; })) {
            keys = {low, max_value};
            lg = 1;
            for (int i = 0; i < n; ++i) cur[i] = a[i] == max_value;
            return cur;
        }
        vector<u32> order(n);
        iota(order.begin(), order.end(), 0u);
        if constexpr (is_integral_v<T> && !is_same_v<T, bool> && sizeof(T) <= 8)
            radix_sort(order, [&](u32 i) { return a[i]; });
        else
            stable_sort(order.begin(), order.end(), [&](u32 i, u32 j) { return a[i] < a[j]; });
        for (int j = 0; j < n; ++j) {
            u32 i = order[j];
            if (keys.empty() || keys.back() != a[i]) {
                keys.push_back(a[i]);
                offsets.push_back(j);
            }
            cur[i] = keys.size() - 1;
        }
        lg = width(keys.size() - 1);
        if ((u64(keys.size()) << lg) >= u64(n)) {
            offsets.push_back(n);
            positions.swap(order);
        }
        shift = width(max_value) - lg;
        bucket.resize(size_t(max_value >> shift) + 2);
        for (T x : keys) ++bucket[size_t(x >> shift) + 1];
        partial_sum(bucket.begin(), bucket.end(), bucket.begin());
        return cur;
    }

    // 0 <= x <= max_value。上位ビットで二分探索の範囲を絞る。
    u32 encode(T x) const {
        if (lg <= 1) return keys.front() < x;
        u32 b = x >> shift;
        auto first = keys.begin() + bucket[b];
        if (*first >= x) return bucket[b];
        return lower_bound(first + 1, keys.begin() + bucket[b + 1], x) - keys.begin();
    }
    T decode(T code) const { return EnableSum || keys.empty() ? code : keys[code]; }

    int count_positions(u32 code, u32 l, u32 r) const {
        u32 lo = offsets[code], hi = lo, len = offsets[code + 1] - lo;
        if (len <= 8)
            return count_if(positions.begin() + lo, positions.begin() + lo + len,
                            [&](u32 i) { return i - l < r - l; });
        for (; len > 1; len -= len / 2) {
            u32 step = len / 2;
            if (positions[lo + step - 1] < l) lo += step;
            if (positions[hi + step - 1] < r) hi += step;
        }
        return (hi + (positions[hi] < r)) - (lo + (positions[lo] < l));
    }

    template <bool Sum>
    __attribute__((target("bmi2,popcnt"))) auto less_than(int l, int r, T upper) const {
        conditional_t<Sum, T, int> ret = 0;
        if (l >= r || upper <= 0) return ret;
        if (upper > max_value) {
            if constexpr (Sum) return T(orig_pref[r] - orig_pref[l]);
            else return r - l;
        }
        if (!keys.empty()) upper = encode(upper);
        for (int h = lg - 1; h >= 0; --h) {
            auto [l0, r0, l1, r1] = bv[h].split(l, r);
            if ((upper >> h) & 1) {
                if constexpr (Sum) ret += pref[h][r0] - pref[h][l0];
                else ret += r0 - l0;
                l = l1, r = r1;
            } else l = l0, r = r0;
        }
        return ret;
    }

    template <int B>
    __attribute__((target("bmi2,popcnt"))) array<T, B> kth(const array<int, 3>* queries) const {
        array<int, 3> q[B];
        copy_n(queries, B, q);
        array<T, B> ans{};
        for (int h = lg - 1; h >= 0; --h) {
            #pragma GCC unroll 4
            for (int j = 0; j < B; ++j) {
                auto& [l, r, k] = q[j];
                auto [l0, r0, l1, r1] = bv[h].split(l, r);
                int zeros = r0 - l0;
                bool bit = k >= zeros;
                u32 mask = 0u - u32(bit);
                l = l0 + ((l1 - l0) & mask);
                r = r0 + ((r1 - r0) & mask);
                k -= zeros & mask;
                ans[j] = ans[j] * 2 + bit;
            }
        }
        for (T& x : ans) x = decode(x);
        return ans;
    }
};
