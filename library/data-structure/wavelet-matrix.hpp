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

    inline u32 get(u32 i) const { return u32(block[i / w] >> (i % w)) & 1u; }
    inline void set(u32 i) { block[i / w] |= 1ULL << (i % w); }

    bit_vector() = default;
    bit_vector(int _n) { init(_n); }

    __attribute__((optimize("O3", "unroll-loops"))) void init(int _n) {
        n = zeros = _n;
        block.resize(n / w + 1, 0);
        count.resize(block.size(), 0);
    }

    __attribute__((target("bmi2,popcnt"))) void build() {
        for (u32 i = 1; i < block.size(); ++i)
            count[i] = count[i - 1] + _mm_popcnt_u64(block[i - 1]);
        zeros = rank0(n);
    }

    __attribute__((target("bmi2,popcnt"))) inline u32 rank0(u32 i) const {
        return i - rank1(i);
    }

    __attribute__((target("bmi2,popcnt"))) inline u32 rank1(u32 i) const {
        return count[i / w] + _mm_popcnt_u64(_bzhi_u64(block[i / w], i % w));
    }
};

// 負の数が出てこないようにする
template <typename T, bool EnableSum = false>
struct WaveletMatrix {
    using u32 = uint32_t;
    using u64 = uint64_t;

    int n, lg;
    T max_value = 0;
    vector<T> a;
    vector<bit_vector> bv;
    vector<vector<T>> pref;
    vector<T> orig_pref;

    WaveletMatrix(u32 _n) : n(_n), a(n) {}
    WaveletMatrix(const vector<T>& _a) : n(_a.size()), a(_a) { build(); }

    __attribute__((optimize("O3"))) void build() {
        max_value = a.empty() ? T(0) : *max_element(begin(a), end(a));
        lg = a.empty() ? 0 : max(1, bit_width(max_value));

        if constexpr (EnableSum) {
            orig_pref.assign(n + 1, 0);
            for (int i = 0; i < n; ++i) orig_pref[i + 1] = orig_pref[i] + a[i];
            pref.assign(lg, vector<T>(n + 1, 0));
        }

        vector<T> cur = a, nxt(n), ones(n);
        if constexpr (!EnableSum) {
            keys.clear();
            if (lg > bit_width(n - 1) + 4) compress(cur);
        }
        bv.assign(lg, n);

        for (int h = lg - 1; h >= 0; --h) {
            auto& level = bv[h];
            u32 zero_count = 0, one_count = 0;
            for (u32 i = 0; i < u32(n); i += bit_vector::w) {
                u64 bits = 0;
                u32 end = min(i + bit_vector::w, u32(n));
                for (u32 j = i; j < end; ++j) {
                    T value = cur[j];
                    u32 bit = (value >> h) & 1;
                    bits |= u64(bit) << (j - i);
                    nxt[zero_count] = ones[one_count] = value;
                    zero_count += 1 - bit;
                    one_count += bit;
                }
                level.block[i / bit_vector::w] = bits;
            }
            copy_n(ones.begin(), one_count, nxt.begin() + zero_count);
            level.build();

            if constexpr (EnableSum) {
                for (int i = 0; i < n; ++i) pref[h][i + 1] = pref[h][i] + nxt[i];
            }

            swap(cur, nxt);
        }
    }

    void set(u32 i, const T& x) {
        assert(x >= 0);
        a[i] = x;
    }

    inline pair<u32, u32> succ0(int l, int r, int h) const {
        return {bv[h].rank0(l), bv[h].rank0(r)};
    }

    inline pair<u32, u32> succ1(int l, int r, int h) const {
        u32 l0 = bv[h].rank0(l), r0 = bv[h].rank0(r), zeros = bv[h].zeros;
        return {l + zeros - l0, r + zeros - r0};
    }

    __attribute__((target("bmi2,popcnt"))) T access(u32 k) const {
        T ret = 0;
        for (int h = lg - 1; h >= 0; --h) {
            const auto& level = bv[h];
            bool bit = level.get(k);
            ret = ret * 2 + bit;
            k = bit ? level.rank1(k) + level.zeros : level.rank0(k);
        }
        return decode(ret);
    }

    T kth_smallest(u32 l, u32 r, u32 k) const {
        if (max_value == 0) return 0;
        array<int, 3> q{int(l), int(r), int(k)};
        return u32(n) <= 2 * bit_vector::w ? kth<1, false>(&q)[0] : kth<1>(&q)[0];
    }

    // 各 {l, r, k} に対し [l, r) の小さい方から k 番目 (0-indexed) を入力順に返す。
    // 0 <= l < r <= n, 0 <= k < r - l。
    vector<T> kth_smallest_batch(const vector<array<int, 3>>& queries) const {
        vector<T> ans(queries.size());
        if (max_value == 0) return ans;
        size_t i = 0;
        for (; i + 4 <= queries.size(); i += 4) {
            auto values = kth<4>(queries.data() + i);
            copy(values.begin(), values.end(), ans.begin() + i);
        }
        for (; i < queries.size(); ++i) ans[i] = kth<1>(&queries[i])[0];
        return ans;
    }

    T kth_largest(int l, int r, int k) const {
        return kth_smallest(l, r, r - l - k - 1);
    }

    int range_freq(int l, int r, T upper) const {
        return range_less<false>(l, r, upper);
    }

    int range_freq(int l, int r, T lower, T upper) const {
        return range_freq(l, r, upper) - range_freq(l, r, lower);
    }

    __attribute__((target("bmi2,popcnt"))) T range_sum(int l, int r, T upper) const {
        static_assert(EnableSum, "range_sum requires WaveletMatrix<T, true>");
        return range_less<true>(l, r, upper);
    }

    T range_sum(int l, int r, T lower, T upper) const {
        return range_sum(l, r, upper) - range_sum(l, r, lower);
    }

    __attribute__((target("bmi2,popcnt"))) T topk_sum(int l, int r, int k) const {
        static_assert(EnableSum, "topk_sum requires WaveletMatrix<T, true>");
        if (k <= 0 || l >= r) return T(0);
        if (k >= r - l) return orig_pref[r] - orig_pref[l];

        T ret = 0, value = 0;
        for (int h = lg - 1; h >= 0; --h) {
            u32 l0 = bv[h].rank0(l), r0 = bv[h].rank0(r);
            u32 one_cnt = (r - l) - (r0 - l0);
            u32 l1 = l + bv[h].zeros - l0;
            u32 r1 = r + bv[h].zeros - r0;

            if ((int)one_cnt <= k) {
                ret += pref[h][r1] - pref[h][l1];
                k -= one_cnt;
                l = l0, r = r0;
            } else {
                value |= T(1) << h;
                l = l1, r = r1;
            }
        }
        return ret + value * T(k);
    }

    T prev_value(int l, int r, T upper) const {
        int cnt = range_freq(l, r, upper);
        return cnt == 0 ? T(-1) : kth_smallest(l, r, cnt - 1);
    }

    T next_value(int l, int r, T lower) const {
        int cnt = range_freq(l, r, lower);
        return cnt == r - l ? T(-1) : kth_smallest(l, r, cnt);
    }

private:
    vector<T> keys;

    template <typename Int>
    static int bit_width(Int value) {
        int width = 0;
        for (; value > 0; value >>= 1) ++width;
        return width;
    }

    void compress(vector<T>& cur) {
        vector<u32> order(n);
        iota(order.begin(), order.end(), 0u);
        if constexpr (is_integral_v<T> && !is_same_v<T, bool> && sizeof(T) <= 8) {
            radix_sort(order, [&](u32 i) { return a[i]; });
        } else {
            sort(order.begin(), order.end(), [&](u32 i, u32 j) { return a[i] < a[j]; });
        }
        for (u32 i : order) {
            if (keys.empty() || keys.back() != a[i]) keys.push_back(a[i]);
            cur[i] = keys.size() - 1;
        }
        lg = bit_width(keys.size() - 1);
    }

    T decode(T code) const {
        return EnableSum || keys.empty() ? code : keys[code];
    }

    template <bool Sum>
    __attribute__((target("bmi2,popcnt"))) auto range_less(int l, int r, T upper) const {
        conditional_t<Sum, T, int> ret = 0;
        if (l >= r || upper <= 0) return ret;
        if (upper > max_value) {
            if constexpr (Sum) return T(orig_pref[r] - orig_pref[l]);
            else return r - l;
        }
        if (!keys.empty()) upper = lower_bound(keys.begin(), keys.end(), upper) - keys.begin();
        for (int h = lg - 1; h >= 0; --h) {
            const auto& level = bv[h];
            bool f = (upper >> h) & 1;
            u32 l0 = level.rank0(l), r0 = level.rank0(r);
            if (f) {
                if constexpr (Sum) ret += pref[h][r0] - pref[h][l0];
                else ret += r0 - l0;
                l += level.zeros - l0;
                r += level.zeros - r0;
            } else {
                l = l0, r = r0;
            }
        }
        return ret;
    }

    template <int B, bool Branchless = true>
    __attribute__((target("bmi2,popcnt"))) array<T, B> kth(const array<int, 3>* queries) const {
        array<int, 3> q[B];
        copy_n(queries, B, q);
        array<T, B> ans{};
        for (int h = lg - 1; h >= 0; --h) {
            const auto& level = bv[h];
            #pragma GCC unroll 4
            for (int j = 0; j < B; ++j) {
                auto& [l, r, k] = q[j];
                u32 left = level.rank1(l), right = level.rank1(r);
                u32 l0 = l - left, r0 = r - right, zeros = r0 - l0;
                u32 l1 = left + level.zeros, r1 = right + level.zeros;
                bool bit = u32(k) >= zeros;
                if constexpr (Branchless) {
                    u32 mask = 0u - u32(bit);
                    l = l0 + ((l1 - l0) & mask);
                    r = r0 + ((r1 - r0) & mask);
                    k -= zeros & mask;
                } else {
                    l = bit ? l1 : l0;
                    r = bit ? r1 : r0;
                    if (bit) k -= zeros;
                }
                ans[j] = ans[j] * 2 + bit;
            }
        }
        for (T& x : ans) x = decode(x);
        return ans;
    }
};
