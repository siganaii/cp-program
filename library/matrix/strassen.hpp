#pragma once
#if defined(__x86_64__) && defined(__GNUC__)
#include <immintrin.h>
#endif

namespace matrix_internal {
// LazyMontgomeryModInt の密行列用。各ブロックの値を [-mod/2, mod/2] に保つ。
// 右辺は 8 列、AVX2 では左辺も 4 行を 1 組にし、再帰の末端まで同じ配置を使う。
template<class T>
struct Strassen {
    static constexpr int32_t mod = T::get_mod();
    static constexpr int64_t limit = int64_t(mod) << 32;

    struct View {
        int32_t* data;
        size_t stride;
        int32_t* operator[](size_t i) const { return data + i * stride; }
        View sub(size_t i, size_t j) const { return {(*this)[i] + j, stride}; }
    };

    static int32_t center(int32_t x) {
        if (x > mod / 2) x -= mod;
        if (x < -mod / 2) x += mod;
        return x;
    }

    template<int sign>
#if defined(__GNUC__) && !defined(__clang__)
    __attribute__((optimize("O3")))
#endif
    static void combine(View out, View a, View b, size_t n, size_t m) {
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < m; ++j)
                out[i][j] = center(a[i][j] + sign * b[i][j]);
    }

#if defined(__GNUC__) && !defined(__clang__)
    __attribute__((optimize("O3")))
#endif
    static void leaf(View a, View b, View c, size_t n, size_t p, size_t m) {
        for (size_t j = 0; j < m; j += 8) {
            const int32_t* panel = b[j / 8];
            for (size_t i = 0; i < n; ++i) {
                const int32_t* row = a[i];
                int64_t acc[8] = {};
                // 16 項の絶対値の和は 4*mod^2 < limit。補正直前も 2*limit < 2^63。
                for (size_t k = 0; k < p; k += 16) {
                    // 連続する 8 列の方向にベクトル化する。
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC unroll 1
#if __GNUC__ >= 14
#pragma GCC novector
#endif
#endif
                    for (size_t t = k; t < k + 16; ++t)
                        for (int q = 0; q < 8; ++q)
                            acc[q] += int64_t(row[t]) * panel[t * 8 + q];
                    for (auto& x : acc) x += x < 0 ? limit : -limit;
                }
                for (int q = 0; q < 8; ++q) {
                    uint32_t v = T::reduce(acc[q] + limit);
                    if (v >= 2U * mod) v -= 2U * mod;
                    c[i][j + q] = center(int32_t(v) - mod);
                }
            }
        }
    }

#if defined(__x86_64__) && defined(__GNUC__)
    static constexpr int64_t rem = (1LL << 32) % mod;
    // fold 後の絶対値は bound 以下。8 組分の積と行・列の補正が安全な法に限る。
    static constexpr int64_t bound = (1LL << 31) * rem + (1LL << 32);
    static constexpr bool avx2_safe = bound < limit && 8LL * mod * mod <= INT64_MAX - bound
        && 2 * (((bound + UINT32_MAX) >> 32) * rem + (1LL << 32)) <= bound;

    static bool has_avx2() {
#if defined(__GNUC__) && defined(__AVX2__)
        return true;
#else
        return __builtin_cpu_supports("avx2");
#endif
    }
    __attribute__((target("avx2")))
    static __m256i fold(__m256i x) {
        auto high = _mm256_mul_epi32(_mm256_srli_epi64(x, 32), _mm256_set1_epi64x(rem));
        return _mm256_add_epi64(high, _mm256_and_si256(x, _mm256_set1_epi64x(UINT32_MAX)));
    }
    template<bool paired>
#if !defined(__clang__)
    __attribute__((optimize("O3,no-tree-reassoc")))
#endif
    __attribute__((target("avx2"), noinline))
    static void leaf_avx2(View a, View b, View c, size_t n, size_t p, size_t m) {
        static_assert(avx2_safe);
        int64_t neg_rows[64];
        __m256i cols[8][2];
        if constexpr (paired) {
            assert(n == 64 && p == 64 && m == 64);
            n = p = m = 64;
            // 各行・列で隣接する 2 項の積を合計し、Winograd の内積の補正に使う。
            for (int i = 0; i < 16; ++i) {
                auto x = _mm256_setzero_si256(), y = _mm256_setzero_si256();
                for (int k = 0; k < 32; ++k) {
                    auto l = _mm256_loadu_si256((const __m256i*)(a[i] + 8*k));
                    auto r = _mm256_loadu_si256((const __m256i*)(b[i/2] + 16*k + 8*(i%2)));
                    x = _mm256_add_epi64(x, _mm256_mul_epi32(l, _mm256_srli_epi64(l, 32)));
                    y = _mm256_add_epi64(y, _mm256_mul_epi32(r, _mm256_srli_epi64(r, 32)));
                }
                auto neg = _mm256_sub_epi64(_mm256_setzero_si256(), fold(fold(x)));
                _mm256_storeu_si256((__m256i*)(neg_rows + 4*i), neg);
                cols[i/2][i%2] = fold(fold(y));
            }
        }
        for (size_t j = 0; j < m; j += 8) {
            const auto* panel = b[j/8];
            for (size_t i = 0; i < n; i += 4) {
                const auto* left = a[i/4];
                __m256i acc[4][2]{};
                if constexpr (paired) {
                    for (int u = 0; u < 4; ++u)
                        for (int h = 0; h < 2; ++h)
                            acc[u][h] = _mm256_sub_epi64(_mm256_set1_epi64x(neg_rows[i+u]), cols[j/8][h]);
                }
                for (size_t first = 0; first < p; first += 16) {
#pragma GCC unroll 1
                    for (size_t k = first; k < first+16; k += paired ? 2 : 1) {
                        auto lo = _mm256_loadu_si256((const __m256i*)(panel+8*k));
                        auto hi = paired ? _mm256_loadu_si256((const __m256i*)(panel+8*k+8))
                                         : _mm256_srli_epi64(lo, 32);
                        for (int u = 0; u < 4; ++u) {
                            __m256i l, r;
                            if constexpr (paired) {
                                int64_t t;
                                __builtin_memcpy(&t, left + 4*k + 2*u, 8);
                                auto x = _mm256_set1_epi64x(t);
                                auto v = _mm256_add_epi32(x, lo), w = _mm256_add_epi32(x, hi);
                                l = _mm256_mul_epi32(v, _mm256_srli_epi64(v, 32));
                                r = _mm256_mul_epi32(w, _mm256_srli_epi64(w, 32));
                            } else {
                                auto x = _mm256_set1_epi32(left[4*k + u]);
                                l = _mm256_mul_epi32(x, lo);
                                r = _mm256_mul_epi32(x, hi);
                            }
                            acc[u][0] = _mm256_add_epi64(acc[u][0], l);
                            acc[u][1] = _mm256_add_epi64(acc[u][1], r);
                        }
                    }
                    for (auto& row : acc) for (auto& x : row) x = fold(x);
                }
                // fold 後の x は -floor(mod/2)*2^32 以上、ceil(mod/2)*2^32 未満。
                // 符号付きの上位 32 bit を使えば、Montgomery 還元後の補正は 1 回で済む。
                auto prime = _mm256_set1_epi32(mod);
                auto half = _mm256_set1_epi32(mod / 2);
                auto inv = _mm256_set1_epi32(int32_t(-T::r));
                for (int u = 0; u < 4; ++u) {
                    for (auto& x : acc[u]) {
                        auto q = _mm256_mul_epu32(x, inv);
                        x = _mm256_add_epi64(x, _mm256_mul_epu32(q, prime));
                    }
                    auto v = _mm256_blend_epi32(_mm256_srli_epi64(acc[u][0], 32), acc[u][1], 0xaa);
                    v = _mm256_sub_epi32(v, _mm256_and_si256(_mm256_cmpgt_epi32(v, half), prime));
                    _mm256_storeu_si256((__m256i*)(c[i+u] + j), v);
                }
            }
        }
    }
#endif

    static void multiply(View a, View b, View c, size_t n, size_t p, size_t m,
                         int32_t* work, int depth, size_t row_unit, decltype(&leaf) kernel) {
        if (!depth) return kernel(a, b, c, n, p, m);
        n /= 2; p /= 2; m /= 2;
        size_t ah = n / row_unit, aw = p * row_unit;
        View a12 = a.sub(0, aw), a21 = a.sub(ah, 0), a22 = a.sub(ah, aw);
        View b12 = b.sub(m / 8, 0), b21 = b.sub(0, p * 8), b22 = b.sub(m / 8, p * 8);
        View c12 = c.sub(0, m), c21 = c.sub(n, 0), c22 = c.sub(n, m);
        View x{work, aw}, y{work + n * p, p * 8}, z{work + n * p + p * m, m};
        auto mul = [&](View lhs, View rhs, View dst) {
            multiply(lhs, rhs, dst, n, p, m, z.data + n * m, depth - 1, row_unit, kernel);
        };
        // Strassen-Winograd 法。a, b, c は左上ブロックも兼ねる。
        mul(a, b, c22);                         // P1
        mul(a12, b21, c);                       // P2
        combine<1>(c, c, c22, n, m);
        combine<1>(x, a21, a22, ah, aw);
        combine<-1>(y, b12, b, m / 8, p * 8);
        mul(x, y, c12);                         // P5
        combine<-1>(x, x, a, ah, aw);
        combine<-1>(y, b22, y, m / 8, p * 8);
        mul(x, y, c21);                         // P6
        combine<1>(c21, c21, c22, n, m);        // U2 = P1 + P6

        combine<-1>(x, a12, x, ah, aw);
        mul(x, b22, z);                         // P3
        combine<1>(c22, c21, c12, n, m);        // U4 = U2 + P5
        combine<1>(c12, c22, z, n, m);
        combine<-1>(y, y, b21, m / 8, p * 8);
        mul(a22, y, z);                         // P4
        combine<-1>(c21, c21, z, n, m);
        combine<-1>(x, a, a21, ah, aw);
        combine<-1>(y, b22, b12, m / 8, p * 8);
        mul(x, y, z);                           // P7
        combine<1>(c21, c21, z, n, m);
        combine<1>(c22, c22, z, n, m);
    }

    static void run(const vector<vector<T>>& a, const vector<vector<T>>& b,
                    vector<vector<T>>& c, int depth) {
        auto pad = [](size_t x, size_t unit) { return (x + unit - 1) / unit * unit; };
        auto kernel = &leaf;
        bool paired = false;
        size_t n = a.size(), p = b.size(), m = b[0].size();
        size_t row_unit = 1;
#if defined(__x86_64__) && defined(__GNUC__)
        if constexpr (avx2_safe) {
            if (has_avx2()) {
                // 4 行ずつ計算する。64×64 の正方ブロックでは Winograd の内積を使う。
                row_unit = 4;
                if (n == p && p == m && n == (128U << depth)) ++depth;
                size_t block = 64U << depth;
                paired = pad(n, 4U << depth) == block && pad(p, 16U << depth) == block
                    && pad(m, 8U << depth) == block;
                kernel = paired ? leaf_avx2<true> : leaf_avx2<false>;
            }
        }
#endif
        n = pad(n, row_unit << depth);
        p = pad(p, 16U << depth);
        m = pad(m, 8U << depth);
        // 各段の一時領域は前段の 1/4。7 個の積で同じ領域を使い回す。
        size_t total = n * p + p * m + n * m;
        vector<int32_t> buf(total + total / 3);
        View x{buf.data(), p * row_unit}, y{x.data + n * p, p * 8}, z{y.data + p * m, m};
        for (size_t i = 0; i < a.size(); i += row_unit) {
            size_t len = min(row_unit, a.size() - i);
            auto* dst = x[i / row_unit];
            for (size_t u = 0; u < len; ++u) {
                const auto& row = a[i + u];
                for (size_t k = 0; k < b.size(); ++k) {
                    size_t idx = paired ? k / 2 * 8 + 2 * u + k % 2 : k * row_unit + u;
                    dst[idx] = center(int32_t(row[k].a) - mod);
                }
            }
        }
        for (size_t j = 0; j < b[0].size(); j += 8) {
            size_t len = min(size_t(8), b[0].size() - j);
            for (size_t k = 0; k < b.size(); ++k)
                for (size_t q = 0; q < len; ++q) {
                    // 隣り合う 2 行を逆順に詰め、偶数列・奇数列を別々に連続配置する。
                    size_t idx = paired ? k / 2 * 16 + (q % 2) * 8 + q / 2 * 2 + 1 - k % 2 : k * 8 + q;
                    y[j / 8][idx] = center(int32_t(b[k][j + q].a) - mod);
                }
        }
        multiply(x, y, z, n, p, m, z.data + n * m, depth, row_unit, kernel);
        for (size_t i = 0; i < c.size(); ++i)
            for (size_t j = 0; j < c[i].size(); ++j)
                c[i][j].a = z[i][j] + mod;
    }
};
}
