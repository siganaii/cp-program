#pragma once
#include "library/matrix/matrix.hpp"
#include "library/matrix/strassen.hpp"

template<uint32_t> struct LazyMontgomeryModInt;

namespace matrix_internal {
// 左辺の非零要素が 1/4 未満なら、零を飛ばす通常の積を使う。
template<class T>
bool dense_enough(const vector<vector<T>>& a) {
    size_t threshold = (a.size() * a[0].size() + 3) / 4, count = 0;
    for (const auto& row : a) {
        for (const auto& x : row) count += x != T();
        if (count >= threshold) return true;
    }
    return false;
}

// 右辺の 8 列ずつを連続配置する。追加領域は内側の次元に比例する。
template<class T>
#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("O3")))
#endif
void montgomery_product(const vector<vector<T>>& a, const vector<vector<T>>& b,
                        vector<vector<T>>& c) {
    constexpr int width = 8;
    constexpr uint32_t mod = T::get_mod();
    constexpr uint64_t limit = uint64_t(mod) << 33;
    const size_t p = b.size(), m = b[0].size();
    vector<uint32_t> panel(p * width);
    for (size_t j = 0; j < m; j += width) {
        size_t len = min(size_t(width), m - j);
        for (size_t k = 0; k < p; ++k) {
            for (size_t q = 0; q < len; ++q) {
                uint32_t v = b[k][j + q].a;
                panel[k * width + q] = v >= mod ? v - mod : v;
            }
        }
        for (size_t i = 0; i < a.size(); ++i) {
            const T* row = a[i].data();
            uint64_t sum[width] = {};
            size_t k = 0;
            // 左は 2*mod 未満、右は mod 未満。4 項の和は limit 未満で、2*limit < 2^64。
            for (; k + 4 <= p; k += 4) {
                for (int t = 0; t < 4; ++t) {
                    uint64_t x = row[k + t].a;
                    for (int q = 0; q < width; ++q) sum[q] += x * panel[(k + t) * width + q];
                }
                for (auto& s : sum) if (s >= limit) s -= limit;
            }
            for (; k < p; ++k) {
                uint64_t x = row[k].a;
                for (int q = 0; q < width; ++q) sum[q] += x * panel[k * width + q];
            }
            for (size_t q = 0; q < len; ++q) {
                uint64_t s = sum[q];
                uint32_t v = T::reduce(s >= limit ? s - limit : s);
                c[i][j + q].a = v >= 2 * mod ? v - 2 * mod : v;
            }
        }
    }
}

// LazyMontgomeryModInt の密行列用。小さい行列や疎な行列は通常の積に任せる。
// 大きな密行列で Strassen 法を使う場合、入力と出力の総要素数に比例する作業領域を使う。
template<uint32_t mod>
struct FastProduct<Matrix<LazyMontgomeryModInt<mod>>> {
    using T = LazyMontgomeryModInt<mod>;
    static bool run(const Matrix<T>& a, const Matrix<T>& b, Matrix<T>& c) {
        int n = a.H(), p = a.W(), m = b.W(), side = min({n, p, m});
        if (side < 8 || !dense_enough(a.A)) return false;
        if (side >= 256 && side >= max({n, p, m}) / 4) {
            int depth = side >= 1024 ? 3 : side >= 512 ? 2 : 1;
            Strassen<T>::run(a.A, b.A, c.A, depth);
        } else {
            montgomery_product(a.A, b.A, c.A);
        }
        return true;
    }
};
}
