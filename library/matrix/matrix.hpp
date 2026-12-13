#pragma once
#include <cmath>
#include <type_traits>
#include "library/matrix/elimination-utils.hpp"

namespace matrix_internal {
template<class M> struct FastProduct {
    static bool run(const M&, const M&, M&) { return false; }
};
}

template <class T>
struct Matrix {
    vector<vector<T>> A;
    // 行が0本の場合の列数を保持する。
    int empty_width = 0;
    Matrix() = default;
    Matrix(int n, int m) : A(n, vector<T>(m, T())), empty_width(m) {}
    Matrix(int n) : Matrix(n, n) {};
    int H() const { return A.size(); }
    int W() const { return A.empty() ? empty_width : A[0].size(); }
    int size() const { return A.size(); }
    inline const vector<T> &operator[](int k) const { return A[k]; }
    inline vector<T> &operator[](int k) { return A[k]; }
    static Matrix I(int n) {
        Matrix mat(n);
        for (int i = 0; i < n; i++) mat[i][i] = 1;
        return (mat);
    }
    Matrix &operator+=(const Matrix &B) {
        int n = H(), m = W();
        assert(n == B.H() && m == B.W());
        for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) (*this)[i][j] += B[i][j];
        return (*this);
    }
    Matrix &operator-=(const Matrix &B) {
        int n = H(), m = W();
        assert(n == B.H() && m == B.W());
        for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) (*this)[i][j] -= B[i][j];
        return (*this);
    }
    /// W() == B.H() が必要。0 行・0 列の行列にも対応する。
    /// LazyMontgomeryModInt の密行列では内側の次元に比例する作業領域を使う。
    Matrix operator*(const Matrix &B) const {
        int n = H(), m = B.W(), p = W();
        assert(p == B.H());
        Matrix C(n, m);
        if (matrix_internal::FastProduct<Matrix>::run(*this, B, C)) return C;
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < p; k++) {
                if((*this)[i][k] == 0) continue;
                for (int j = 0; j < m; j++) C[i][j] += (*this)[i][k] * B[k][j];
            }
        }
        return C;
    }
    Matrix &operator*=(const Matrix &B) {
        *this = *this * B;
        return (*this);
    }
    Matrix &operator^=(long long k) {
        assert(H() == W());
        Matrix B = Matrix::I(H());
        while (k > 0) {
            if (k & 1) B *= *this;
            k >>= 1LL;
            if(k) *this *= *this;
        }
        empty_width = B.W();
        A.swap(B.A);
        return (*this);
    }
    Matrix operator+(const Matrix &B) const { Matrix ret(*this); ret += B; return ret; }
    Matrix operator-(const Matrix &B) const { Matrix ret(*this); ret -= B; return ret; }
    Matrix operator^(const long long k) const { Matrix ret(*this); ret ^= k; return ret; }
    bool operator==(const Matrix &B) const {
        if (H() != B.H() || W() != B.W()) return false;
        for (int i = 0; i < H(); i++) for (int j = 0; j < W(); j++) {
            if (A[i][j] != B[i][j]) return false;
        }
        return true;
    }
    bool operator!=(const Matrix &B) const {
        return !(*this == B);
    }
    friend ostream &operator<<(ostream &os, const Matrix &p) {
        int n = p.H(), m = p.W();
        for (int i = 0; i < n; i++) {
            os << (i ? "   " : "") << "[";
            for (int j = 0; j < m; j++) {
                os << p[i][j] << (j + 1 == m ? "]\n" : ",");
            }
        }
        return (os);
    }
    template <typename T2, typename enable_if<is_floating_point<T2>::value>::type * = nullptr>
    static int choose_pivot(const Matrix<T2> &mtr, int h, int c) noexcept {
        int piv = -1;
        for (int j = h; j < mtr.H(); j++) {
            if (mtr[j][c] != T2(0) && (piv < 0 || std::abs(mtr[j][c]) > std::abs(mtr[piv][c])))
                piv = j;
        }
        return piv;
    }
    template <typename T2, typename enable_if<!is_floating_point<T2>::value>::type * = nullptr>
    static int choose_pivot(const Matrix<T2> &mtr, int h, int c) noexcept {
        for (int j = h; j < mtr.H(); j++) {
            if (mtr[j][c] != T2()) return j;
        }
        return -1;
    }
    T determinant() const {
        assert(H() == W());
        Matrix B(*this);
        int n = H();
        T ret = T(1);
        matrix_internal::EliminationTolerance<T> tolerance(B, n, n);
        for (int i = 0; i < n; i++) {
            int idx = choose_pivot(B, i, i);
            if (idx == -1) return T(0);
            if (i != idx) {
                ret *= T(-1);
                swap(B[i], B[idx]);
                tolerance.swap_rows(i, idx);
            }
            ret *= B[i][i];
            T inv = T(1) / B[i][i];
            T inv_scale = tolerance.quotient_scale(inv, B[i][i], T(0), i, i);
            for (int j = i; j < n; j++) {
                tolerance.multiply(B[i][j], i, j, inv, inv_scale);
            }
            for (int j = i + 1; j < n; j++) {
                T a = B[j][i];
                T a_scale = tolerance.entry_scale(j, i);
                if (a == T(0)) continue;
                for (int k = i; k < n; k++) {
                    tolerance.subtract_product(B[j][k], B[i][k], a, a_scale, j, k, i);
                }
            }
        }
        return ret;
    }
};

template<uint32_t> struct LazyMontgomeryModInt;
namespace matrix_internal {
// matrix-fast.hpp を読み込んだ場合のみ、大きな密行列で Strassen 法を使う。
template<class M> struct LargeProduct {
    static bool run(const M&, const M&, M&) { return false; }
};

template<uint32_t mod>
struct FastProduct<Matrix<LazyMontgomeryModInt<mod>>> {
    using T = LazyMontgomeryModInt<mod>;
    using M = Matrix<T>;
#if defined(__GNUC__) && !defined(__clang__)
    __attribute__((optimize("O3")))
#endif
    static bool run(const M& a, const M& b, M& c) {
        size_t n = a.H(), p = a.W(), m = b.W();
        if (min({n, p, m}) < 8) return false;
        // 左辺の非零要素が 1/4 未満なら零を飛ばす通常の積を使う。
        size_t need = (n * p + 3) / 4, count = 0;
        for (const auto& row : a.A) {
            for (const auto& x : row) count += x != T();
            if (count >= need) break;
        }
        if (count < need) return false;
        if (LargeProduct<M>::run(a, b, c)) return true;

        constexpr uint64_t limit = uint64_t(mod) << 33;
        vector<uint32_t> panel(p * 8);
        for (size_t j = 0; j < m; j += 8) {
            size_t len = min(size_t(8), m - j);
            for (size_t k = 0; k < p; ++k)
                for (size_t q = 0; q < len; ++q) {
                    uint32_t v = b[k][j + q].a;
                    panel[8 * k + q] = v >= mod ? v - mod : v;
                }
            for (size_t i = 0; i < n; ++i) {
                const T* row = a[i].data();
                uint64_t sum[8] = {};
                // 左は 2*mod 未満、右は mod 未満。4 項の和は limit 未満で、2*limit < 2^64。
                size_t k = 0;
                for (; k + 4 <= p; k += 4) {
                    for (size_t t = k; t < k + 4; ++t)
                        for (size_t q = 0; q < 8; ++q)
                            sum[q] += uint64_t(row[t].a) * panel[8 * t + q];
                    for (auto& x : sum) if (x >= limit) x -= limit;
                }
                // GCC 15 の AVX2 自動ベクトル化で列順が崩れるため、端数は最後に列ごとに足す。
                for (size_t q = 0; q < len; ++q) {
                    uint64_t x = sum[q];
                    for (size_t t = k; t < p; ++t)
                        x += uint64_t(row[t].a) * panel[8 * t + q];
                    uint32_t v = T::reduce(x >= limit ? x - limit : x);
                    c[i][j + q].a = v >= 2 * mod ? v - 2 * mod : v;
                }
            }
        }
        return true;
    }
};
}
