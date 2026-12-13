#pragma once
#include <cmath>
#include <type_traits>
#include "library/matrix/elimination-utils.hpp"

template<uint32_t> struct LazyMontgomeryModInt;
namespace matrix_internal {
template<class T> struct IsMontgomery : false_type {};
template<uint32_t mod> struct IsMontgomery<LazyMontgomeryModInt<mod>> : true_type {};
}

template<typename T,int H,int W>
struct MatrixArray {
    using Array = array<array<T,W>,H>;
    Array A;
    MatrixArray():A() {
        for(int i = 0;i < H;i++) {
            for(int j = 0;j < W;j++) {
                (*this)[i][j] = T();
            }
        }
    }
    int height() const {return H;}
    int width() const {return W;}
    inline const array<T,W> &operator[](int k) const {return A[k];}
    inline array<T,W> &operator[](int k){return A[k];}
    static MatrixArray I() {
        assert(H == W);
        MatrixArray mat;
        for(int i = 0;i < H;i++) mat[i][i] = 1;
        return (mat);
    }
    MatrixArray &operator+=(const MatrixArray &B) {
        for(int i = 0;i < H;i++) {
            for(int j = 0;j < W;j++) {
                A[i][j] += B[i][j];
            }
        }
        return (*this);
    }
    MatrixArray &operator-=(const MatrixArray &B) {
        for(int i = 0;i < H;i++) {
            for(int j = 0;j < W;j++) {
                A[i][j] -= B[i][j];
            }
        }
        return (*this);
    }
    /// 正方行列専用。LazyMontgomeryModInt では 1 行分の作業領域を使う。
#if defined(__GNUC__) && !defined(__clang__)
    __attribute__((optimize("O3")))
#endif
    MatrixArray operator*(const MatrixArray &B) const {
        assert(H == W);
        MatrixArray C;
        if constexpr (matrix_internal::IsMontgomery<T>::value) {
            constexpr uint32_t mod = T::get_mod();
            // 各内部値は 2*mod 未満。2 項の和は limit 未満で、2*limit < 2^64。
            constexpr uint64_t limit = uint64_t(mod) << 33;
            for (int i = 0; i < H; ++i) {
                array<uint64_t, H> sum{};
                for (int k = 0; k + 1 < H; k += 2) {
                    for (int j = 0; j < H; ++j) {
                        sum[j] += uint64_t(A[i][k].a) * B[k][j].a
                                + uint64_t(A[i][k + 1].a) * B[k + 1][j].a;
                        if (k && sum[j] >= limit) sum[j] -= limit;
                    }
                }
                for (int j = 0; j < H; ++j) {
                    if constexpr (H % 2) {
                        sum[j] += uint64_t(A[i][H - 1].a) * B[H - 1][j].a;
                        if (sum[j] >= limit) sum[j] -= limit;
                    }
                    uint32_t v = T::reduce(sum[j]);
                    C[i][j].a = v >= 2 * mod ? v - 2 * mod : v;
                }
            }
        } else {
            for (int i = 0; i < H; ++i)
                for (int k = 0; k < H; ++k)
                    for (int j = 0; j < H; ++j)
                        C[i][j] += A[i][k] * B[k][j];
        }
        return C;
    }
    MatrixArray &operator*=(const MatrixArray &B) {
        *this = *this * B;
        return (*this);
    }
    MatrixArray &operator^=(long long k) {
        MatrixArray B = MatrixArray::I();
        while(k > 0) {
            if(k & 1) B *= *this;
            k >>= 1LL;
            if(k) *this *= *this;
        }
        A.swap(B.A);
        return (*this);
    }
    MatrixArray operator+(const MatrixArray &B) const{MatrixArray ret(*this); ret += B; return ret;}
    MatrixArray operator-(const MatrixArray &B) const{MatrixArray ret(*this); ret -= B; return ret;}
    MatrixArray operator^(const long long k) const{MatrixArray ret(*this); ret ^= k; return ret;}
    bool operator==(const MatrixArray &B) const {
        for(int i = 0;i < H;i++) {
            for(int j = 0;j < W;j++) {
                if(A[i][j] != B[i][j]) return false;
            }
        }
        return true;
    }
    bool operator!=(const MatrixArray &B) const {
        for(int i = 0;i < H;i++) {
            for(int j = 0;j < W;j++) {
                if(A[i][j] != B[i][j]) return true;
            }
        }
        return false;
    }
    friend ostream &operator<<(ostream &os,const MatrixArray &p) {
        for(int i = 0;i < H;i++) {
            os << "[";
            for(int j = 0;j < W;j++) {
                os << p[i][j] << (j+1 == W ?"]\n":",");
            }
        }
        return(os);
    }
    static int choose_pivot(const MatrixArray &mat, int h, int c, int row_end = H) {
        int pivot = -1;
        for(int i = h; i < row_end; i++) {
            if(mat[i][c] == T(0)) continue;
            if constexpr (is_floating_point<T>::value) {
                if(pivot == -1 || std::abs(mat[i][c]) > std::abs(mat[pivot][c])) pivot = i;
            } else {
                return i;
            }
        }
        return pivot;
    }
    T determinant(int n = -1) {
        if(n == -1) n = H;
        MatrixArray B(*this);
        T ret = 1;
        matrix_internal::EliminationTolerance<T> tolerance(B, n, n);
        for(int i = 0;i < n;i++) {
            int idx = choose_pivot(B, i, i, n);
            if(idx == -1) return 0;
            if(i != idx) {
                ret *= T(-1);
                swap(B[i],B[idx]);
                tolerance.swap_rows(i, idx);
            }
            ret *= B[i][i];
            T inv = T(1) / B[i][i];
            T inv_scale = tolerance.quotient_scale(inv, B[i][i], T(0), i, i);
            for(int j = 0;j < n;j++) {
                tolerance.multiply(B[i][j], i, j, inv, inv_scale);
            }
            for(int j = i+1;j < n;j++) {
                T a = B[j][i];
                T a_scale = tolerance.entry_scale(j, i);
                if(a == 0) continue;
                for(int k = i;k < n;k++) {
                    tolerance.subtract_product(B[j][k], B[i][k], a, a_scale, j, k, i);
                }
            }
        }
        return(ret);
    }
};
