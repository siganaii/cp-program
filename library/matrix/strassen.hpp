#pragma once

namespace matrix_internal {
// LazyMontgomeryModInt の密行列用。各ブロックの値を [-mod/2, mod/2] に保つ。
// 右辺は 8 列を 1 組として並べ、再帰の末端まで同じ配置を使う。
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

    static void multiply(View a, View b, View c, size_t n, size_t p, size_t m,
                         int32_t* work, int depth) {
        if (!depth) return leaf(a, b, c, n, p, m);
        n /= 2; p /= 2; m /= 2;
        View a12 = a.sub(0, p), a21 = a.sub(n, 0), a22 = a.sub(n, p);
        View b12 = b.sub(m / 8, 0), b21 = b.sub(0, p * 8), b22 = b.sub(m / 8, p * 8);
        View c12 = c.sub(0, m), c21 = c.sub(n, 0), c22 = c.sub(n, m);
        View x{work, p}, y{work + n * p, p * 8}, z{work + n * p + p * m, m};
        auto mul = [&](View lhs, View rhs, View dst) {
            multiply(lhs, rhs, dst, n, p, m, z.data + n * m, depth - 1);
        };
        // a, b, c は各行列の左上ブロックも兼ねる。
        combine<1>(x, a, a22, n, p);
        combine<1>(y, b, b22, m / 8, p * 8);
        mul(x, y, c);
        combine<1>(x, a21, a22, n, p);
        mul(x, b, c21);
        combine<-1>(c22, c, c21, n, m);
        combine<-1>(y, b12, b22, m / 8, p * 8);
        mul(a, y, c12);
        combine<1>(c22, c22, c12, n, m);

        combine<-1>(y, b21, b, m / 8, p * 8);
        mul(a22, y, z);
        combine<1>(c, c, z, n, m);
        combine<1>(c21, c21, z, n, m);
        combine<1>(x, a, a12, n, p);
        mul(x, b22, z);
        combine<-1>(c, c, z, n, m);
        combine<1>(c12, c12, z, n, m);
        combine<-1>(x, a21, a, n, p);
        combine<1>(y, b, b12, m / 8, p * 8);
        mul(x, y, z);
        combine<1>(c22, c22, z, n, m);
        combine<-1>(x, a12, a22, n, p);
        combine<1>(y, b21, b22, m / 8, p * 8);
        mul(x, y, z);
        combine<1>(c, c, z, n, m);
    }

    static void run(const vector<vector<T>>& a, const vector<vector<T>>& b,
                    vector<vector<T>>& c, int depth) {
        auto pad = [](size_t x, size_t unit) { return (x + unit - 1) / unit * unit; };
        size_t n = pad(a.size(), 1U << depth), p = pad(b.size(), 16U << depth);
        size_t m = pad(b[0].size(), 8U << depth);
        // 各段の一時領域は前段の 1/4。7 個の積で同じ領域を使い回す。
        size_t total = n * p + p * m + n * m;
        vector<int32_t> buf(total + total / 3);
        View x{buf.data(), p}, y{x.data + n * p, p * 8}, z{y.data + p * m, m};
        for (size_t i = 0; i < a.size(); ++i)
            for (size_t k = 0; k < b.size(); ++k)
                x[i][k] = center(int32_t(a[i][k].a) - mod);
        for (size_t j = 0; j < b[0].size(); j += 8) {
            size_t len = min(size_t(8), b[0].size() - j);
            for (size_t k = 0; k < b.size(); ++k)
                for (size_t q = 0; q < len; ++q)
                    y[j / 8][k * 8 + q] = center(int32_t(b[k][j + q].a) - mod);
        }
        multiply(x, y, z, n, p, m, z.data + n * m, depth);
        for (size_t i = 0; i < c.size(); ++i)
            for (size_t j = 0; j < c[i].size(); ++j)
                c[i][j].a = z[i][j] + mod;
    }
};
}
