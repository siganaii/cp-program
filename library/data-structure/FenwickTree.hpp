#pragma once

/// 0-indexed。構築 O(n)、更新・区間和・累積和の二分探索 O(log n)。
/// T{} は加法の単位元。符号付き整数では累積和・区間和が T に収まること。
template<class T>
struct FenwickTree {
    int N = 2;
    T total{};
    vector<T> data;

    FenwickTree() = default;
    FenwickTree(int size) { init(size); }
    FenwickTree(const vector<T>& v) {
        if constexpr (wide) {
            init(v.size());
            copy_n(v.begin(), N - 2, data.begin());
            // 各グループを左端からの累積和（自身を含まない）に変換し、合計を上の段へ渡す。
            for (int h = 0; h < levels; ++h) {
                for (unsigned i = offset[h]; i < offset[h + 1]; i += B) {
                    T s{};
                    for (unsigned j = 0; j < B; ++j) {
                        T x = data[i + j];
                        data[i + j] = s;
                        s += x;
                    }
                    if (h + 1 < levels) data[offset[h + 1] + (i - offset[h]) / B] = s;
                    else total = s;
                }
            }
        } else {
            N = v.size() + 2;
            data.reserve(N + 1);
            data.emplace_back(0);
            for (const auto& x : v) {
                total += x;
                data.emplace_back(x);
            }
            data.emplace_back(0);
            data.emplace_back(0);
            for (unsigned i = 1; i < unsigned(N); ++i) {
                unsigned j = i + (i & -i);
                if (j < unsigned(N)) data[j] += data[i];
            }
        }
    }

    void init(int size) {
        N = size + 2;
        total = T{};
        if constexpr (wide) {
            levels = 0;
            for (unsigned n = N - 1; n; n /= B) {
                offset[levels + 1] = offset[levels] + (n / B + 1) * B;
                ++levels;
            }
            data.assign(offset[levels], T{});
        } else data.assign(N + 1, T{});
    }

    /// [0,k] の和。k < 0 のときは 0。
    T prod(int k) const {
        if (k < 0) return T{};
        T ans{};
        if constexpr (wide) {
            unsigned p = k + 1;
            for (int h = 0; h < levels; ++h, p /= B) ans += data[offset[h] + p];
        } else {
            for (++k; k; k &= k - 1) ans += data[k];
        }
        return ans;
    }

    /// [l,r) の和。0 <= l <= r <= n。
    T prod(int l, int r) const {
        if constexpr (wide) {
            T a{}, b{};
            for (int h = 0; h < levels; ++h, l /= B, r /= B) {
                a += data[offset[h] + l];
                b += data[offset[h] + r];
            }
            return b - a;
        } else return prod(r - 1) - prod(l - 1);
    }

    /// k 番目の値。0 <= k < n。
    T get(int k) const { return prod(k, k + 1); }
    T all_prod() const { return total; }

    /// k 番目に x を加算する。0 <= k < n。
    void add(int k, T x) {
        total += x;
        if constexpr (wide) {
            using U = make_unsigned_t<T>;
            typedef U Pack __attribute__((vector_size(32)));
            struct alignas(64) Masks {
                U values[B][B]{};
                constexpr Masks() {
                    for (unsigned i = 0; i < B; ++i)
                        for (unsigned j = i + 1; j < B; ++j) values[i][j] = ~U{};
                }
            };
            static constexpr Masks masks{};
            unsigned p = k;
            for (int h = 0; h < levels; ++h, p /= B) {
                T* row = data.data() + offset[h] + (p / B) * B;
                const U* mask = masks.values[p % B];
                for (unsigned j = 0; j < B; j += B / 2) {
                    Pack a, m;
                    __builtin_memcpy(&a, row + j, sizeof(a));
                    __builtin_memcpy(&m, mask + j, sizeof(m));
                    a += m & U(x);
                    __builtin_memcpy(row + j, &a, sizeof(a));
                }
            }
        } else {
            for (unsigned p = k + 1; p < unsigned(N); p += p & -p) data[p] += x;
        }
    }

    /// 全要素が非負のとき、prod(i) >= w となる最小の i。存在しなければ n。
    int lower_bound(T w) const { return bound(w, [](const T& a, const T& b) { return a < b; }); }
    /// 全要素が非負のとき、prod(i) > w となる最小の i。存在しなければ n。
    int upper_bound(T w) const { return bound(w, [](const T& a, const T& b) { return a <= b; }); }

private:
    static constexpr bool wide = is_integral_v<T> && (sizeof(T) == 4 || sizeof(T) == 8);
    static constexpr unsigned B = sizeof(T) == 8 ? 8 : 16;
    unsigned offset[wide ? 12 : 1]{};
    int levels = 0;

    template<class Cmp>
    int bound(T w, Cmp skip) const {
        if (!skip(T{}, w)) return 0;
        if (skip(total, w)) return N - 2;
        unsigned i = 0;
        if constexpr (wide) {
            for (int h = levels - 1; h >= 0; --h) {
                i *= B;
                const T* row = data.data() + offset[h] + i;
                unsigned j = 0;
                for (unsigned s = B / 2; s; s /= 2)
                    if (skip(row[j + s], w)) j += s;
                w -= row[j];
                i += j;
            }
        } else {
            for (unsigned k = 1u << (31 - __builtin_clz(N)); k; k >>= 1) {
                if (i + k < unsigned(N) && skip(data[i + k], w)) {
                    w -= data[i + k];
                    i += k;
                }
            }
        }
        return min(int(i), N - 2);
    }
};
