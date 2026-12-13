#pragma once
#include "library/modint/LazyMontgomeryModint.hpp"
#include "library/ntt/ntt.hpp"
namespace ArbitraryNTT {
using i64 = int64_t;
using u128 = __uint128_t;
constexpr int32_t m0 = 167772161;
constexpr int32_t m1 = 469762049;
constexpr int32_t m2 = 754974721;
using mint0 = LazyMontgomeryModInt<m0>;
using mint1 = LazyMontgomeryModInt<m1>;
using mint2 = LazyMontgomeryModInt<m2>;
constexpr int r01 = mint1(m0).inverse().get();
constexpr int r02 = mint2(m0).inverse().get();
constexpr int r12 = mint2(m1).inverse().get();
constexpr int r02r12 = i64(r02) * r12 % m2;
constexpr i64 w1 = m0;
constexpr i64 w2 = i64(m0) * m1;

template <typename T, typename submint>
vector<submint> mul(const vector<T> &a, const vector<T> &b) {
    static NTT<submint> ntt;
    auto convert = [](T x) {
        if constexpr (sizeof(T) <= 4) return submint(x);
        else return submint(i64(x % submint::get_mod()));
    };
    return ntt.multiply_converted(a, b, convert);
}

// 3つの剰余から復元した係数を lo + hi * w2 として {lo, hi} を返す。
inline pair<i64, i64> crt_parts(mint0 d0, mint1 d1, mint2 d2) {
    i64 a = d0.get(), n1 = d1.get(), n2 = d2.get();
    i64 b = (n1 + m1 - a) * r01 % m1;
    i64 c = ((n2 + m2 - a) * r02r12 + (m2 - b) * r12) % m2;
    return {a + b * w1, c};
}

struct CRT {
    vector<mint0> d0;
    vector<mint1> d1;
    vector<mint2> d2;
    template <class T>
    CRT(const vector<T>& a, const vector<T>& b)
        : d0(mul<T, mint0>(a, b)), d1(mul<T, mint1>(a, b)), d2(mul<T, mint2>(a, b)) {}
    auto operator[](size_t i) const { return crt_parts(d0[i], d1[i], d2[i]); }
};

namespace detail {
// a, b の各要素は [0, mod) に正規化済みとする。
inline vector<int> multiply_normalized(vector<int> a, vector<int> b, int mod) {
    if (a.empty() || b.empty()) return {};
    int n = a.size(), m = b.size(), len = n + m - 1;
    if (min(n, m) <= 40) {
        vector<int> ret(len);
        for (int k = 0; k < len; ++k) {
            u128 sum = 0;
            for (int i = max(0, k - m + 1); i < min(n, k + 1); ++i)
                sum += i64(a[i]) * b[k-i];
            ret[k] = sum % mod;
        }
        return ret;
    }
    auto bounds = [](const vector<int>& v) {
        int lo = v[0], hi = lo;
        for (int x : v) lo = min(lo, x), hi = max(hi, x);
        return pair<int, int>{lo, hi - lo};
    };
    auto [ca, da] = bounds(a);
    auto [cb, db] = bounds(b);
    u128 bound = u128(min(n, m)) * da * db;
    if (bound >= i64(m1) * m2) {
        CRT product(a, b);
        vector<int> ret(len);
        const i64 weight = w2 % mod;
        for (int i = 0; i < len; ++i) {
            auto [lo, hi] = product[i];
            ret[i] = (lo + hi * weight) % mod;
        }
        return ret;
    }

    for (int& x : a) x -= ca;
    for (int& x : b) x -= cb;
    vector<int> ret(len);
    if (bound) {
        auto d2 = mul<int, mint2>(a, b);
        if (bound < m2) {
            for (int i = 0; i < len; ++i) ret[i] = d2[i].get() % mod;
        } else {
            auto d1 = mul<int, mint1>(a, b);
            for (int i = 0; i < len; ++i) {
                i64 x = d1[i].get(), y = d2[i].get();
                i64 z = (y + m2 - x) * r12 % m2;
                ret[i] = (x + z * m1) % mod;
            }
        }
    }
    if (ca || cb) {
        i64 sa = 0, sb = 0;
        for (int i = 0; i < len; ++i) {
            if (i < n) sa += a[i];
            if (i < m) sb += b[i] + cb;
            if (i >= m) sa -= a[i-m];
            if (i >= n) sb -= b[i-n] + cb;
            ret[i] = (ret[i] + sa % mod * cb + sb % mod * ca) % mod;
        }
    }
    return ret;
}
}

// mod > 0。負の入力にも対応し、畳み込みの各係数を [0, mod) で返す。
template <typename T>
vector<int> multiply(const vector<T>& s, const vector<T>& t, int mod) {
    if (s.empty() || t.empty()) return {};
    auto normalize = [mod](const vector<T>& v) {
        vector<int> r(v.size());
        for (size_t i = 0; i < v.size(); ++i) {
            r[i] = v[i] % mod;
            if (r[i] < 0) r[i] += mod;
        }
        return r;
    };
    return detail::multiply_normalized(normalize(s), normalize(t), mod);
}

template <typename mint>
vector<mint> multiply(const vector<mint> &a, const vector<mint> &b) {
    if (a.empty() || b.empty()) return {};
    int small = min(a.size(), b.size());
    if (small <= 40 || (small < 128 && max(a.size(), b.size()) < 16u * small)) {
        vector<mint> ret(a.size() + b.size() - 1);
        for (int i = 0; i < (int)a.size(); ++i)
            for (int j = 0; j < (int)b.size(); ++j) ret[i + j] += a[i] * b[j];
        return ret;
    }
    auto values = [](const vector<mint>& v) {
        vector<int> r(v.size());
        for (size_t i = 0; i < v.size(); ++i) r[i] = v[i].get();
        return r;
    };
    vector<int> u = detail::multiply_normalized(values(a), values(b), mint::get_mod());
    return vector<mint>(u.begin(), u.end());
}

// 入力は非負整数で、各出力係数が u128 に収まること。
// 両入力の長さが128以上なら、NTT の変換長は 2^24 以下、
// 各出力係数は m0*m1*m2 = 59501818244292734739283969 未満とする。
template <typename T>
vector<u128> multiply_u128(const vector<T> &s, const vector<T> &t) {
    if (s.empty() || t.empty()) return {};
    if (min<int>(s.size(), t.size()) < 128) {
        vector<u128> ret(s.size() + t.size() - 1);
        for (int i = 0; i < (int)s.size(); ++i)
            for (int j = 0; j < (int)t.size(); ++j) ret[i + j] += u128(s[i]) * u128(t[j]);
        return ret;
    }
    CRT product(s, t);
    vector<u128> ret(s.size() + t.size() - 1);
    for (size_t i = 0; i < ret.size(); ++i) {
        auto [lo, hi] = product[i];
        ret[i] = lo + u128(hi) * w2;
    }
    return ret;
}
}
