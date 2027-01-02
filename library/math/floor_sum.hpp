#pragma once

namespace floor_sum_detail {
template <class T, class Wide, class I>
T calc(I n, I m, I a, I b) {
    T ans(0);
    auto div_floor = [&](I &x) {
        I q = x / m;
        x %= m;
        if (x < 0) {
            x += m;
            --q;
        }
        return T(q);
    };
    while (n > 0) {
        if (a < 0 || a >= m) {
            // 2 の逆元を使わず、積を取る前に偶数の方を半分にする。
            T sum = n % 2 ? T(n) * T(n / 2) : T(n / 2) * T(n - 1);
            ans += sum * div_floor(a);
        }
        if (b < 0 || b >= m) ans += T(n) * div_floor(b);

        Wide y = Wide(a) * n + b;
        if (y < Wide(m)) break;
        n = y / m;
        b = y % m;
        swap(m, a);
    }
    return ans;
}
}

// 0 <= n < 2^32, 1 <= m < 2^32。床和を 2^64 で割った余りを返す。
unsigned long long floor_sum_unsigned(unsigned long long n, unsigned long long m,
                                      unsigned long long a, unsigned long long b) {
    return floor_sum_detail::calc<unsigned long long, unsigned long long>(n, m, a, b);
}

// Σ_{0 <= i < n} floor((a*i + b) / m)。a, b は負でもよい。計算量 O(log(m + 1))。
// 0 <= n < 2^32, 1 <= m < 2^32。範囲外の答えは下位 64 bit を符号付きで返す。
long long floor_sum(long long n, long long m, long long a, long long b) {
    assert(0 <= n && n < (1LL << 32));
    assert(1 <= m && m < (1LL << 32));
    return floor_sum_detail::calc<unsigned long long, unsigned long long>(n, m, a, b);
}

// floor_sum<mint>(n, m, a, b) は同じ床和を mint で返す。0 <= n, 1 <= m。
// 入力はすべて long long。mint は long long からの構築と加算・乗算に対応すること。
template <class mint>
mint floor_sum(long long n, long long m, long long a, long long b) {
    assert(0 <= n && 1 <= m);
    return floor_sum_detail::calc<mint, __int128_t>(n, m, a, b);
}

//count x : (ax + b mod m) < yr, 0 <= x < xr
long long mod_affine_range_counting(long long a,long long b,long long m,long long xr,long long yr) {
    assert(0 <= yr && yr <= m);
    assert(1 <= m && m < (1LL << 32));
    // 剰余だけに依存するため、加算や床和の計算前に係数を正規化する。
    a %= m;
    if(a < 0) a += m;
    b %= m;
    if(b < 0) b += m;
    return floor_sum(xr, m, a, b + m) - floor_sum(xr, m, a, b + m - yr);
}
