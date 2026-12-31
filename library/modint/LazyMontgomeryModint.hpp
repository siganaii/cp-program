#pragma once

template <uint32_t mod>
struct LazyMontgomeryModInt {
    using mint = LazyMontgomeryModInt;
    using i32 = int32_t;
    using u32 = uint32_t;
    using u64 = uint64_t;
    static constexpr u32 get_r() {
        u32 ret = mod;
        for (i32 i = 0; i < 4; ++i) ret *= 2 - mod * ret;
        return ret;
    }
    static constexpr u32 r = get_r();
    static constexpr u32 n2 = -u64(mod) % mod;
    static_assert(r * mod == 1);
    static_assert(mod < (1U << 30));
    static_assert((mod & 1) == 1);
    u32 a;
    constexpr LazyMontgomeryModInt() : a(0) {}
    template <class T> requires (is_integral_v<T> && sizeof(T) <= 4)
    constexpr LazyMontgomeryModInt(T b) {
        if constexpr (is_unsigned_v<T>) {
            a = (u64(b) << 32) % mod;
        } else {
            // n2 < mod なので、負数を含め reduce の入力は [0, mod * 2^32) に収まる。
            a = reduce(int64_t(b) * n2 + (int64_t(mod) << 31));
        }
    }
    constexpr LazyMontgomeryModInt(int64_t b)
        : a(reduce(u64(b % mod + mod) * n2)) {}
    static constexpr u32 reduce(u64 b) { return (b + u64(u32(b) * u32(-r)) * mod) >> 32; }
    constexpr mint& operator+=(const mint& b) {
        if (i32(a += b.a - 2 * mod) < 0) a += 2 * mod;
        return *this;
    }
    constexpr mint& operator-=(const mint& b) {
        if (i32(a -= b.a) < 0) a += 2 * mod;
        return *this;
    }
    constexpr mint& operator*=(const mint& b) {
        a = reduce(u64(a) * b.a);
        return *this;
    }
    template <class T> requires (is_integral_v<T> && sizeof(T) <= 4)
    constexpr mint& operator*=(T b) {
        int64_t x = int64_t(a) * b;
        if constexpr (is_signed_v<T>) x += int64_t(mod) << 32;
        a = u64(x) % mod;
        return *this;
    }
    constexpr mint& operator/=(const mint& b) { return *this *= b.inverse(); }
    friend constexpr mint operator+(mint lhs, const mint& rhs) { return lhs += rhs; }
    friend constexpr mint operator-(mint lhs, const mint& rhs) { return lhs -= rhs; }
    friend constexpr mint operator*(mint lhs, const mint& rhs) { return lhs *= rhs; }
    template <class T> requires (is_integral_v<T> && sizeof(T) <= 4)
    friend constexpr mint operator*(mint lhs, T rhs) { return lhs *= rhs; }
    template <class T> requires (is_integral_v<T> && sizeof(T) <= 4)
    friend constexpr mint operator*(T lhs, mint rhs) { return rhs *= lhs; }
    friend constexpr mint operator/(mint lhs, const mint& rhs) { return lhs /= rhs; }
    friend constexpr mint operator+(long long lhs, const mint& rhs) { return mint(lhs) + rhs; }
    friend constexpr mint operator-(long long lhs, const mint& rhs) { return mint(lhs) - rhs; }
    friend constexpr mint operator*(long long lhs, const mint& rhs) { return mint(lhs) * rhs; }
    friend constexpr mint operator/(long long lhs, const mint& rhs) { return mint(lhs) / rhs; }
    constexpr bool operator==(const mint& b) const {
        return (a >= mod ? a - mod : a)
            == (b.a >= mod ? b.a - mod : b.a);
    }
    constexpr bool operator!=(const mint& b) const { return !(*this == b); }
    constexpr mint& operator++() { return *this += mint(1); }
    constexpr mint& operator--() { return *this -= mint(1); }
    constexpr mint operator++(int) {
        mint old = *this;
        ++*this;
        return old;
    }
    constexpr mint operator--(int) {
        mint old = *this;
        --*this;
        return old;
    }
    constexpr mint operator-() const { return mint(0) - *this; }
    constexpr mint pow(u64 n) const {
        mint ret(1);
        mint mul(*this);
        while (n > 0) {
            if (n & 1) ret *= mul;
            mul *= mul;
            n >>= 1;
        }
        return ret;
    }
    // 逆元と除算には素数の mod が必要。逆元を取る値と除数は 0 以外とする。
    constexpr mint inverse() const {
        // mod - 2 は奇数なので、最下位ビットの分を初期値に含める。
        mint ret = *this, x = *this;
#pragma GCC unroll 32
        for (u32 e = (mod - 2) >> 1; e; e >>= 1) {
            x *= x;
            if (e & 1) ret *= x;
        }
        return ret;
    }
    friend ostream& operator<<(ostream& os, const mint& b) { return os << b.get(); }
    friend istream& operator>>(istream& is, mint& b) {
        int64_t t;
        is >> t;
        b = mint(t);
        return is;
    }
    constexpr u32 get() const {
        u32 ret = reduce(a);
        return ret >= mod ? ret - mod : ret;
    }

    struct FixedMultiplier {
        u32 value, quotient;
        explicit constexpr FixedMultiplier(mint y)
            : value(y.get()), quotient(u32(-r) * (y.a >= mod ? y.a - mod : y.a)) {}
        friend constexpr mint operator*(mint x, FixedMultiplier y) {
            u32 q = (u64(x.a) * y.quotient) >> 32;
            x.a = x.a * y.value - q * mod;
            return x;
        }
    };
    static constexpr u32 get_mod() { return mod; }
};
