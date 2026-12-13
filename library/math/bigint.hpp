#pragma once
#include "library/inner/inner-decimal.hpp"
#include "library/inner/inner-type-traits.hpp"
#include "library/ntt/ArbitraryNTT.hpp"

namespace MultiPrecisionIntegerImpl {
struct TENS {
    static constexpr int offset = 30;
    constexpr TENS() : _tend() {
        _tend[offset] = 1;
        for (int i = 1; i <= offset; i++) {
            _tend[offset + i] = _tend[offset + i - 1] * 10.0;
            _tend[offset - i] = 1.0 / _tend[offset + i];
        }
    }
    long double ten_ld(int n) const {
        assert(-offset <= n and n <= offset);
        return _tend[n + offset];
    }

private:
    long double _tend[offset * 2 + 1];
};
}

// dat は 10^9 進の下位桁から並べる。0 は neg=false, dat={}。
struct MultiPrecisionInteger {
    using M = MultiPrecisionInteger;
    inline constexpr static MultiPrecisionIntegerImpl::TENS tens = {};

    static constexpr int D = 1000000000;
    static constexpr int logD = 9;
    bool neg;
    vector<int> dat;

    MultiPrecisionInteger() : neg(false), dat() {}

    MultiPrecisionInteger(bool n, vector<int> d) : neg(n) {
        dat.swap(d);
        _shrink();
    }

    template <typename I,
        enable_if_t<inner::is_broadly_integral_v<I>>* = nullptr>
    MultiPrecisionInteger(I x) : neg(false) {
        if constexpr (inner::is_broadly_signed_v<I>) neg = x < 0;
        while (x) {
            int digit = x % D;
            dat.push_back(neg ? -digit : digit);
            x /= D;
        }
    }

    // 符号は省略可。10進整数として不正な文字列なら invalid_argument を送出する。
    MultiPrecisionInteger(const string& s) : neg(false) {
        if (!assign(s)) throw invalid_argument("invalid bigint");
    }

    // 変換に失敗した場合は元の値を保ち、false を返す。
    bool assign(string_view s) {
        if (s.empty()) return false;
        bool negative = s.front() == '-';
        if (negative || s.front() == '+') s.remove_prefix(1);
        if (s.empty()) return false;

        size_t i = 0;
        for (; i + 8 <= s.size(); i += 8) {
            if (!inner::eight_digits(inner::load_eight(s.data() + i))) return false;
        }
        for (; i < s.size(); ++i) {
            if (s[i] < '0' || s[i] > '9') return false;
        }

        dat.reserve((s.size() + logD - 1) / logD);
        dat.clear();
        neg = negative;
        while (s.size() >= logD) {
            const char* p = s.data() + s.size() - logD;
            dat.push_back((p[0] - '0') * 100000000 + inner::parse_eight(inner::load_eight(p + 1)));
            s.remove_suffix(logD);
        }
        if (!s.empty()) {
            int digit = 0;
            for (char c : s) digit = digit * 10 + (c - '0');
            dat.push_back(digit);
        }
        _shrink();
        return true;
    }

    friend M operator+(const M& lhs, const M& rhs) { return _sum(lhs, rhs, rhs.neg); }
    friend M operator-(const M& lhs, const M& rhs) { return _sum(lhs, rhs, !rhs.neg); }

    friend M operator*(const M& lhs, const M& rhs) {
        return {lhs.neg != rhs.neg, _mul(lhs.dat, rhs.dat)};
    }
    // 商は 0 方向に丸め、0 以外の余りは lhs と同符号。0 除算では exit(1)。
    friend pair<M, M> divmod(const M& lhs, const M& rhs) {
        pair<M, M> result;
        auto& [q, r] = result;
        tie(q.dat, r.dat) = _divmod_newton(lhs.dat, rhs.dat);
        q.neg = !q.is_zero() && lhs.neg != rhs.neg;
        r.neg = !r.is_zero() && lhs.neg;
        return result;
    }
    friend M operator/(const M& lhs, const M& rhs) { return divmod(lhs, rhs).first; }
    friend M operator%(const M& lhs, const M& rhs) { return divmod(lhs, rhs).second; }

    M& operator+=(const M& rhs) { return (*this) = (*this) + rhs; }
    M& operator-=(const M& rhs) { return (*this) = (*this) - rhs; }
    M& operator*=(const M& rhs) { return (*this) = (*this) * rhs; }
    M& operator/=(const M& rhs) { return (*this) = (*this) / rhs; }
    M& operator%=(const M& rhs) { return (*this) = (*this) % rhs; }

    M operator-() const { return {!neg, dat}; }
    M operator+() const { return *this; }
    friend M abs(const M& m) { return {false, m.dat}; }
    bool is_zero() const { return dat.empty(); }

    friend bool operator==(const M& a, const M& b) { return a.neg == b.neg && a.dat == b.dat; }
    friend bool operator!=(const M& a, const M& b) { return !(a == b); }
    friend bool operator<(const M& a, const M& b) {
        if (a.neg != b.neg) return a.neg;
        return a.neg ? _lt(b.dat, a.dat) : _lt(a.dat, b.dat);
    }
    friend bool operator>(const M& a, const M& b) { return b < a; }
    friend bool operator<=(const M& a, const M& b) { return !(b < a); }
    friend bool operator>=(const M& a, const M& b) { return !(a < b); }

    // a * 10^b の形で {a, b} を返す。0 は {0, 0}、それ以外は 1 <= |a| < 10。
    // 相対誤差の目安は 10^-16 ～ 10^-19 程度（処理系依存）。
    pair<long double, int> dfp() const {
        if (is_zero()) return {0, 0};
        int l = max<int>(0, _size() - 3);
        int b = logD * l;
        string prefix = _decimal(l, false);
        b += prefix.size() - 1;
        long double a = 0;
        for (auto& c : prefix) a = a * 10.0 + (c - '0');
        a *= tens.ten_ld(-((int)prefix.size()) + 1);
        a = clamp<long double>(a, 1.0, nextafterl(10.0, 1.0));
        if (neg) a = -a;
        return {a, b};
    }
    string to_string() const {
        if (is_zero()) return "0";
        return _decimal(0, neg);
    }
    long double to_ld() const {
        auto [a, b] = dfp();
        if (-tens.offset <= b and b <= tens.offset) {
            return a * tens.ten_ld(b);
        }
        return a * powl(10, b);
    }
    // to_ll と to_i128 は変換先の範囲を超えると out_of_range を送出する。
    long long to_ll() const { return _to_signed<long long>(); }
    __int128_t to_i128() const { return _to_signed<__int128_t>(); }

    friend istream& operator>>(istream& is, M& m) {
        string s;
        if (!(is >> s)) return is;
        if (!m.assign(s)) is.setstate(ios::failbit);
        return is;
    }

    friend ostream& operator<<(ostream& os, const M& m) {
        return os << m.to_string();
    }

    static void _test_private_function(const M&, const M&);

private:
    static M _sum(const M& lhs, const M& rhs, bool rhs_neg) {
        if (lhs.neg == rhs_neg) return {lhs.neg, _add(lhs.dat, rhs.dat)};
        if (_lt(lhs.dat, rhs.dat)) return {rhs_neg, _sub(rhs.dat, lhs.dat)};
        return {lhs.neg, _sub(lhs.dat, rhs.dat)};
    }

    int _size() const { return dat.size(); }
    static bool _lt(const vector<int>& a, const vector<int>& b) {
        if (a.size() != b.size()) return a.size() < b.size();
        return lexicographical_compare(a.rbegin(), a.rend(), b.rbegin(), b.rend());
    }
    static bool _leq(const vector<int>& a, const vector<int>& b) { return !_lt(b, a); }
    static bool _is_one(const vector<int>& a) { return a.size() == 1 && a[0] == 1; }
    static void _shrink(vector<int>& a) {
        while (a.size() && a.back() == 0) a.pop_back();
    }
    void _shrink() {
        _shrink(dat);
        if (dat.empty()) neg = false;
    }
    // a.size() >= b.size() が前提。減算では a >= b も必要。
    template <bool Subtract>
    static vector<int> _combine(const vector<int>& a, const vector<int>& b) {
        vector<int> c(a.size() + (Subtract ? 0 : 1));
        int carry = 0;
        for (size_t i = 0; i < a.size(); ++i) {
            int rhs = i < b.size() ? b[i] : 0;
            int digit = a[i] + (Subtract ? -rhs : rhs) + carry;
            carry = Subtract ? -(digit < 0) : (digit >= D);
            c[i] = digit - carry * D;
        }
        if constexpr (Subtract) assert(carry == 0);
        else c.back() = carry;
        _shrink(c);
        return c;
    }
    static vector<int> _add(const vector<int>& a, const vector<int>& b) {
        return a.size() >= b.size() ? _combine<false>(a, b) : _combine<false>(b, a);
    }
    static vector<int> _sub(const vector<int>& a, const vector<int>& b) {
        assert(_leq(b, a));
        return _combine<true>(a, b);
    }
    static vector<int> _mul_ntt(const vector<int>& a, const vector<int>& b) {
        constexpr uint64_t w = ArbitraryNTT::w2;
        ArbitraryNTT::CRT product(a, b);
        vector<int> c(a.size() + b.size());
        uint64_t carry = 0;
        for (size_t i = 0; i + 1 < c.size(); ++i) {
            auto [lo, hi] = product[i];
            uint64_t x = lo + hi * (w % D) + carry;
            c[i] = x % D;
            carry = hi * (w / D) + x / D;
        }
        c.back() = carry;
        _shrink(c);
        return c;
    }

    static constexpr int naive_limit = 256;

    static vector<int> _mul_naive(const vector<int>& a, const vector<int>& b) {
        static_assert(D % 512 == 0);
        static_assert((__uint128_t(naive_limit) * D * D >> 9) <= numeric_limits<uint64_t>::max());
        const size_t n = a.size(), m = b.size();
        vector<int> c(n + m);
        uint64_t carry = 0;
        for (size_t k = 0; k < n + m - 1; ++k) {
            size_t first = k < m ? 0 : k - m + 1;
            size_t last = min(n, k + 1);
            __uint128_t sum = carry;
            for (size_t i = first; i < last; ++i) sum += uint64_t(a[i]) * b[k - i];
            carry = uint64_t(sum >> 9) / (D >> 9);
            c[k] = sum - __uint128_t(carry) * D;
        }
        c.back() = carry % D;
        if (carry >= D) c.push_back(carry / D);
        _shrink(c);
        return c;
    }
    static vector<int> _mul(const vector<int>& a, const vector<int>& b) {
        if (a.empty() || b.empty()) return {};
        if (_is_one(a)) return b;
        if (_is_one(b)) return a;
        if (min(a.size(), b.size()) <= naive_limit) return _mul_naive(a, b);
        return _mul_ntt(a, b);
    }
    // 1 <= b < 10^9
    static pair<vector<int>, vector<int>> _divmod_1e9(const vector<int>& a,
        const vector<int>& b) {
        assert((int)b.size() == 1);
        if (b[0] == 1) return {a, {}};
        vector<int> quo(a.size());
        long long d = 0;
        int b0 = b[0];
        for (int i = a.size() - 1; i >= 0; i--) {
            d = d * D + a[i];
            assert(d < 1LL * D * b0);
            int q = d / b0, r = d % b0;
            quo[i] = q, d = r;
        }
        _shrink(quo);
        return {quo, d ? vector<int>{int(d)} : vector<int>{}};
    }
    // a >= 0, b >= 1
    static pair<vector<int>, vector<int>> _divmod_naive(const vector<int>& a,
        const vector<int>& b) {
        assert(1 <= (int)b.size());
        if (_lt(a, b)) return {{}, a};
        if (b.size() == 1) return _divmod_1e9(a, b);
        if (a.size() == 2) {
            long long x = 1LL * a[1] * D + a[0], y = 1LL * b[1] * D + b[0];
            return {M(x / y).dat, M(x % y).dat};
        }
        int norm = D / (b.back() + 1);
        vector<int> x = _mul(a, {norm});
        vector<int> y = _mul(b, {norm});
        int yb = y.back();
        vector<int> quo(x.size() - y.size() + 1);
        vector<int> rem(x.end() - y.size(), x.end());
        for (int i = quo.size() - 1; i >= 0; i--) {
            if (rem.size() == y.size() && _leq(y, rem)) {
                quo[i] = 1, rem = _sub(rem, y);
            } else if (rem.size() > y.size()) {
                assert(y.size() + 1 == rem.size());
                long long rb = 1LL * rem[rem.size() - 1] * D + rem[rem.size() - 2];
                int q = rb / yb;
                vector<int> yq = _mul(y, {q});
                while (_lt(rem, yq)) q--, yq = _sub(yq, y);
                rem = _sub(rem, yq);
                while (_leq(y, rem)) q++, rem = _sub(rem, y);
                quo[i] = q;
            }
            if (i) rem.insert(begin(rem), x[i - 1]);
        }
        _shrink(quo), _shrink(rem);
        auto [q2, r2] = _divmod_1e9(rem, {norm});
        assert(r2.empty());
        return {quo, q2};
    }

    // a.back() >= D / 2 が前提。D^(a.size() + deg) / a の近似整数を返す。
    static vector<int> _calc_inv(const vector<int>& a, int deg) {
        assert(!a.empty() && D / 2 <= a.back() and a.back() < D);
        int k = deg, c = a.size();
        while (k > 64) k = (k + 1) / 2;
        vector<int> z(c + k + 1);
        z.back() = 1;
        z = _divmod_naive(z, a).first;
        while (k < deg) {
            vector<int> s = _mul(z, z);
            s.insert(begin(s), 0);
            int d = min(c, 2 * k + 1);
            vector<int> t{end(a) - d, end(a)}, u = _mul(s, t);
            u.erase(begin(u), begin(u) + d);
            vector<int> w(k + 1), w2 = _add(z, z);
            copy(begin(w2), end(w2), back_inserter(w));
            z = _sub(w, u);
            z.erase(begin(z));
            k *= 2;
        }
        z.erase(begin(z), begin(z) + k - deg);
        return z;
    }

    static pair<vector<int>, vector<int>> _divmod_newton(const vector<int>& a,
        const vector<int>& b) {
        if (b.empty()) {
            cerr << "Divide by Zero Exception" << endl;
            exit(1);
        }
        if (b.size() <= 64 || a.size() <= b.size() + 64) return _divmod_naive(a, b);
        int norm = D / (b.back() + 1);
        vector<int> x = _mul(a, {norm});
        vector<int> y = _mul(b, {norm});
        int s = x.size(), t = y.size();
        int deg = s - t + 2;
        vector<int> z = _calc_inv(y, deg);
        vector<int> q = _mul(x, z);
        q.erase(begin(q), begin(q) + t + deg);
        vector<int> yq = _mul(y, {q});
        while (_lt(x, yq)) q = _sub(q, {1}), yq = _sub(yq, y);
        vector<int> r = _sub(x, yq);
        while (_leq(y, r)) q = _add(q, {1}), r = _sub(r, y);
        _shrink(q), _shrink(r);
        auto [q2, r2] = _divmod_1e9(r, {norm});
        assert(r2.empty());
        return {q, q2};
    }

    // 0 <= low < dat.size()。最上位から dat[low] までを10進表記で返す。
    string _decimal(int low, bool negative) const {
        char buf[logD + 1];
        if (negative) buf[0] = '-';
        auto end = to_chars(buf + negative, buf + sizeof(buf), dat.back()).ptr;
        size_t head = end - buf;
        string res(head + (dat.size() - 1 - low) * logD, '0');
        memcpy(res.data(), buf, head);
        char* p = res.data() + head;
        for (int i = _size() - 2; i >= low; --i) p = inner::write_nine(p, dat[i]);
        return res;
    }

    template <typename I>
    I _to_signed() const {
        const I limit = neg ? numeric_limits<I>::min() : -numeric_limits<I>::max();
        const I cutoff = limit / D;
        const int last_digit = -(limit % D);
        I res = 0;
        for (int i = _size() - 1; i >= 0; --i) {
            if (res < cutoff || (res == cutoff && dat[i] > last_digit)) {
                throw out_of_range("bigint does not fit in the target signed type");
            }
            res = res * D - dat[i];
        }
        return neg ? res : -res;
    }
};

using bigint = MultiPrecisionInteger;
