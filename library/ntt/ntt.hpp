#pragma once
template<typename mint>
struct NTT{
    static constexpr uint32_t mod = mint::get_mod();
    static constexpr uint32_t get_pr() {
        if (mod == 2) return 1;
        uint64_t factors[32]{}, m = mod - 1;
        int count = 0;
        for (uint64_t i = 2; i * i <= m; ++i) {
            if (m % i) continue;
            factors[count++] = i;
            while (m % i == 0) m /= i;
        }
        if (m > 1) factors[count++] = m;
        for (uint32_t g = 2;; ++g) {
            int i = 0;
            for (; i < count; ++i) {
                uint64_t a = g, r = 1;
                for (auto b = (mod - 1) / factors[i]; b; b >>= 1) {
                    if (b & 1) r = r * a % mod;
                    a = a * a % mod;
                }
                if (r == 1) break;
            }
            if (i == count) return g;
        }
    }
    static constexpr uint32_t pr = get_pr();
    static constexpr int level = __builtin_ctzll(mod - 1);
    static constexpr int capacity = level > 2 ? level : 3;
    mint dw[capacity]{}, dy[capacity]{};
    void setwy(int k) {
        if (k <= 1) return;
        mint w[capacity],y[capacity];
        w[k - 1] = mint(pr).pow((mod - 1) / (1 << k));
        y[k - 1] = w[k - 1].inverse();
        for(int i = k - 2;i > 0; --i) w[i] = w[i+1] * w[i+1],y[i] = y[i+1] * y[i+1];
        dw[1] = w[1], dy[1] = y[1];
        if (k >= 3) dw[2] = w[2], dy[2] = y[2];
        for(int i = 3;i < k;++i) {
            dw[i] = dw[i-1] * y[i-2] * w[i];
            dy[i] = dy[i-1] * w[i-2] * y[i];
        }
    }
    NTT() {setwy(level);}
    // 長さ 2^k（0 <= k <= level）用。ifft4 は逆変換後に 2^k で割らない。
    void fft4(vector<mint>& a, int k) { transform<false, false>(a, k); }
    void ifft4(vector<mint>& a, int k) { transform<true, false>(a, k); }

 private:
    template <class M, class = void>
    struct FactorType { using type = M; };
    template <class M>
    struct FactorType<M, void_t<typename M::FixedMultiplier>> { using type = typename M::FixedMultiplier; };

#pragma GCC push_options
#pragma GCC optimize("O3")
    static void radix2(vector<mint>& a, int half) {
        for (int i = 0; i < half; ++i) {
            mint x = a[i], y = a[i + half];
            a[i] = x + y;
            a[i + half] = x - y;
        }
    }
    template <bool inverse, bool partial>
    void transform(vector<mint>& a, int k) {
        if (a.size() <= 1) return;
        if (k == 1) return radix2(a, 1);
        using Factor = conditional_t<partial, typename FactorType<mint>::type, mint>;
        const auto& roots = inverse ? dy : dw;
        const Factor imag(roots[1]);
        int n = 1 << k;
        if (!inverse && (k & 1)) radix2(a, n / 2);
        for (int s = 0; s < k / 2 - partial; ++s) {
            int shift = 2 * (inverse ? s + partial : k / 2 - 1 - s);
            int v = 1 << shift, groups = n >> shift;
            int len = partial ? v / 4 * 4 : v;
            int d = inverse ? v : 2*v, e = 3*v - d;
            for (int i = 0; i < v; ++i) {
                mint x = a[i], y = a[i+d], z = a[i+e], t = a[i+3*v];
                mint p = x + y, q = z + t, r = x - y, u = (z - t) * imag;
                a[i] = p + q;
                a[i+e] = p - q;
                a[i+d] = r + u;
                a[i+3*v] = r - u;
            }
            mint w = roots[2];
            for (int g = 4; g < groups;) {
                mint ww = w * w;
                const Factor w1(w), w2(ww), w3(w * (inverse ? roots[1] : ww));
                int start = g * v;
                #pragma GCC ivdep
                for (int j = 0; j < len; ++j) {
                    int i = start + j;
                    mint x = a[i], y = a[i+v], z = a[i+2*v], t = a[i+3*v];
                    if constexpr (inverse) {
                        mint p = x + y, q = z + t, r = (x - y) * w1, u = (z - t) * w3;
                        a[i] = p + q;
                        a[i+v] = r + u;
                        a[i+2*v] = (p - q) * w2;
                        a[i+3*v] = (r - u) * w2;
                    } else {
                        y = y * w1;
                        z = z * w2;
                        t = t * w3;
                        mint p = x + z, q = y + t, r = x - z, u = (y - t) * imag;
                        a[i] = p + q;
                        a[i+v] = p - q;
                        a[i+2*v] = r + u;
                        a[i+3*v] = r - u;
                    }
                }
                if ((g += 4) < groups) w *= roots[__builtin_ctz(g)];
            }
        }
        if (inverse && (k & 1)) radix2(a, n / 2);
    }
#pragma GCC pop_options
    void product4(vector<mint>& s, const vector<mint>& t, int k) {
        mint step[capacity];
        for (int j = 2; j < k; ++j) {
            mint z = dw[j] * dw[j];
            step[j] = z * z;
        }
        mint w = 1;
        int n = s.size();
        for (int i = 0; i < n; i += 4) {
            auto mul2 = [&](mint a, mint b, mint c, mint d) {
                mint p = a * c, q = b * d;
                return pair<mint, mint>{p + w * q, (a + b) * (c + d) - p - q};
            };
            auto [e0, e1] = mul2(s[i], s[i+2], t[i], t[i+2]);
            auto [o0, o1] = mul2(s[i+1], s[i+3], t[i+1], t[i+3]);
            auto [m0, m1] = mul2(s[i]+s[i+1], s[i+2]+s[i+3], t[i]+t[i+1], t[i+2]+t[i+3]);
            s[i] = e0 + w * o1;
            s[i+1] = m0 - e0 - o0;
            s[i+2] = e1 + o0;
            s[i+3] = m1 - e1 - o1;
            if (i + 4 < n) w *= step[__builtin_ctz(i + 4)];
        }
    }

 public:
    // ntt と intt の入力長は 0 または 2^k（0 <= k <= level）。intt は正規化済みの逆変換。
    void ntt(vector<mint> &a) {
        if((int)a.size() <= 1) return;
        fft4(a,__builtin_ctz(a.size()));
    }
    void intt(vector<mint> &a) {
        if((int)a.size() <= 1) return;
        ifft4(a,__builtin_ctz(a.size()));
        mint iv = mint(a.size()).inverse();
        for(auto &x:a) x *= iv;
    }
    vector<mint> multiply(const vector<mint>& a, const vector<mint>& b) {
        return multiply_converted(a, b, [](mint x) { return x; });
    }

    template <class T, class Convert>
    vector<mint> multiply_converted(const vector<T>& a, const vector<T>& b, Convert convert) {
        if (a.empty() || b.empty()) return {};
        if (a.size() < b.size()) return multiply_converted(b, a, convert);
        int n = a.size(), m = b.size(), len = n + m - 1;
        if (m <= 40) {
            vector<mint> s(len);
            for (int j = 0; j < m; ++j) {
                mint y = convert(b[j]);
                for (int i = 0; i < n; ++i) s[i+j] += convert(a[i]) * y;
            }
            return s;
        }

        int need = n / m >= 16 ? 8 * m : len;
        int k = 0, size = 1;
        while (size < need) size <<= 1, ++k;
        int block = size - m + 1;
        vector<mint> s(size), t(size), result(block < n ? len : 0);
        for (int i = 0; i < m; ++i) t[i] = convert(b[i]);
        transform<false, true>(t, k);
        mint scale = mint(size / 4).inverse();
        for (int pos = 0; pos < n; pos += block) {
            int count = min(block, n - pos);
            for (int i = 0; i < count; ++i) s[i] = convert(a[pos+i]);
            if (pos) fill(s.begin() + count, s.end(), mint(0));
            transform<false, true>(s, k);
            product4(s, t, k);
            transform<true, true>(s, k);
            if (block >= n) result.swap(s);
            else {
                for (int i = 0; i < count + m - 1; ++i) result[pos+i] += s[i];
            }
        }
        result.resize(len);
        for (auto& x : result) x *= scale;
        return result;
    }
    // 長さ n の変換結果を、元の列を 0 埋めして長さ 2n にした場合の変換結果に拡張する。
    void ntt_doubling(vector<mint> &a) {
        if (a.empty()) return;
        int M = (int)a.size();
        auto b = a;
        intt(b);
        mint r = 1, zeta = mint(pr).pow((mint::get_mod() - 1) / (M << 1));
        for(int i = 0;i < M;++i) b[i] *= r,r *= zeta;
        ntt(b);
        copy(begin(b),end(b),back_inserter(a));
    }
};
