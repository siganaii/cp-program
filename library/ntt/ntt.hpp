#pragma once
template <uint32_t> struct LazyMontgomeryModInt;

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
    void fft4(vector<mint>& a, int k) { transform<false>(a, k); }
    void ifft4(vector<mint>& a, int k) { transform<true>(a, k); }

 private:
    template <class M, class = void>
    struct FactorType { using type = M; };
    template <class M>
    struct FactorType<M, void_t<typename M::FixedMultiplier>> { using type = typename M::FixedMultiplier; };
    using Fixed = typename FactorType<mint>::type;

#pragma GCC push_options
#pragma GCC optimize("O3")
    template <bool normalize = false>
    static void radix2(mint* a, int half, Fixed scale = Fixed(1)) {
        for (int i = 0; i < half; ++i) {
            mint x = a[i], y = a[i + half];
            a[i] = normalize ? (x + y) * scale : x + y;
            a[i + half] = normalize ? (x - y) * scale : x - y;
        }
    }
    template <bool inverse, bool normalize = false, class Factor>
    static void first4(mint* a, int v, Factor imag, Fixed scale = Fixed(1)) {
        int d = inverse ? v : 2*v, e = 3*v - d;
        #pragma GCC ivdep
        for (int i = 0; i < v; ++i) {
            mint x = a[i], y = a[i+d], z = a[i+e], t = a[i+3*v];
            mint p = x + y, q = z + t, r = x - y, u = (z - t) * imag;
            if constexpr (normalize) p = p * scale, q = q * scale, r = r * scale;
            a[i] = p + q;
            a[i+e] = p - q;
            a[i+d] = r + u;
            a[i+3*v] = r - u;
        }
    }
    template <bool inverse, bool partial>
    void stages(mint* a, mint* b, int left, int right, int lo, int hi, mint* tw = nullptr) {
        using Factor = conditional_t<partial, Fixed, mint>;
        const auto& roots = inverse ? dy : dw;
        const Factor imag(roots[1]);
        for (int s = 0; s < hi - lo; s += 2) {
            int shift = inverse ? lo + s : hi - 2 - s;
            int v = 1 << shift, len = partial ? v / 4 * 4 : v;
            if (!left) {
                first4<inverse>(a, v, imag);
                if (b) first4<inverse>(b, v, imag);
            }
            mint w = left ? tw[shift] : mint(1);
            for (int g = left ? left >> shift : 4; g < (right >> shift); g += 4) {
                w *= roots[__builtin_ctz(g)];
                mint ww = w * w;
                const Factor w1(w), w2(ww), w3(w * (inverse ? roots[1] : ww));
                int start = g * v;
                auto apply = [&](mint* f) {
                    #pragma GCC ivdep
                    for (int j = 0; j < len; ++j) {
                        int i = start + j;
                        mint x = f[i], y = f[i+v], z = f[i+2*v], t = f[i+3*v];
                        if constexpr (inverse) {
                            mint p = x + y, q = z + t, r = (x - y) * w1, u = (z - t) * w3;
                            f[i] = p + q;
                            f[i+v] = r + u;
                            f[i+2*v] = (p - q) * w2;
                            f[i+3*v] = (r - u) * w2;
                        } else {
                            y = y * w1;
                            z = z * w2;
                            t = t * w3;
                            mint p = x + z, q = y + t, r = x - z, u = (y - t) * imag;
                            f[i] = p + q;
                            f[i+v] = p - q;
                            f[i+2*v] = r + u;
                            f[i+3*v] = r - u;
                        }
                    }
                };
                apply(a);
                if (b) apply(b);
            }
            if constexpr (partial) tw[shift] = w;
        }
    }
    template <bool inverse>
    void transform(vector<mint>& a, int k) {
        if (a.size() <= 1) return;
        int n = 1 << k;
        if (!inverse && (k & 1)) radix2(a.data(), n / 2);
        stages<inverse, false>(a.data(), nullptr, 0, n, 0, k & ~1);
        if (inverse && (k & 1)) radix2(a.data(), n / 2);
    }
    void product4(mint* s, const mint* t, int l, int r, mint& root) {
        for (int pos = l; pos < r; pos += 16) {
            if (pos) root *= dw[__builtin_ctz(pos) - 2];
            mint h = root * dw[1];
            mint weights[4] = {root, -root, h, -h};
            #pragma GCC ivdep
            for (int j = 0; j < 4; ++j) {
                int i = pos + j*4;
                mint w = weights[j];
                if constexpr (is_same_v<mint, LazyMontgomeryModInt<mod>>) {
                    auto center = [](mint x) { return int32_t(x.a) - int32_t(mod); };
                    int32_t a[] = {center(s[i+1]*w), center(s[i+2]*w), center(s[i+3]*w),
                                   center(s[i]), center(s[i+1]), center(s[i+2]), center(s[i+3])};
                    int32_t b[] = {center(t[i]), center(t[i+1]), center(t[i+2]), center(t[i+3])};
                    for (int k = 0; k < 4; ++k) {
                        int64_t sum = 0;
                        for (int u = 0; u < 4; ++u) sum += int64_t(a[k+3-u]) * b[u];
                        int32_t v = int32_t(mint::reduce(uint64_t(sum)));
                        s[i+k].a = v < 0 ? v + mod : v;
                    }
                } else {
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
                }
            }
        }
    }

#pragma GCC pop_options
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
        mint fw[capacity], iw[capacity];
        const Fixed scale(mint(size / 4).inverse());
        constexpr int tile_log = 12;
        int top = (k - 1) & ~1, cut = min(top, tile_log), tile = min(size, 1 << tile_log);
        for (int pos = 0; pos < n; pos += block) {
            int count = min(block, n - pos);
            for (int i = 0; i < count; ++i) s[i] = convert(a[pos+i]);
            if (pos) fill(s.begin() + count, s.end(), mint(0));
            mint* x = s.data();
            mint* y = pos ? nullptr : t.data();
            mint w = 1;
            if (k & 1) {
                radix2(x, size / 2);
                if (y) radix2(y, size / 2);
            }
            stages<false, true>(x, y, 0, size, cut, k & ~1, fw);
            for (int l = 0; l < size; l += tile) {
                stages<false, true>(x, y, l, l + tile, 2, cut, fw);
                product4(x, t.data(), l, l + tile, w);
                stages<true, true>(x, nullptr, l, l + tile, 2, cut, iw);
            }
            stages<true, true>(x, nullptr, 0, size, cut, top, iw);
            if (k & 1) radix2<true>(x, size / 2, scale);
            else first4<true, true>(x, size / 4, Fixed(dy[1] * scale), scale);
            if (block >= n) {
                s.resize(len);
                return s;
            }
            for (int i = 0; i < count + m - 1; ++i) result[pos+i] += s[i];
        }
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
