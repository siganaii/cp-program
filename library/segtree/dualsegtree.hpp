#pragma once

// mapping(f, x) は1要素 x に作用 f を適用した値を返す。
template <class S, class F, auto mapping, auto composition, auto id>
struct dual_segtree {
private:
    static constexpr int bits = 3;
    static constexpr unsigned B = 1u << bits;
    static constexpr int max_height = (bit_width(~0u) + bits - 1) / bits;
    int n, height = 0;
    // 葉を高さ 0 とし、高さ h >= 1 の作用を [base[h], base[h+1]) に置く。
    unsigned base[max_height + 2] = {};
    // has_lazy[i] が 0 のとき lazy[i] は単位作用 id()。
    vector<F> lazy;
    vector<unsigned char> has_lazy;
    vector<S> val;

    void update(unsigned i, const F& f) {
        lazy[i] = composition(f, lazy[i]);
        has_lazy[i] = 1;
    }
    void apply_range(int h, unsigned l, unsigned r, const F& f) {
        if (h == 0) {
            for (unsigned i = l; i < r; ++i) val[i] = mapping(f, val[i]);
        } else {
            for (unsigned i = l; i < r; ++i) update(base[h] + i, f);
        }
    }
    void push(int h, unsigned p) {
        unsigned i = base[h] + p;
        if (has_lazy[i]) propagate(h, p, i);
    }
    void propagate(int h, unsigned p, unsigned i) {
        const F f = lazy[i];
        lazy[i] = id();
        has_lazy[i] = 0;
        unsigned l = p * B;
        unsigned count = h == 1 ? (unsigned)n : base[h] - base[h - 1];
        if (l + B > count) return apply_range(h - 1, l, count, f);
        if (h == 1) {
            for (size_t j = 0; j < B; ++j) val[l + j] = mapping(f, val[l + j]);
        } else {
            l += base[h - 1];
            for (size_t j = 0; j < B; ++j) lazy[l + j] = composition(f, lazy[l + j]);
            fill_n(has_lazy.begin() + l, B, 1);
        }
    }
    // 高さ h の子のうち、左端では cut 以降、右端では cut 未満が更新対象。
    template <bool Left>
    void apply_edge(int h, unsigned p, unsigned cut, const F& f) {
        unsigned k = base[h + 1] + p;
        unsigned start = p * B;
        if (!has_lazy[k]) {
            if (Left) apply_range(h, cut, start + B, f);
            else apply_range(h, start, cut, f);
            return;
        }
        if (cut == (Left ? start + B : start)) return propagate(h + 1, p, k);

        const F g = lazy[k], fg = composition(f, g);
        lazy[k] = id();
        has_lazy[k] = 0;
        if (!Left) {
            unsigned count = h ? base[h + 1] - base[h] : (unsigned)n;
            if (start + B > count) {
                apply_range(h, start, cut, fg);
                apply_range(h, cut, count, g);
                return;
            }
        }
        const F& before = Left ? g : fg;
        const F& after = Left ? fg : g;
        cut -= start;
        if (h) {
            unsigned i = base[h] + start;
            for (size_t j = 0; j < B; ++j)
                lazy[i + j] = composition(j < cut ? before : after, lazy[i + j]);
            fill_n(has_lazy.begin() + i, B, 1);
        } else {
            for (size_t j = 0; j < B; ++j)
                val[start + j] = mapping(j < cut ? before : after, val[start + j]);
        }
    }
public:
    dual_segtree() : dual_segtree(0) {}
    // 要素数だけ指定した場合、各要素を S{} で初期化する。
    dual_segtree(int _n) : dual_segtree(vector<S>(_n)) {}
    dual_segtree(vector<S> a) : n((int)a.size()) {
        for (unsigned count = n; count > 1;) {
            count = (count + B - 1) / B;
            ++height;
            base[height + 1] = base[height] + count;
        }
        lazy.assign(base[height + 1], id());
        has_lazy.assign(lazy.size(), 0);
        val.swap(a);
    }
    int size() const {
        return n;
    }
    // [l, r) に f を適用する。composition(f, g) は g の後に f を適用する合成。
    void apply(int l, int r, const F& f) {
        assert(0 <= l && l <= r && r <= n);
        if (l == r) return;
        if (l == 0 && r == n) return apply_all(f);
        unsigned L = l, R = r;
        // 同じ高さ2の節点内の短い区間は、親を最大3個だけ展開して葉を直接更新する。
        if ((L ^ (R - 1)) < B * B && R - L <= 2 * B) {
            for (int h = height; h > 1; --h) push(h, (L >> bits) >> ((h - 1) * bits));
            for (unsigned j = L / B; j <= (R - 1) / B; ++j) push(1, j);
            return apply_range(0, L, R, f);
        }
        int a = countr_zero(L), b = countr_zero(R);
        for (int h = height - 1; h >= 0; --h) {
            int s = h * bits;
            unsigned x = (L >> s) / B, y = ((R - 1) >> s) / B;
            // [lo, hi) は区間に完全に含まれる高さ h のノード。
            unsigned lo = (L + (1u << s) - 1) >> s, hi = R >> s;
            if (x == y) {
                if (s + bits > min(a, b)) {
                    push(h + 1, x);
                    if (lo < hi) apply_range(h, lo, hi, f);
                }
            } else {
                if (s + bits > a) apply_edge<true>(h, x, lo, f);
                if (s + bits > b) apply_edge<false>(h, y, hi, f);
            }
        }
    }
    // 全要素に O(1) で適用する。
    void apply_all(const F& f) {
        if (height) update(base[height], f);
        else if (n) val[0] = mapping(f, val[0]);
    }
    S get(int p) {
        assert(0 <= p && p < n);
        S x = val[p];
        // 祖先の更新ほど新しいので、葉から根に向かって適用する。
        for (int h = 1; h <= height; ++h) {
            p >>= bits;
            unsigned i = base[h] + p;
            if (has_lazy[i]) x = mapping(lazy[i], x);
        }
        return x;
    }
    void set(int p, const S& x) {
        assert(0 <= p && p < n);
        if (height) push(height, 0);
        for (int h = height - 1; h > 0; --h) push(h, p >> (h * bits));
        val[p] = x;
    }
    vector<S> materialize() {
        for (int h = height; h > 0; --h) {
            for (unsigned i = 0; i < base[h + 1] - base[h]; ++i) push(h, i);
        }
        return val;
    }
};
