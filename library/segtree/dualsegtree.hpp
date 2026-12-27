#pragma once
#include "library/inner/inner-mapping.hpp"

// mapping(f, x) または mapping(f, x, len)。個々の要素にだけ作用するので len は常に1。
template <class S, class F, auto mapping, auto composition, auto id>
struct dual_segtree {
private:
    static constexpr auto mapped = inner::mapping_with_length<mapping, F, S>;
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
            for (unsigned i = l; i < r; ++i) val[i] = mapped(f, val[i], 1);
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
            for (size_t j = 0; j < B; ++j) val[l + j] = mapped(f, val[l + j], 1);
        } else {
            l += base[h - 1];
            for (size_t j = 0; j < B; ++j) lazy[l + j] = composition(f, lazy[l + j]);
            fill_n(has_lazy.begin() + l, B, 1);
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
        push(height, 0);
        int a = countr_zero(L), b = countr_zero(R);
        for (int h = height - 1; h > 0; --h) {
            unsigned x = L >> (h * bits), y = (R - 1) >> (h * bits);
            if (x == y) {
                if (h * bits > min(a, b)) push(h, x);
            } else {
                if (h * bits > a) push(h, x);
                if (h * bits > b) push(h, y);
            }
        }
        for (int h = 0; L < R; ++h) {
            unsigned left = (L + B - 1) & ~(B - 1);
            unsigned right = R & ~(B - 1);
            if (left >= right) return apply_range(h, L, R, f);
            apply_range(h, L, left, f);
            apply_range(h, right, R, f);
            L = left >> bits;
            R = right >> bits;
        }
    }
    // 全要素に O(1) で適用する。
    void apply_all(const F& f) {
        if (height) update(base[height], f);
        else if (n) val[0] = mapped(f, val[0], 1);
    }
    S get(int p) {
        assert(0 <= p && p < n);
        S x = val[p];
        // 祖先の更新ほど新しいので、葉から根に向かって適用する。
        for (int h = 1; h <= height; ++h) {
            p >>= bits;
            unsigned i = base[h] + p;
            if (has_lazy[i]) x = mapped(lazy[i], x, 1);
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
