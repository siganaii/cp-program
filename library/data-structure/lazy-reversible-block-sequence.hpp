#pragma once
#include "library/inner/inner-mapping.hpp"
#include "library/data-structure/reversible-block-sequence.hpp"

namespace inner {
template <class T, class F, auto mapping, auto composition, auto id>
struct BlockAction {
    F f = id();
    bool pending = false;

    static constexpr auto map = mapping_with_length<mapping, F, T>;
    static void apply(vector<T>& v, int l, int r, const F& g) {
        for (int p = l; p < r; ++p) v[p] = map(g, v[p], 1);
    }
    void push(vector<T>& v) {
        if (!pending) return;
        apply(v, 0, (int)v.size(), f);
        pending = false;
    }
    // 更新区間では未反映の作用と合成して、各要素への適用を1回にまとめる。
    void apply_part(vector<T>& v, int l, int r, const F& g) {
        if (!pending) return apply(v, l, r, g);
        apply(v, 0, l, f);
        apply(v, l, r, composition(g, f));
        apply(v, r, (int)v.size(), f);
        pending = false;
    }
};
}

// ReversibleBlockSequence と同じ条件で区間作用にも対応する数列。
// mapping(f, x) または mapping(f, x, len) は len 要素の積 x に各要素への作用 f を反映する。
// 両方呼べる場合は3引数を優先する。単一要素の len は1。
// composition(f, g) は g の後に f を適用する合成、id() は恒等作用。
// op が可換なら Commutative = true、可換群ならさらに逆元関数 inv を指定できる。
template <class T, auto op, auto e, class F, auto mapping, auto composition, auto id,
          bool Commutative = false, auto inv = nullptr>
struct LazyReversibleBlockSequence : inner::BlockSequenceBase<T, op, e, Commutative, inv,
        inner::BlockAction<T, F, mapping, composition, id>> {
private:
    using Action = inner::BlockAction<T, F, mapping, composition, id>;
    using Base = inner::BlockSequenceBase<T, op, e, Commutative, inv, Action>;
    using Base::pos;
    using Base::lazy;

    void apply_part(int i, int l, int r, const F& f) {
        if (this->tag[i] < 0) {
            int n = pos[i + 1] - pos[i];
            swap(l, r);
            l = n - l;
            r = n - r;
        }
        lazy[i].apply_part(this->pool[this->index(i)], l, r, f);
        this->pull(i);
    }
public:
    using Base::Base;
    // 0 <= p < size()。位置 p に f を適用する。
    void apply(int p, F f) {
        assert(0 <= p && p < this->size());
        apply(p, p + 1, f);
    }
    // 0 <= l <= r <= size()。[l, r) の各要素に f を適用する。
    void apply(int l, int r, F f) {
        assert(0 <= l && l <= r && r <= this->size());
        if (l == r) return;
        auto [i, j] = this->locate(l, r - 1);
        if (i == j && (l != pos[i] || r != pos[i + 1]))
            return apply_part(i, l - pos[i], r - pos[i], f);
        if (l != pos[i]) {
            apply_part(i, l - pos[i], pos[i + 1] - pos[i], f);
            ++i;
        }
        if (r != pos[j + 1]) {
            apply_part(j, 0, r - pos[j], f);
            --j;
        }
        for (int k = i; k <= j; ++k) {
            int len = pos[k + 1] - pos[k];
            this->front_prod[k] = Action::map(f, this->front_prod[k], len);
            if constexpr (!Commutative)
                this->back_prod[k] = Action::map(f, this->back_prod[k], len);
            lazy[k].f = lazy[k].pending ? composition(f, lazy[k].f) : f;
            lazy[k].pending = true;
        }
    }
};
