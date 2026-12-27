#pragma once
#include "library/inner/inner-mapping.hpp"

// 完全永続遅延セグ木。Root は同じ木の initial_root() または更新の戻り値を使う。
// mapping(f, x) または mapping(f, x, len)。len は積 x に含まれる要素数（int）。
// op は非可換でもよい。作用は op に分配でき、composition(f, g) は g の後に f を適用する合成。
// 構築 O(N)、更新・区間コピー・取得・境界探索 O(log(N+1))（vector 拡張は償却）、all_prod は O(1)。
// 更新 Q 回で O(N + Q log(N+1)) 空間。取得・境界探索では節点を作らない。節点数は int の範囲内とする。
template <class S, S (*op)(S, S), S (*e)(), class F,
    auto mapping, F (*composition)(F, F), F (*id)()>
struct persistent_lazy_segtree {
    // 遅延作用を節点への参照に持たせる。同じ節点を異なる作用で共有できる。
    struct Root {
        int k; // 未伝播の作用を持つときは節点番号のビット反転。
        F tag;
        int index() const { return k < 0 ? ~k : k; }
        // F の等値比較は要求しない。作用が残る参照は同じ節点でも別扱い。
        bool known_equal(const Root& y) const { return k >= 0 && k == y.k; }
    };

private:
    static constexpr bool needs_length = requires(const F& f, const S& x, int len) { mapping(f, x, len); };
    struct Node { S val; Root left, right; };
    vector<Node> t;
    int n;
    Root first;

    static Root mapped(Root x, F f) {
        return x.k < 0 ? Root{x.k, composition(f, x.tag)} : Root{~x.k, f};
    }
    pair<Root, Root> children(Root x) const {
        const auto& u = t[x.index()];
        if (x.k >= 0) return {u.left, u.right};
        return {mapped(u.left, x.tag), mapped(u.right, x.tag)};
    }
    Root add(Node u) {
        assert(t.size() < INT_MAX);
        t.push_back(u);
        return {int(t.size()) - 1, id()};
    }
    S value(const Root& x, int len) const {
        const S& v = t[x.index()].val;
        if (x.k >= 0) return v;
        return inner::mapping_with_length<mapping, F, S>(x.tag, v, len);
    }
    Root join(const Root& x, const Root& y, unsigned len) {
        return add({op(value(x, len / 2), value(y, len - len / 2)), x, y});
    }
    Root build(const vector<S>& v, int a, int b) {
        if (b - a <= 1) return add({a == b ? e() : v[a], {-1, id()}, {-1, id()}});
        int m = a + (b - a) / 2;
        return join(build(v, a, m), build(v, m, b), b - a);
    }
    // 両端が分かれた後は、左側では [p, b)、右側では [a, p) を処理する。
    // 端点を含む子が右かどうかと Left が異なるとき、兄弟は丸ごと区間内。
    template <bool Left, bool Copy>
    struct Path {
        Root x, src;
        int a, b, p;
        // 正なら左、負なら右へ降りた。3引数版だけ絶対値に親の区間長を持たせる。
        struct Step { Root other{0, id()}; int direction; };
        Step path[numeric_limits<int>::digits];
        int len = 0;

        Path(Root base, Root from, int l, int r, int pos) : x(base), src(from), a(l), b(r), p(pos) {}
        bool step(const persistent_lazy_segtree& seg, F f) {
            if (p == (Left ? a : b)) return false;
            if constexpr (Copy) {
                if (x.known_equal(src)) return false;
            }
            int m = a + (b - a) / 2;
            bool right = Left ? p >= m : p > m;
            auto [lo, hi] = seg.children(x);
            Root other = right ? lo : hi;
            x = right ? hi : lo;
            if constexpr (Copy) {
                auto [u, v] = seg.children(src);
                if (right != Left) other = right ? u : v;
                src = right ? v : u;
            } else if (right != Left) other = mapped(other, f);
            int width = needs_length ? b - a : 1;
            path[len++] = {other, right ? -width : width};
            if (right) a = m;
            else b = m;
            return true;
        }
        Root finish(persistent_lazy_segtree& seg, F f) {
            if constexpr (Copy) x = src;
            else x = mapped(x, f);
            while (len) {
                auto [other, direction] = path[--len];
                x = direction < 0 ? seg.join(other, x, -direction) : seg.join(x, other, direction);
            }
            return x;
        }
    };
    template <bool Copy>
    Root edit(Root x, Root src, int a, int b, int l, int r, F f) {
        if constexpr (Copy) {
            if (x.known_equal(src)) return x;
        }
        if (a == l && b == r) return Copy ? src : mapped(x, f);
        int m = a + (b - a) / 2;
        auto [lo, hi] = children(x);
        auto [u, v] = Copy ? children(src) : pair{src, src};
        if (r <= m) lo = edit<Copy>(lo, u, a, m, l, r, f);
        else if (m <= l) hi = edit<Copy>(hi, v, m, b, l, r, f);
        else {
            Path<true, Copy> left(lo, u, a, m, l);
            Path<false, Copy> right(hi, v, m, b, r);
            // 左右の独立な読み出しを交互に進め、節点の追加は降り切ってから行う。
            while (left.step(*this, f) && right.step(*this, f)) {}
            while (left.step(*this, f)) {}
            while (right.step(*this, f)) {}
            lo = left.finish(*this, f);
            hi = right.finish(*this, f);
        }
        return join(lo, hi, b - a);
    }
    template <bool Left>
    struct Fold {
        Root x;
        int a, b, p;
        S acc = e();
        void append(S v) { acc = Left ? op(v, acc) : op(acc, v); }
        bool step(const persistent_lazy_segtree& seg) {
            if (p == (Left ? a : b)) return false;
            int m = a + (b - a) / 2;
            bool right = Left ? p >= m : p > m;
            auto [lo, hi] = seg.children(x);
            if (right != Left) append(Left ? seg.value(hi, b - m) : seg.value(lo, m - a));
            x = right ? hi : lo;
            if (right) a = m;
            else b = m;
            return true;
        }
    };
    S query(Root x, int a, int b, int l, int r) const {
        while (a != l || b != r) {
            int m = a + (b - a) / 2;
            auto [lo, hi] = children(x);
            if (r <= m) {
                x = lo;
                b = m;
            } else if (l >= m) {
                x = hi;
                a = m;
            } else {
                Fold<true> left{lo, a, m, l};
                Fold<false> right{hi, m, b, r};
                while (left.step(*this) && right.step(*this)) {}
                while (left.step(*this)) {}
                while (right.step(*this)) {}
                left.append(value(left.x, left.b - left.a));
                right.append(value(right.x, right.b - right.a));
                return op(left.acc, right.acc);
            }
        }
        return value(x, b - a);
    }
    // pos から探索方向に進み、初めて g が偽になる要素の手前で止まる。
    template <bool Right, class G>
    bool search(Root x, int a, int b, int& pos, S& acc, G& g) const {
        if (pos == (Right ? a : b)) {
            S next = Right ? op(acc, value(x, b - a)) : op(value(x, b - a), acc);
            if (g(next)) {
                acc = next;
                pos = Right ? b : a;
                return true;
            }
            if (b - a == 1) return false;
        }
        int m = a + (b - a) / 2;
        auto [left, right] = children(x);
        if constexpr (Right) {
            if (pos < m && !search<true>(left, a, m, pos, acc, g)) return false;
            return search<true>(right, m, b, pos, acc, g);
        } else {
            if (m < pos && !search<false>(right, m, b, pos, acc, g)) return false;
            return search<false>(left, a, m, pos, acc, g);
        }
    }

public:
    // q は区間更新とコピーの合計回数の見積もり。省略・超過してもよい。
    explicit persistent_lazy_segtree(const vector<S>& v, size_t q = 0) : n(int(v.size())), first{-1, id()} {
        int h = bit_width(unsigned(max(1, n) - 1));
        t.reserve(2 * max(size_t(1), v.size()) - 1 + q * max(0, 2 * h - 1));
        first = build(v, 0, n);
    }
    Root initial_root() const { return first; }
    // dst の [l, r) を src の同じ区間で置き換えた版を返す。空区間なら dst。
    Root copy(Root dst, Root src, int l, int r) {
        assert(0 <= l && l <= r && r <= n);
        return l == r ? dst : edit<true>(dst, src, 0, n, l, r, id());
    }
    // x の [l, r) に f を適用した版を返す。空区間なら x。
    Root apply(Root x, int l, int r, F f) {
        assert(0 <= l && l <= r && r <= n);
        return l == r ? x : edit<false>(x, x, 0, n, l, r, f);
    }
    Root apply(Root x, int p, F f) {
        assert(0 <= p && p < n);
        return apply(x, p, p + 1, f);
    }
    S get(Root x, int p) const {
        assert(0 <= p && p < n);
        return query(x, 0, n, p, p + 1);
    }
    // x の [l, r) の左からの積。空区間なら e()。
    S prod(Root x, int l, int r) const {
        assert(0 <= l && l <= r && r <= n);
        return l == r ? e() : query(x, 0, n, l, r);
    }
    S all_prod(Root x) const { return value(x, n); }

    // g(e()) は true、区間を広げて一度 false になれば以降も false とする。
    // g(prod(x, l, r)) が true となる最大の r を返す。
    template <bool (*g)(S)> int max_right(Root x, int l) const {
        return max_right(x, l, g);
    }
    template <class G> int max_right(Root x, int l, G g) const {
        assert(0 <= l && l <= n && g(e()));
        S acc = e();
        if (l < n) search<true>(x, 0, n, l, acc, g);
        return l;
    }
    // 同じ条件の下で g(prod(x, l, r)) が true となる最小の l を返す。
    template <bool (*g)(S)> int min_left(Root x, int r) const {
        return min_left(x, r, g);
    }
    template <class G> int min_left(Root x, int r, G g) const {
        assert(0 <= r && r <= n && g(e()));
        S acc = e();
        if (r > 0) search<false>(x, 0, n, r, acc, g);
        return r;
    }
};
