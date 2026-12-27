#pragma once
#include "library/inner/inner-mapping.hpp"
// mapping(f, x) または mapping(f, x, len) を指定する。両方呼べる場合は3引数を優先する。
// len は積 x に含まれる実際の要素数。右端の余白は数えず、単一要素では1。
template <class S,
    S (*op)(S, S),
    S (*e)(),
    class F,
    auto mapping,
    F (*composition)(F, F),
    F (*id)()>
struct lazy_segtree {
private:
    static constexpr int bits = 3, B = 1 << bits;
    static constexpr int levels = (bit_width(~0u) + bits - 1) / bits + 1;
    int n, height = 0;
    // 葉は高さ 0。高さ h の節点は base[h] から count[h] 個、末尾は B 個単位に切り上げる。
    int base[levels] = {}, count[levels] = {};
    vector<S> d;
    // d[i] には lz[i] を適用済み。pending[i] が 0 なら lz[i] は id()。
    vector<F> lz;
    vector<unsigned char> pending;

    static int node(int p, int h) { return (long long)p >> (bits * h); }
    static int common_height(int l, int r) {
        return (bit_width(unsigned(l ^ (r - 1))) + bits - 1) / bits;
    }
    template <int Width>
    S block_prod(int start) const {
        if constexpr (Width == 2) return op(d[start], d[start + 1]);
        else return op(block_prod<Width / 2>(start), block_prod<Width / 2>(start + Width / 2));
    }
    void update(int h, int k) {
        d[base[h] + k] = block_prod<B>(base[h - 1] + k * B);
    }
    static constexpr auto mapped = inner::mapping_with_length<mapping, F, S>;
    void all_apply(int h, int k, F f, int len) {
        int i = base[h] + k;
        d[i] = mapped(f, d[i], len);
        if (h) {
            lz[i] = composition(f, lz[i]);
            pending[i] = 1;
        }
    }
    // 高さ h の兄弟 B 個に cut を境に 2 種類の作用を適用する。
    void block_apply(int h, int first, int cut, const F& before, const F& after) {
        const F actions[] = {before, after};
        int start = base[h] + first;
        int width = 1 << (bits * h);
        // 右端では兄弟が B 個そろっていても、最後の節点だけ区間が短いことがある。
        if (first + B >= count[h]) {
            // mapping(f, e()) == e() は仮定しない。
            int last = count[h] - 1;
            for (int j = first; j < last; ++j)
                all_apply(h, j, actions[j - first >= cut], width);
            all_apply(h, last, actions[last - first >= cut], n - last * width);
            return;
        }
        if (h) {
            for (int j = 0; j < B; ++j) {
                const F& f = actions[j >= cut];
                d[start + j] = mapped(f, d[start + j], width);
                lz[start + j] = composition(f, lz[start + j]);
            }
            fill_n(pending.begin() + start, B, 1);
        } else {
            for (int j = 0; j < B; ++j)
                d[start + j] = mapped(j < cut ? before : after, d[start + j], 1);
        }
    }
    void push(int h, int k) {
        int i = base[h] + k;
        if (!pending[i]) return;
        block_apply(h - 1, k * B, B, lz[i], lz[i]);
        lz[i] = id();
        pending[i] = 0;
    }
    void push_path(int p, int h) {
        for (int i = height; i > h; --i) push(i, node(p, i));
    }
    void pull_path(int p, int h) {
        for (int i = h + 1; i <= height; ++i) update(i, node(p, i));
    }
    // 祖先の作用ほど新しい。木には書き戻さず、下から順に積に適用する。
    S ascend(int h, int k, S x, int len) const {
        while (h < height) {
            k >>= bits;
            int i = base[++h] + k;
            if (pending[i]) x = mapped(lz[i], x, len);
        }
        return x;
    }
    template <bool Left>
    void apply_edge(int p, int low, int h, F f) {
        for (int i = h; i > low; --i) {
            int child = node(p, i - 1);
            int k = base[i] + (child >> bits);
            int first = child & -B;
            // 端点を含む子も更新対象になるのは最下段だけ。
            int cut = (child & (B - 1)) + (Left ? i > low + 1 : i == low + 1);
            if (pending[k]) {
                F g = lz[k], fg = composition(f, g);
                block_apply(i - 1, first, cut, Left ? g : fg, Left ? fg : g);
                lz[k] = id();
                pending[k] = 0;
            } else {
                // 境界にかかる子は除いているので、ここで更新する子はすべて同じ幅。
                int width = 1 << ((i - 1) * bits);
                for (int j = Left ? cut : 0; j < (Left ? B : cut); ++j)
                    all_apply(i - 1, first + j, f, width);
            }
        }
        for (int i = low + 1; i <= h; ++i) update(i, node(p, i));
    }
    template <bool Right, class G>
    int search(int p, G& g) {
        push_path(p, 0);
        S sm = e();
        auto accept = [&](int h, int k) {
            S x = d[base[h] + k];
            S next = Right ? op(sm, x) : op(x, sm);
            if (!g(next)) return false;
            sm = next;
            return true;
        };
        constexpr int step = Right ? 1 : -1;
        // 最初は p 自身も含め、以降は経路の外側の兄弟だけを調べる。
        for (int h = 0; h < max(1, height); ++h) {
            int end = Right ? min(count[h], (p & -B) + B) : (p & -B) - 1;
            for (int k = p + (h ? step : 0); k != end; k += step) {
                if (accept(h, k)) continue;
                while (h > 0) {
                    push(h, k);
                    --h;
                    int first = k * B, last = min(first + B, count[h]) - 1;
                    k = Right ? first : last;
                    while (k != (Right ? last : first) && accept(h, k)) k += step;
                }
                return Right ? k : k + 1;
            }
            p >>= bits;
        }
        return Right ? n : 0;
    }

public:
    lazy_segtree() : lazy_segtree(0) {}
    explicit lazy_segtree(int _n) : n(_n) {
        assert(n >= 0);
        count[0] = max(n, 1);
        while (count[height] > 1) {
            count[height + 1] = (count[height] + B - 1) / B;
            ++height;
        }
        for (int h = height; h > 0; --h)
            base[h - 1] = base[h] + ((count[h] + B - 1) & -B);
        d.assign(base[0] + ((count[0] + B - 1) & -B), e());
        lz.assign(base[0], id());
        pending.resize(base[0]);
    }
    explicit lazy_segtree(const vector<S>& v) : lazy_segtree(int(v.size())) {
        copy(v.begin(), v.end(), d.begin() + base[0]);
        for (int h = 1; h <= height; ++h)
            for (int k = 0; k < count[h]; ++k) update(h, k);
    }

    // 数回先の [l, r) の操作に備えて両端の葉と親を先読みする。木の状態は変えない。
    void prefetch(int l, int r) const {
        assert(0 <= l && l <= r && r <= n);
        if (l == r) return;
#if defined(__GNUC__) || defined(__clang__)
        for (int p : {l, r - 1}) {
            if constexpr (!is_same_v<S, bool>) __builtin_prefetch(d.data() + base[0] + p);
            if (height) {
                int k = base[1] + (p >> bits);
                if constexpr (!is_same_v<S, bool>) __builtin_prefetch(d.data() + k);
                if constexpr (!is_same_v<F, bool>) __builtin_prefetch(lz.data() + k);
            }
        }
#endif
    }
    void set(int p, S x) {
        assert(0 <= p && p < n);
        push_path(p, 0);
        d[base[0] + p] = x;
        pull_path(p, 0);
    }
    S get(int p) const {
        assert(0 <= p && p < n);
        return ascend(0, p, d[base[0] + p], 1);
    }
    // [l, r) の積。空区間なら e() を返す。
    S prod(int l, int r) const {
        assert(0 <= l && l <= r && r <= n);
        if (l == r) return e();
        if (l == 0 && r == n) return all_prod();
        if (r - l > B) prefetch(l, r);
        // 両端が節点の境界に揃う最も高い段から始める。
        int h = 0, x = l, y = r - 1;
        if (((l | r) & (B - 1)) == 0) {
            h = countr_zero(unsigned(l | r)) / bits;
            x = node(l, h);
            y = node(r - 1, h);
        }
        auto row = d.begin() + base[h];
        if (x == y) return ascend(h, x, row[x], r - l);
        S left = row[x], right = row[y];
        // 親が異なる間は左右を別々に集計する。端点の下位 (h+1)*bits ビットが
        // すべて 0 なら、その側は親全体が入るので作用適用済みの値を使える。
        unsigned mask = (unsigned(B) << (h * bits)) - 1;
        while ((x ^ y) >= B) {
            if (l & mask) {
                for (int j = x + 1; j < (x & -B) + B; ++j) left = op(left, row[j]);
            }
            if (r & mask) {
                for (int j = y; j > (y & -B); ) right = op(row[--j], right);
            }
            x >>= bits;
            y >>= bits;
            row = d.begin() + base[++h];
            if (!(l & mask)) left = row[x];
            else if (pending[base[h] + x])
                left = mapped(lz[base[h] + x], left, (mask + 1) - (l & mask));
            if (!(r & mask)) right = row[y];
            else if (pending[base[h] + y])
                right = mapped(lz[base[h] + y], right, r & mask);
            mask = (mask << bits) | (B - 1);
        }
        for (int j = x + 1; j < y; ++j) left = op(left, row[j]);
        return ascend(h, x, op(left, right), r - l);
    }
    S all_prod() const { return d[0]; }

    void apply(int p, F f) {
        assert(0 <= p && p < n);
        push_path(p, 0);
        all_apply(0, p, f, 1);
        pull_path(p, 0);
    }
    // [l, r) に f を適用する。composition(f, g) は g の後に f を適用する合成。
    void apply(int l, int r, F f) {
        assert(0 <= l && l <= r && r <= n);
        if (l == r) return;
        if (l == 0 && r == n) return all_apply(height, 0, f, n);
        if (r - l > B) prefetch(l, r);
        int h = common_height(l, r);
        push_path(l, h);
        if (r - l == (1LL << (h * bits))) {
            all_apply(h, node(l, h), f, r - l);
        } else {
            push(h, node(l, h));
            --h;
            int a = countr_zero(unsigned(l)) / bits, b = countr_zero(unsigned(r)) / bits;
            int x = node(l, h) + (a < h), y = node(r, h);
            int width = 1 << (h * bits);
            for (int j = x; j < y; ++j) all_apply(h, j, f, width);
            apply_edge<true>(l, a, h, f);
            apply_edge<false>(r - 1, b, h, f);
        }
        pull_path(l, h);
    }
    template <bool (*g)(S)> int max_right(int l) {
        return max_right(l, [](S x) { return g(x); });
    }
    template <class G> int max_right(int l, G g) {
        assert(0 <= l && l <= n);
        assert(g(e()));
        return l == n ? n : search<true>(l, g);
    }
    template <bool (*g)(S)> int min_left(int r) {
        return min_left(r, [](S x) { return g(x); });
    }
    template <class G> int min_left(int r, G g) {
        assert(0 <= r && r <= n);
        assert(g(e()));
        return r == 0 ? 0 : search<false>(r - 1, g);
    }
};
