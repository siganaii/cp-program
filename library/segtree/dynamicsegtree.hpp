#pragma once

// Patricia Trie による動的セグ木。長さ N >= 0、初期値は単位元 I。op は非可換でもよい。
// 型推論では長さが int なら添字も int、それ以外は long long。N は添字型に収まること。
// M 個の異なる座標を更新すると葉 M 個、内部ノード max(M - 1, 0) 個。M <= 2^30。
// 各操作は O(log(N + 1))（vector の拡張は償却）。all_prod は O(1)。
template <class T, class OP, class Index = long long>
struct dynamicsegtree {
private:
    static_assert(is_same_v<Index, int> || is_same_v<Index, long long>);
    using U = make_unsigned_t<Index>;
    struct Node {
        Index key; // 葉は座標、内部ノードは右部分木の開始位置。
        int child; // 葉なら 0。左の子は child（奇数）、右の子は child + 1（偶数）。
        T prod;
    };
    vector<Node> seg;
    Index N;
    const OP op;
    const T I;

    template <bool Right, class C>
    Index search_bound(int k, Index bound, T &acc, C &check) const {
        const Index start = Right ? 0 : N, finish = Right ? N : 0;
        const auto &u = seg[k];
        if (!u.child && (Right ? u.key < bound : u.key >= bound)) return finish;
        if (bound == start || !u.child) {
            T next = Right ? op(acc, u.prod) : op(u.prod, acc);
            if (check(next)) {
                acc = next;
                return finish;
            }
            if (!u.child) return Right ? u.key : u.key + 1;
        }
        int first = u.child + !Right, second = u.child + Right;
        if (Right ? bound >= u.key : bound <= u.key)
            return search_bound<Right>(second, bound, acc, check);
        Index pos = search_bound<Right>(first, bound, acc, check);
        if (pos != finish) return pos;
        return search_bound<Right>(second, start, acc, check);
    }
public:
    dynamicsegtree(Index n, OP op_, T id) : N(n), op(op_), I(id) { assert(n >= 0); }
    // n は異なる更新座標数の見積もり（0 <= n <= 2^30）。
    void reserve_nodes(size_t n) {
        assert(n <= (1U << 30));
        if (n) seg.reserve(2 * n - 1);
    }
    // 更新済みの異なる座標数（葉の数）を返す。
    int node_count() const { return int((seg.size() + 1) / 2); }

    // 0 <= p < N。未更新なら I を返す。
    T get(Index p) const {
        assert(0 <= p && p < N);
        if (seg.empty()) return I;
        int k = 0;
        while (seg[k].child) k = seg[k].child + (p >= seg[k].key);
        return seg[k].key == p ? seg[k].prod : I;
    }
    void set(Index p, T x) {
        assert(0 <= p && p < N);
        if (seg.empty()) {
            seg.push_back({p, 0, x});
            return;
        }
        int path[numeric_limits<Index>::digits], d = 0, k = 0;
        while (seg[k].child) {
            const auto &u = seg[k];
            // 分岐ビットより上に違いがあれば、この部分木の上に新しい分岐を作る。
            if ((p ^ u.key) > (u.key ^ (u.key - 1))) break;
            path[d++] = k;
            k = u.child + (p >= u.key);
        }
        if (!seg[k].child && p == seg[k].key) {
            seg[k].prod = x;
        } else {
            assert(seg.size() < (1U << 31) - 1);
            Node left = seg[k], right{p, 0, x};
            U bit = bit_floor(U(p ^ left.key));
            Index mid = (U(p) & -bit) | bit;
            int c = (int)seg.size();
            if (p < mid) swap(left, right);
            seg.push_back(left);
            seg.push_back(right);
            seg[k] = {mid, c, op(left.prod, right.prod)};
        }
        T acc = seg[k].prod;
        while (d) {
            int parent = path[--d];
            const T &other = seg[((k - 1) ^ 1) + 1].prod;
            acc = op(k & 1 ? acc : other, k & 1 ? other : acc);
            seg[parent].prod = acc;
            k = parent;
        }
    }
    // a[p] += x。T に += が必要。
    void add(Index p, T x) {
        T v = get(p);
        v += x;
        set(p, v);
    }
    // 0 <= l <= r <= N。[l, r) の左からの積。空区間なら I。
    T prod(Index l, Index r) const {
        assert(0 <= l && l <= r && r <= N);
        if (seg.empty() || l == r) return I;
        if (!l && r == N) return all_prod();
        int k = 0;
        while (seg[k].child) {
            const auto &u = seg[k];
            if (r <= u.key) k = u.child;
            else if (u.key <= l) k = u.child + 1;
            else break;
        }
        if (!seg[k].child) return l <= seg[k].key && seg[k].key < r ? seg[k].prod : I;
        int i = seg[k].child, j = i + 1;
        T L = I, R = I;
        while (seg[i].child || seg[j].child) {
            const auto &a = seg[i], &b = seg[j];
            if (a.child) {
                i = a.child + (l >= a.key);
                if (l < a.key) L = op(seg[a.child + 1].prod, L);
            }
            if (b.child) {
                j = b.child + (r > b.key);
                if (r > b.key) R = op(R, seg[b.child].prod);
            }
        }
        if (l <= seg[i].key) L = op(seg[i].prod, L);
        if (seg[j].key < r) R = op(R, seg[j].prod);
        return op(L, R);
    }
    T all_prod() const { return seg.empty() ? I : seg[0].prod; }

    // check(I) は true、区間を広げて一度 false になれば以降も false とする。
    // 0 <= l <= N。check(prod(l, r)) が true となる最大の r。右端まで true なら N。
    template <class C>
    Index max_right(Index l, C check) const {
        assert(0 <= l && l <= N && check(I));
        if (seg.empty() || l == N) return N;
        T acc = I;
        return search_bound<true>(0, l, acc, check);
    }
    // 0 <= r <= N。check(prod(l, r)) が true となる最小の l。左端まで true なら 0。
    template <class C>
    Index min_left(Index r, C check) const {
        assert(0 <= r && r <= N && check(I));
        if (seg.empty() || r == 0) return 0;
        T acc = I;
        return search_bound<false>(0, r, acc, check);
    }
};

template <class Index, class OP, class T>
dynamicsegtree(Index, OP, T) -> dynamicsegtree<T, OP, conditional_t<is_same_v<Index, int>, int, long long>>;
