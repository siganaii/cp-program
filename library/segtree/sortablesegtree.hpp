#pragma once
#include "library/data-structure/Fast01.hpp"
#include "library/misc/radix-sort.hpp"
#include "library/segtree/segtree.hpp"

// 整数キーで区間ソートできるセグ木。常に全要素のキーが相異なること。
// keys と values は同じ長さ N <= 2^29。op は結合的、id は単位元。非可換でもよい。
// キーのビット数を W として構築・空間 O(N)、all_prod は O(1)。
// get, set, prod は O(W + log(N+1))。ソートを含む Q 操作の合計は O((N+Q)(W + log(N+1)))。
template <class Key, class T, class OP>
struct SortableSegTree {
private:
    static_assert(is_integral_v<Key> && !is_same_v<Key, bool>);
    using U = make_unsigned_t<Key>;
    static constexpr U sign = is_signed_v<Key> ? U(1) << (numeric_limits<U>::digits - 1) : 0;
    // 符号付きキーは符号ビットを反転して比較する。mid は右部分木の範囲の下端。
    struct Node {
        U mid; // 最下位の 1 が分岐ビット
        int left, ch[2]; // 左部分木の要素数と左右の子
        T prod[2];
    };
    struct Block { int root, len; bool rev; };
    // 根・子の番号は内部ノードならその添字、葉なら添字のビット反転。
    vector<pair<Key, T>> data;
    vector<Node> tr;
    vector<Block> blocks;
    Fast01 heads;
    segtree<T, OP> seg;
    int runs, free_head = -1;
    bool sparse = false;
    static constexpr int bulk = 256;
    vector<int> changed;
    vector<pair<Key, int>> leaves;

    U pos(int t) const { return t < 0 ? U(data[~t].first) ^ sign : tr[t].mid; }
    const T& agg(int t, bool rev) const { return t < 0 ? data[~t].second : tr[t].prod[rev]; }
    int pull(int t) {
        auto& u = tr[t];
        int a = u.ch[0], b = u.ch[1];
        u.prod[0] = seg.op(agg(a, false), agg(b, false));
        u.prod[1] = seg.op(agg(b, true), agg(a, true));
        return t;
    }
    void recycle(int t) { tr[t].ch[0] = exchange(free_head, t); }
    int join(int a, int b, int len, U mid) {
        Node u{mid, len, {a, b}, {seg.I, seg.I}};
        int t = free_head;
        if (t < 0) {
            t = (int)tr.size();
            tr.push_back(u);
        } else {
            free_head = tr[t].ch[0];
            tr[t] = u;
        }
        return pull(t);
    }
    int meld(int a, int na, int b, int nb) {
        U x = pos(a), y = pos(b);
        U u = a < 0 ? 0 : x & -x, v = b < 0 ? 0 : y & -y;
        if (u < v) {
            swap(a, b); swap(na, nb);
            swap(x, y); swap(u, v);
        }
        if (!u || (x ^ y) > U(u | (u - 1))) {
            assert(x != y);
            U bit = bit_floor(U(x ^ y));
            U mid = (x & -bit) | bit;
            return x < y ? join(a, b, na, mid) : join(b, a, nb, mid);
        }
        if (u == v) {
            int l = tr[b].ch[0], r = tr[b].ch[1];
            int i = tr[a].left, j = tr[b].left;
            recycle(b);
            tr[a].left += j;
            tr[a].ch[0] = meld(tr[a].ch[0], i, l, j);
            tr[a].ch[1] = meld(tr[a].ch[1], na - i, r, nb - j);
        } else {
            int side = y >= x;
            int len = side ? na - tr[a].left : tr[a].left;
            if (!side) tr[a].left += nb;
            tr[a].ch[side] = meld(tr[a].ch[side], len, b, nb);
        }
        return pull(a);
    }
    // キー順の葉を、両端のキーが初めて異なるビットで分ける。
    int build(int l, int r) {
        if (l + 1 == r) return leaves[l].second;
        U x = U(leaves[l].first) ^ sign;
        U bit = bit_floor(U(leaves[l].first ^ leaves[r - 1].first));
        assert(bit);
        U mid = (x & -bit) | bit;
        int m = partition_point(leaves.begin() + l, leaves.begin() + r,
            [&](const auto& p) { return (U(p.first) ^ sign) < mid; }) - leaves.begin();
        int a = build(l, m), b = build(m, r);
        return join(a, b, m - l, mid);
    }
    // 昇順で先頭 k 個と残りに分割。0 < k < 要素数。
    pair<int, int> split(int t, int k) {
        auto& u = tr[t];
        int m = u.left;
        if (k == m) {
            auto [a, b] = u.ch;
            recycle(t);
            return {a, b};
        }
        if (k < m) {
            auto [a, b] = split(u.ch[0], k);
            u.ch[0] = b;
            u.left -= k;
            return {a, pull(t)};
        }
        auto [a, b] = split(u.ch[1], k - m);
        u.ch[1] = a;
        return {pull(t), b};
    }
    const T& block_prod(int i) const { return agg(blocks[i].root, blocks[i].rev); }
    // 更新位置を昇順に集め、共通の祖先は一度だけ再計算する。
    void write_leaf(int i, const T& value) {
        seg.seg[seg.size + i] = value;
        changed.push_back(seg.size + i);
    }
    void flush() {
        int n = (int)changed.size();
        while (n > 1) {
            int m = 0, prev = 0;
            for (int i = 0; i < n; ++i) {
                int p = changed[i] >> 1;
                if (p == prev) continue;
                seg.seg[p] = seg.op(seg.seg[2 * p], seg.seg[2 * p + 1]);
                changed[m++] = prev = p;
            }
            n = m;
        }
        for (int p = n ? changed[0] / 2 : 0; p; p /= 2)
            seg.seg[p] = seg.op(seg.seg[2 * p], seg.seg[2 * p + 1]);
        changed.clear();
    }
    void finish() {
        // ブロックが少ない間は外側の木を空にし、区間積は直接計算する。
        if (sparse ? runs >= 64 : runs <= 32) {
            flush();
            sparse = !sparse;
            for (int i = 0; i < seg.N; i += blocks[i].len)
                write_leaf(i, sparse ? seg.I : block_prod(i));
        }
        flush();
    }
    void cut(int p, int i) {
        int k = i - p;
        auto [t, len, rev] = blocks[p];
        auto [a, b] = split(t, rev ? len - k : k);
        if (rev) swap(a, b);
        heads.set1(i);
        ++runs;
        blocks[p] = {a, k, rev};
        blocks[i] = {b, len - k, rev};
    }
    // 現在の並びの先頭または末尾から k 個の積。1 <= k <= len。
    template <bool Suffix>
    T edge(int t, int len, int k, bool rev) const {
        if (len == k) return agg(t, rev);
        T acc = seg.I;
        bool side = rev ^ Suffix;
        for (;;) {
            const auto& u = tr[t];
            int m = side ? len - u.left : u.left;
            if (k < m) {
                len = m;
                t = u.ch[side];
            } else {
                const T& v = agg(u.ch[side], rev);
                acc = Suffix ? seg.op(v, acc) : seg.op(acc, v);
                if (k == m) return acc;
                k -= m;
                len -= m;
                t = u.ch[!side];
            }
        }
    }
    T fold(int t, int len, int l, int r, bool rev) const {
        if (!l) return edge<false>(t, len, r, rev);
        if (r == len) return edge<true>(t, len, len - l, rev);
        const auto& u = tr[t];
        int a = u.ch[rev], b = u.ch[!rev], m = rev ? len - u.left : u.left;
        if (r <= m) return fold(a, m, l, r, rev);
        if (l >= m) return fold(b, len - m, l - m, r - m, rev);
        return seg.op(edge<true>(a, m, m - l, rev), edge<false>(b, len - m, r - m, rev));
    }
public:
    SortableSegTree(const vector<Key>& keys, const vector<T>& values, OP op, T id)
        : blocks(keys.size()), heads((int)keys.size()), seg(values, op, id), runs(seg.N) {
        assert(keys.size() == values.size());
        tr.reserve(keys.size());
        data.reserve(keys.size());
        heads.set_all_one();
        for (int i = 0; i < seg.N; ++i) {
            data.push_back({keys[i], values[i]});
            blocks[i] = {~i, 1, false};
        }
    }
    // 0 <= i < N。現在の位置 i の {キー, 値} を返す。
    pair<Key, T> get(int i) const {
        assert(0 <= i && i < seg.N);
        int p = heads.prev(i), k = i - p;
        auto [t, len, rev] = blocks[p];
        if (rev) k = len - 1 - k;
        while (t >= 0) {
            int side = k >= tr[t].left;
            if (side) k -= tr[t].left;
            t = tr[t].ch[side];
        }
        return data[~t];
    }
    // 0 <= i < N。key は i 以外の要素のキーと重複しないこと。
    void set(int i, Key key, T value) {
        assert(0 <= i && i < seg.N);
        int p = heads.prev(i), end = p + blocks[p].len;
        if (p < i) cut(p, i);
        if (i + 1 < end) cut(i, i + 1);
        data[~blocks[i].root] = {key, value};
        if (!sparse) {
            if (p < i) write_leaf(p, block_prod(p));
            write_leaf(i, value);
            if (i + 1 < end) write_leaf(i + 1, block_prod(i + 1));
        }
        finish();
    }
    // 0 <= l <= r <= N。[l, r) をキーの昇順（rev なら降順）に並べる。
    void sort(int l, int r, bool rev = false) {
        assert(0 <= l && l <= r && r <= seg.N);
        if (r - l <= 1) return;
        int p = heads.prev(l);
        if (blocks[p].rev == rev && p + blocks[p].len >= r) return;
        if (p < l) cut(p, l);
        bool tail = r < seg.N && !heads.get(r);
        if (tail) cut(heads.prev(r), r);
        if (!sparse) {
            if (p < l) write_leaf(p, block_prod(p));
            changed.push_back(seg.size + l);
        }
        int t = blocks[l].root, len = blocks[l].len;
        auto add = [&](int b, int size) {
            t = meld(t, len, b, size);
            len += size;
        };
        for (int i = l + len; i < r; ) {
            int b = blocks[i].root, size = blocks[i].len;
            if (size == 1 && r - l > bulk) leaves.emplace_back(data[~b].first, b);
            else add(b, size);
            heads.set0(i);
            --runs;
            if (!sparse) write_leaf(i, seg.I);
            i += size;
        }
        if (leaves.size() >= bulk) {
            if constexpr (sizeof(Key) <= 8)
                radix_sort(leaves, [](const auto& item) { return item.first; });
            else ranges::sort(leaves);
            add(build(0, (int)leaves.size()), (int)leaves.size());
        } else {
            for (auto item : leaves) add(item.second, 1);
        }
        leaves.clear();
        blocks[l] = {t, len, rev};
        if (!sparse) {
            seg.seg[seg.size + l] = agg(t, rev);
            if (tail) write_leaf(r, block_prod(r));
        }
        finish();
    }
    // 0 <= l <= r <= N。[l, r) の現在の並びでの左からの積。空なら単位元。
    T prod(int l, int r) {
        assert(0 <= l && l <= r && r <= seg.N);
        if (l == r) return seg.I;
        if (!sparse && heads.get(l) && (r == seg.N || heads.get(r))) return seg.prod(l, r);
        int p = l ? heads.prev(l) : 0;
        auto [a, na, x] = blocks[p];
        int end = p + na;
        if (r <= end) return fold(a, na, l - p, r - p, x);
        T res = edge<true>(a, na, end - l, x);
        if (!sparse) {
            int q = heads.prev(r - 1);
            if (end < q) res = seg.op(res, seg.prod(end, q));
            end = q;
        }
        while (end < r) {
            auto [t, len, rev] = blocks[end];
            res = seg.op(res, edge<false>(t, len, min(r - end, len), rev));
            end += len;
        }
        return res;
    }
    T all_prod() { return sparse ? prod(0, seg.N) : seg.all_prod(); }
};
