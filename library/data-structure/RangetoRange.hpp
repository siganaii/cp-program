#pragma once
#include "library/graph/graph-template.hpp"

// https://lorent-kyopro.hatenablog.com/entry/2020/07/24/170656
// 点 v (0 <= v < n) または半開区間 {l, r} (0 <= l <= r <= n) の間に
// 全対全の有向辺を追加する。片方が空区間なら何もしない。
// RangeToRange<long long> g(n); g.add_edge({l, r}, v, w); auto d = dijkstra(g.graph(), s);
// RangeToRange<> g(n); g.add_edge(u, {l, r}); SCC scc(g.graph());
// 重みなし版は到達可能性を保つ。辺数での最短距離には重み付き版で重み 1 を指定する。
// 初期化 O(n)。点→点は償却 O(1)、区間を含む追加は償却 O(log n)。
template<class T = void>
class RangeToRange {
public:
    struct Range {
        int l, r;
        Range(int v) : l(v), r(v + 1) {}
        Range(int l, int r) : l(l), r(r) {}
        Range(pair<int, int> p) : Range(p.first, p.second) {}
    };

private:
    using Graph = conditional_t<is_void_v<T>, Ugraph, Wgraph<T>>;
    using Cost = conditional_t<is_void_v<T>, int, T>;
    int n;
    Graph g;

    // 葉は元の頂点を共有し、内部頂点は上向きと下向きに分ける。
    int up(int i) const { return i >= n ? i - n : 2 * n + i - 2; }
    int down(int i) const { return i >= n ? i - n : n + i - 1; }

    void link(int u, int v, Cost w = 0) {
        if constexpr (is_void_v<T>) g[u].push_back(v);
        else g[u].emplace_back(u, v, w);
    }

    template<class F>
    void cover(Range a, F f) const {
        for (int l = a.l + n, r = a.r + n; l < r; l >>= 1, r >>= 1) {
            if (l & 1) f(l++);
            if (r & 1) f(--r);
        }
    }

    void add(Range from, Range to, Cost w) {
        assert(0 <= from.l && from.l <= from.r && from.r <= n);
        assert(0 <= to.l && to.l <= to.r && to.r <= n);
        if (from.l == from.r || to.l == to.r) return;
        if (from.r - from.l == 1) {
            cover(to, [&](int i) { link(from.l, down(i), w); });
        } else if (to.r - to.l == 1) {
            cover(from, [&](int i) { link(up(i), to.l, w); });
        } else {
            int v = size();
            g.emplace_back();
            cover(from, [&](int i) { link(up(i), v); });
            cover(to, [&](int i) { link(v, down(i), w); });
        }
    }

public:
    // n >= 0。補助頂点を含む頂点数は int に収まること。
    explicit RangeToRange(int n) : n(n) {
        assert(n >= 0);
        g.resize(n == 0 ? 0 : n + 2 * (n - 1));
        for (int i = 1; i < n; ++i) {
            for (int j : {2 * i, 2 * i + 1}) {
                link(up(j), up(i));
                link(down(i), down(j));
            }
        }
    }

    void add_edge(Range from, Range to) requires is_void_v<T> {
        add(from, to, 0);
    }
    void add_edge(Range from, Range to, Cost w) requires (!is_void_v<T>) {
        add(from, to, w);
    }

    // 元の頂点は [0, n)、補助頂点は [n, size())。重み付き版の内部辺は重み 0。
    int size() const { return (int)g.size(); }
    Graph& graph() { return g; }
    const Graph& graph() const { return g; }
};
