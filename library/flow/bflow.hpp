#pragma once
//https://judge.yosupo.jp/submission/350506
// 負辺があっても動作する
// INF 辺が大きすぎると壊れたりするみたいなので注意
template <class Flow = long long, class Cost = long long>
struct MinCostFlow {
private:
    static constexpr int SCALING_FACTOR = 16;
    using V_id = uint32_t;
    using E_id = uint32_t;
    using i128 = __int128_t;

    struct Edge {
        friend struct MinCostFlow;

    private:
        V_id from, to;
        Flow flow, cap;
        Cost cost;
        E_id rev;

    public:
        Edge() = default;

        Edge(V_id u, V_id v, Flow capacity, Cost unit_cost, E_id reverse_id)
            : from(u), to(v), flow(0), cap(capacity), cost(unit_cost), rev(reverse_id) {}

        [[nodiscard]] Flow residual_cap() const { return cap - flow; }
    };

public:
    struct EdgePtr {
        friend struct MinCostFlow;

    private:
        const MinCostFlow *instance;
        const V_id v;
        const E_id e;

        EdgePtr(const MinCostFlow *graph, V_id vertex, E_id index)
            : instance(graph), v(vertex), e(index) {}

        [[nodiscard]] const Edge &edge() const { return instance->g[v][e]; }
        [[nodiscard]] const Edge &rev() const {
            const Edge &forward = edge();
            return instance->g[forward.to][forward.rev];
        }

    public:
        [[nodiscard]] V_id from() const { return rev().to; }
        [[nodiscard]] V_id to() const { return edge().to; }
        [[nodiscard]] Flow flow() const { return edge().flow; }
        [[nodiscard]] Flow lower() const { return -rev().cap; }
        [[nodiscard]] Flow upper() const { return edge().cap; }
        [[nodiscard]] Cost cost() const { return edge().cost; }
        [[nodiscard]] Cost gain() const { return -edge().cost; }
    };

private:
    V_id n;
    vector<vector<Edge>> g;
    vector<Flow> b;

public:
    MinCostFlow(int vertex_count) : n(vertex_count) {
        g.resize(n);
        b.resize(n);
    }

    V_id add_vertex() {
        ++n;
        g.resize(n);
        b.resize(n);
        return n - 1;
    }

    vector<V_id> add_vertices(const size_t size) {
        vector<V_id> ret;
        for (V_id i = 0; i < size; ++i) ret.emplace_back(n + i);
        n += size;
        g.resize(n);
        b.resize(n);
        return ret;
    }

    void add(const V_id from, const V_id to, const Flow lo, const Flow hi,
        const Cost cost) {
        const E_id e = g[from].size(), re = from == to ? e + 1 : g[to].size();
        assert(lo <= hi);
        g[from].emplace_back(Edge{from, to, hi, cost, re});
        g[to].emplace_back(Edge{to, from, -lo, -cost, e});
        edges.emplace_back(from, e);
    }

    void add_source(const V_id v, const Flow amount) { b[v] += amount; }
    void add_sink(const V_id v, const Flow amount) { b[v] -= amount; }

private:
    static Cost constexpr unreachable = numeric_limits<Cost>::max();
    vector<Cost> potential, dist;
    vector<Edge *> parent;
    using Item = pair<Cost, V_id>;
    vector<Item> heap;
    vector<V_id> order;
    vector<Flow> need;
    // オブジェクト自身へのポインタを保存せず、コピー・移動後も同じ辺を参照する。
    vector<pair<V_id, E_id>> edges;

    void push(Edge &e, const Flow amount) {
        e.flow += amount;
        g[e.to][e.rev].flow -= amount;
    }

    Cost residual_cost(const V_id from, const V_id to, const Edge &e) {
        return e.cost + potential[from] - potential[to];
    }

    bool dual(const Flow delta) {
        order.clear();
        size_t deficits = 0;
        for (V_id v = 0; v < n; ++v) {
            if (b[v] >= delta) order.push_back(v);
            if (b[v] <= -delta) ++deficits;
        }
        if (order.empty() || !deficits) return false;

        // order は距離確定順を兼ねる。簡約費用 0 の辺ではヒープを経由しない。
        dist.assign(n, unreachable);
        parent.assign(n, nullptr);
        for (auto v : order) dist[v] = 0;
        heap.clear();
        Cost farthest = 0;
        size_t head = 0, found = 0, built = 0;
        auto cmp = [](const Item &x, const Item &y) { return x.first > y.first; };
        while (head < order.size() || !heap.empty()) {
            if (head == order.size()) {
                // 最小値が必要になるまで、新しい候補のヒープへの挿入を遅らせる。
                while (built < heap.size()) {
                    ++built;
                    push_heap(heap.begin(), heap.begin() + built, cmp);
                }
                pop_heap(heap.begin(), heap.end(), cmp);
                --built;
                auto [d, v] = heap.back();
                heap.pop_back();
                if (dist[v] < d) continue;
                order.push_back(v);
                farthest = d;
            }
            const auto u = order[head++];
            if (b[u] <= -delta && ++found == deficits) break;
            for (auto &e : g[u]) {
                if (e.residual_cap() < delta) continue;
                const auto v = e.to;
                const auto d = farthest + residual_cost(u, v, e);
                if (d >= dist[v]) continue;
                dist[v] = d;
                parent[v] = &e;
                if (d == farthest) order.push_back(v);
                else heap.emplace_back(d, v);
            }
        }
        for (V_id v = 0; v < n; ++v) potential[v] += min(dist[v], farthest);
        return found > 0;
    }

    // 最短路森の各辺を往復 1 回ずつ処理する。O(V)。
    void primal(const Flow delta) {
        // 子から親へ、親辺を通して満たせる部分木の需要を集計する。
        // 合計が Flow を超えても、親辺の残余容量より多くは流せない。
        constexpr Flow limit = numeric_limits<Flow>::max();
        need.resize(n);
        auto demand = [&](V_id v, Flow cap) {
            return b[v] <= -delta ? -max<Flow>(b[v], -cap) : Flow(0);
        };
        for (auto v : order) need[v] = demand(v, limit);
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            const auto v = *it;
            if (!parent[v] || !need[v]) continue;
            const auto &e = *parent[v];
            need[v] = min(need[v], e.residual_cap());
            auto &total = need[e.from];
            total += min<Flow>(need[v], limit - total);
        }
        // 親から子へ配る。受け取った頂点では need を子へ渡せる残量に置き換える。
        for (auto v : order) {
            if (!parent[v] || !need[v]) continue;
            auto &e = *parent[v];
            auto &supply = parent[e.from] ? need[e.from] : b[e.from];
            const Flow f = min(supply, need[v]);
            supply -= f;
            push(e, f);
            const Flow take = demand(v, f);
            b[v] += take;
            need[v] = f - take;
        }
    }

    void saturate_negative(const Flow delta) {
        for (auto &es : g)
            for (auto &e : es) {
                const Flow rcap = e.residual_cap();
                if (rcap >= delta && residual_cost(e.from, e.to, e) < 0) {
                    push(e, rcap);
                    b[e.from] -= rcap;
                    b[e.to] += rcap;
                }
            }
    }

public:
    pair<bool, i128> solve() {
        potential.resize(n);
        for (auto &es : g)
            for (auto &e : es) {
                const Flow rcap = e.residual_cap();
                if (rcap < 0) {
                    push(e, rcap);
                    b[e.from] -= rcap;
                    b[e.to] += rcap;
                }
            }
        Flow inf_flow = 1;
        for (const auto &es : g)
            for (const auto &e : es) inf_flow = max(inf_flow, e.residual_cap());
        Flow delta = 1;
        while (delta <= inf_flow / SCALING_FACTOR) delta *= SCALING_FACTOR;

        for (; delta; delta /= SCALING_FACTOR) {
            saturate_negative(delta);
            while (dual(delta)) primal(delta);
        }

        return {all_of(b.begin(), b.end(), [](Flow x) { return x == 0; }), get_result_value<i128>()};
    }

    template <class T>
    T get_result_value() const {
        using Sum = conditional_t<is_integral<T>::value && (sizeof(T) < sizeof(i128)), i128, T>;
        Sum value = 0;
        // 元の辺だけを数え、正逆の辺を二重に足し込まない。
        for (const auto &[v, id] : edges) {
            const auto &e = g[v][id];
            value += Sum(e.flow) * Sum(e.cost);
        }
        return T(value);
    }

    // solve() が計算した双対変数を O(V) で返す。グラフ変更後は solve() を再実行する。
    vector<Cost> get_potential() const {
        assert(potential.size() == n);
        return potential;
    }

    vector<EdgePtr> get_edges() const {
        vector<EdgePtr> result;
        result.reserve(edges.size());
        for (const auto &[v, id] : edges) result.emplace_back(EdgePtr{this, v, id});
        return result;
    }
};
