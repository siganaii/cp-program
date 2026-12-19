#pragma once

// 参考 https://judge.yosupo.jp/submission/422832 (sirkit, CC0-1.0)
// 頂点は [0, n)。初期化 O(n)。最大クエリ長を K として空間 O(n log(K+2))。
// コールバックを除き、q 回の merge の合計は O((n log(K+2) + q) α(n))。
class RangeParallelUnionFind {
    int n, components;
    long long direct_remaining;
    vector<vector<int>> uf;

    static int root(int* parent, int v) {
        while (parent[v] >= 0) {
            int u = parent[v];
            if (parent[u] < 0) return u;
            v = parent[v] = parent[u];
        }
        return v;
    }
    static bool join(int* parent, int& x, int& y) {
        x = root(parent, x);
        y = root(parent, y);
        if (x == y) return false;
        if (parent[x] > parent[y]) swap(x, y);
        parent[x] += parent[y];
        parent[y] = x;
        return true;
    }

    // [l, r) の成分列は周期 p を持つ。
    struct Period {
        int l = 0, r = 0, p = 1;
        int pairs() const { return r - l - p; }
    } known[8];
    // 中央を含む同一成分の区間 [lo, hi) は併合で広がるだけ。
    int lo, hi, checked = 0;

    template<class F>
    void direct(int k, int a, int b, F& f) {
        int* base = uf[0].data();
        for (int i = 0; i < k; ++i) {
            int x = a + i, y = b + i;
            if (!join(base, x, y)) continue;
            --components;
            f(x, y);
        }
    }

    template<class F>
    void block(int h, int a, int b, F& f) {
        int x = a, y = b;
        if (!join(uf[h].data(), x, y)) return;
        if (h == 1) return direct(8, a, b, f);
        int width = 1 << (3 * (h - 1));
        for (int i = 0; i < 8; ++i) block(h - 1, a + i * width, b + i * width, f);
    }

    template<class F>
    void merge_span(int k, int a, int b, F& f) {
        if (k < 8) return direct(k, a, b, f);
        if (k >= 128 && k <= direct_remaining) {
            direct_remaining -= k;
            return direct(k, a, b, f);
        }
        int h = (bit_width((unsigned)k) - 1) / 3;
        while ((int)uf.size() <= h) {
            int width = 1 << (3 * uf.size());
            uf.emplace_back(n - width + 1, -1);
        }
        int width = 1 << (3 * h);
        for (int i = 0; i < k - width; i += width) block(h, a + i, b + i, f);
        block(h, a + k - width, b + k - width, f);
    }

    template<class F>
    void merge_long(int k, int a, int b, F& f) {
        int l = min(a, b), r = max(a, b) + k, d = r - l - k;
        if (has_single_bit((unsigned)k)) {
            int bits = countr_zero((unsigned)k);
            if (bits % 3 == 0 && bits / 3 < (int)uf.size()) {
                int* level = uf[bits / 3].data();
                if (root(level, a) == root(level, b)) return;
            }
        }
        for (auto& [left, right, p] : known) {
            int first = max(0, left - l), last = k - max(0, r - right);
            if (first >= last) continue;
            // 両端が既知区間内にある組は p 組ごとに繰り返す。p が d を割れば全て連結済み。
            int need = d % p == 0 ? 0 : p;
            if (last - first <= need) continue;
            if (need == 0 && first == 0 && last == k) return;
            if (first + need > 0) merge_span(first + need, a, b, f);
            if (last < k) merge_span(k - last, a + last, b + last, f);
            // 重なりが d+p 以上なら、両区間の和は gcd(p,d) を周期に持つ。
            if (need) p = gcd(p, d);
            left = min(left, l);
            right = max(right, r);
            return;
        }
        merge_span(k, a, b, f);
        auto* slot = &known[0];
        for (auto& range : known) {
            if (range.pairs() < slot->pairs()) slot = &range;
        }
        if (k > slot->pairs()) *slot = {l, r, d};
    }

public:
    // vertex_count >= 0
    explicit RangeParallelUnionFind(int vertex_count)
        : n(vertex_count), components(n), direct_remaining(2LL * n), lo(n / 2), hi(lo + (n > 0)) {
        assert(n >= 0);
        uf.emplace_back(n, -1);
    }

    // 0 <= k <= n, 0 <= a,b <= n-k。i = 0,...,k-1 の順に a+i と b+i を併合する。
    // 異なる成分を併合した直後に f(残る根, 吸収された根) を呼び、併合回数を返す。
    // f 内でこの構造への再帰的な併合や例外送出をしないこと。
    template<class F>
    int merge(int k, int a, int b, F&& f) {
        assert(0 <= k && k <= n);
        assert(0 <= a && a <= n - k && 0 <= b && b <= n - k);
        if (components <= 1 || k == 0 || a == b) return 0;
        int before = components;
        if (k < 8) {
            direct(k, a, b, f);
        } else {
            if (k < n / 16 && components <= n / 128) {
                if (checked != components) {
                    while (lo > 0 && same(lo - 1, lo)) --lo;
                    while (hi < n && same(hi - 1, hi)) ++hi;
                    checked = components;
                }
                if (lo <= min(a, b) && max(a, b) + k <= hi) return 0;
            }
            if (k >= 128) merge_long(k, a, b, f);
            else merge_span(k, a, b, f);
        }
        return before - components;
    }
    int merge(int k, int a, int b) {
        return merge(k, a, b, [](int, int) {});
    }

    int find(int v) {
        assert(0 <= v && v < n);
        return root(uf[0].data(), v);
    }
    bool same(int a, int b) { return find(a) == find(b); }
    int size(int v) { return -uf[0][find(v)]; }
    vector<vector<int>> groups() {
        vector<vector<int>> result;
        result.reserve(components);
        vector<int> index(n);
        for (int i = 0; i < n; ++i) {
            if (uf[0][i] < 0) {
                index[i] = (int)result.size();
                result.emplace_back().reserve(-uf[0][i]);
            }
        }
        for (int i = 0; i < n; ++i) result[index[find(i)]].push_back(i);
        return result;
    }
};
