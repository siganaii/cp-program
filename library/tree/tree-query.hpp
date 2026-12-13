#pragma once
#include "library/graph/graph-template.hpp"
//1<<20頂点まで
template <typename G>
struct Tree {
    G& g;
    int root;
    vector<array<int, 20>> bl;
    vector<int> dp;
    void build() {
        bl.resize(g.size());
        dp.resize(g.size());
        for (auto &v:bl) fill(begin(v),end(v),-1);
        if (g.empty()) return;
        dfs(root, -1, 0);
    }
    void dfs(int c, int p, int _dp) {
        dp[c] = _dp;
        vector<pair<int, int>> stack{{c, p}};
        while (!stack.empty()) {
            auto [u, par] = stack.back();
            stack.pop_back();
            for (int i = par, x = 0; i != -1;) {
                bl[u][x] = i;
                i = bl[i][x], x++;
            }
            for (int d : g[u]) {
                if (d == par) continue;
                dp[d] = dp[u] + 1;
                stack.emplace_back(d, u);
            }
        }
    }
public:
    Tree(G& _g, int _r = 0) : g(_g), root(_r) { build(); }
    int depth(int u) const { return dp[u]; }
    int par(int u) const { return u == root ? -1 : bl[u][0]; }
    int kth_ancestor(int u, int k) const {
        if (k < 0 || dp[u] < k) return -1;
        while (k) {
            int t = __builtin_ctz(k);
            u = bl[u][t], k ^= 1 << t;
        }
        return u;
    }
    int next(int s, int t) const {
        if (dp[s] >= dp[t]) return par(s);
        int u = kth_ancestor(t, dp[t] - dp[s] - 1);
        return bl[u][0] == s ? u : bl[s][0];
    }
    vector<int> path(int s, int t) const {
        vector<int> pre, suf;
        while (dp[s] > dp[t]) {
            pre.push_back(s);
            s = bl[s][0];
        }
        while (dp[s] < dp[t]) {
            suf.push_back(t);
            t = bl[t][0];
        }
        while (s != t) {
            pre.push_back(s);
            suf.push_back(t);
            s = bl[s][0];
            t = bl[t][0];
        }
        pre.push_back(s);
        reverse(begin(suf), end(suf));
        copy(begin(suf), end(suf), back_inserter(pre));
        return pre;
    }
    int lca(int u, int v) const {
        if (dp[u] != dp[v]) {
            if (dp[u] > dp[v]) swap(u, v);
            v = kth_ancestor(v, dp[v] - dp[u]);
        }
        if (u == v) return u;
        for (int i = __lg(dp[u]); i >= 0; --i) {
            if (dp[u] < (1 << i)) continue;
            if (bl[u][i] != bl[v][i]) u = bl[u][i], v = bl[v][i];
        }
        return bl[u][0];
    }
    //st-gl間より長い距離をjumpしようとすると-1が返ってくる
    int jump(int st,int gl,int distance) const {
        if (distance < 0) return -1;
        int ancestor = lca(st,gl);
        int path_distance = dp[st] + dp[gl] - 2 * dp[ancestor];
        if(path_distance < distance) return -1;
        if(dp[st] - dp[ancestor] >= distance) return kth_ancestor(st,distance);
        return kth_ancestor(gl,path_distance - distance);
    }
    int distance(int u,int v) {
        int lc = lca(u,v);
        return depth(u) + depth(v) - 2 * depth(lc);
    }
};
