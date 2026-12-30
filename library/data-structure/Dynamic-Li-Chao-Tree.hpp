#pragma once

// 直線追加かつ非永続なら空間 O(Q)。
// 関数は ll -> T。[L, R) 上 f が overflow しないように注意。
// evaluate を書き変えると、totally monotone な関数群にも使える。
//
// 例:
// struct F {
//   using value_type = ll;
//   int a;
//   ll b;
//   ll operator()(ll x) { return a * x + b; }
// };
//
template <typename FUNC, bool PERSISTENT, bool MINIMIZE, long long INFINTY = 1LL << 60>
struct Dynamic_LiChao_Tree {
    using T = typename FUNC::value_type;
    using np = int;

    vector<FUNC> funcs;
    static inline T evaluate(FUNC &f, long long x) { return f(x); }

    struct Node {
        int fid;
        int l, r;
    };

    vector<Node> pool;
    long long L, R;

    Dynamic_LiChao_Tree(long long left, long long right) : L(left), R(right) {}
    Dynamic_LiChao_Tree() {}

    void reserve_nodes(size_t n) { pool.reserve(n); }
    void reserve_funcs(size_t n) { funcs.reserve(n); }
    int node_count() const { return (int)pool.size(); }
    size_t node_capacity() const { return pool.capacity(); }
    int func_count() const { return (int)funcs.size(); }

    void reset() {
        funcs.clear();
        pool.clear();
    }

    np new_root() const { return -1; }

    np chmin_line(np root, FUNC f) {
        static_assert(MINIMIZE);
        return add_line(root, register_func(f), L, R);
    }

    np chmax_line(np root, FUNC f) {
        static_assert(!MINIMIZE);
        return add_line(root, register_func(f), L, R);
    }

    // [xl, xr)
    np chmin_segment(np root, long long xl, long long xr, FUNC f) {
        static_assert(MINIMIZE);
        return add_segment(root, xl, xr, register_func(f));
    }

    // [xl, xr)
    np chmax_segment(np root, long long xl, long long xr, FUNC f) {
        static_assert(!MINIMIZE);
        return add_segment(root, xl, xr, register_func(f));
    }

    // (値・関数番号)。x を覆う関数がなければ (±INFINTY, -1)。
    pair<T, int> query(np root, long long x) {
        assert(L <= x && x < R);
        long long l = L, r = R;
        pair<T, int> best{MINIMIZE ? INFINTY : -INFINTY, -1};
        while (root != -1) {
            Node node = pool[root];
            long long m = mid(l, r);
            bool right = x >= m;
            root = right ? node.r : node.l;
            l = right ? m : l;
            r = right ? r : m;
            if (node.fid == -1) continue;
            pair<T, int> cur{evaluate(funcs[node.fid], x), node.fid};
            if (best.second == -1) best = cur;
            else if constexpr (MINIMIZE) best = min(best, cur);
            else best = max(best, cur);
        }
        return best;
    }

private:
    static long long mid(long long l, long long r) {
        // r - l が符号付き 64 bit に収まらない場合も切り捨てる。
        return l + (long long)(((unsigned long long)r - l) >> 1);
    }

    int register_func(FUNC& f) {
        funcs.emplace_back(static_cast<FUNC&&>(f));
        return func_count() - 1;
    }

    np new_node(Node node) {
        pool.push_back(node);
        return node_count() - 1;
    }

    np update(np c, Node node) {
        if (c == -1) return new_node(node);
        if constexpr (PERSISTENT) {
            const Node& old = pool[c];
            if (old.fid != node.fid || old.l != node.l || old.r != node.r) return new_node(node);
        } else {
            pool[c] = node;
        }
        return c;
    }

    np add_segment(np root, long long xl, long long xr, int fid) {
        if (xl >= xr || xr <= L || R <= xl) return root;
        return add_segment_rec(root, xl, xr, fid, L, R);
    }

    np add_segment_rec(np c, long long xl, long long xr, int fid, long long l, long long r) {
        if (xl <= l && r <= xr) return add_line(c, fid, l, r);
        Node node = c == -1 ? Node{-1, -1, -1} : pool[c];
        long long m = mid(l, r);
        if (xl < m) node.l = add_segment_rec(node.l, xl, xr, fid, l, m);
        if (xr > m) node.r = add_segment_rec(node.r, xl, xr, fid, m, r);
        return update(c, node);
    }

    np add_line(np c, int fid, long long l, long long r) {
        if (c == -1) return new_node({fid, -1, -1});
        np root = c;
        while (true) {
            Node node = pool[c];
            auto better = [&](long long x) {
                FUNC& f = funcs[fid];
                FUNC& g = funcs[node.fid];
                if constexpr (MINIMIZE) return evaluate(f, x) < evaluate(g, x);
                else return evaluate(f, x) > evaluate(g, x);
            };
            bool left = node.fid == -1 || better(l);
            bool right = node.fid == -1 || better(r - 1);
            if (left == right) {
                if (!left) return root;
                if constexpr (PERSISTENT) return new_node({fid, node.l, node.r});
                pool[c].fid = fid;
                return root;
            }

            long long m = mid(l, r);
            bool win = better(m);
            bool go_right = left == win;
            l = go_right ? m : l;
            r = go_right ? r : m;
            if constexpr (PERSISTENT) {
                if (win) swap(node.fid, fid);
                int& child = go_right ? node.r : node.l;
                child = add_line(child, fid, l, r);
                return update(c, node);
            } else {
                if (win) swap(pool[c].fid, fid);
                int child = go_right ? node.r : node.l;
                if (child == -1) {
                    child = new_node({fid, -1, -1});
                    (go_right ? pool[c].r : pool[c].l) = child;
                    return root;
                }
                c = child;
            }
        }
    }
};
