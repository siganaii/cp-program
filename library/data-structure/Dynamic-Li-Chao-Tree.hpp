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
        int seg = -1;
    };

    struct Segment {
        long long l, r;
        int fid, next = -1;
    };

    vector<Node> pool;
    vector<Segment> segments;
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
        segments.clear();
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

    // (最適値, その値をとる関数の番号)。同値ならどの番号を返すかは保証しない。
    // x を覆う関数がなければ (±INFINTY, -1)。
    pair<T, int> query(np root, long long x) {
        assert(L <= x && x < R);
        long long l = L, r = R;
        pair<T, int> best{MINIMIZE ? INFINTY : -INFINTY, -1};
        auto consider = [&](int fid) {
            T y = evaluate(funcs[fid], x);
            if (best.second == -1 || better(y, best.first)) best = {y, fid};
        };
        while (root != -1) {
            Node node = pool[root];
            long long m = mid(l, r);
            bool right = x >= m;
            root = right ? node.r : node.l;
            l = right ? m : l;
            r = right ? r : m;
            if (node.fid != -1) consider(node.fid);
            for (int i = node.seg; i != -1; i = segments[i].next) {
                const Segment& s = segments[i];
                if ((unsigned long long)x - s.l < (unsigned long long)s.r - s.l) consider(s.fid);
            }
        }
        return best;
    }

private:
    static bool better(const T& a, const T& b) {
        if constexpr (MINIMIZE) return a < b;
        else return a > b;
    }

    bool better_at(int fid, int gid, long long x) {
        return better(evaluate(funcs[fid], x), evaluate(funcs[gid], x));
    }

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
            if (old.fid != node.fid || old.l != node.l || old.r != node.r || old.seg != node.seg)
                return new_node(node);
        } else {
            pool[c] = node;
        }
        return c;
    }

    np add_segment(np root, long long xl, long long xr, int fid) {
        xl = max(xl, L);
        xr = min(xr, R);
        if (xl >= xr) return root;
        return add_segment_rec(root, xl, xr, fid, L, R);
    }

    // [l, r) の両端で fid が gid に勝てなければ、内部でも改善しない。
    bool dominated(int fid, int gid, long long l, long long r) {
        return !better_at(fid, gid, l) && !better_at(fid, gid, r - 1);
    }

    np store_segment(np c, Node node, Segment s) {
        node.seg = (int)segments.size();
        segments.push_back(s);
        return update(c, node);
    }

    np add_segment_rec(np c, long long xl, long long xr, int fid, long long l, long long r) {
        np root = c;
        while (true) {
            if (xl == l && xr == r) {
                c = add_line(c, fid, l, r);
                break;
            }
            Node node = c == -1 ? Node{-1, -1, -1} : pool[c];
            if (node.fid != -1 && dominated(fid, node.fid, xl, xr)) return root;
            if (node.seg == -1) {
                c = store_segment(c, node, {xl, xr, fid});
                break;
            }
            const Segment& s = segments[node.seg];
            if (s.l <= xl && xr <= s.r && dominated(fid, s.fid, xl, xr)) return root;
            if (xl <= s.l && s.r <= xr && dominated(s.fid, fid, s.l, s.r)) {
                if constexpr (PERSISTENT) return store_segment(c, node, {xl, xr, fid, s.next});
                segments[node.seg] = {xl, xr, fid, s.next};
                return root;
            }
            // 上位では 1 本、定義域の 1/4096 以下の区間では最大 4 本をまとめて保持する。
            if ((unsigned long long)r - l <= (((unsigned long long)R - L) >> 12)) {
                int count = 1;
                for (int i = s.next; i != -1; i = segments[i].next) ++count;
                if (count < 4) {
                    c = store_segment(c, node, {xl, xr, fid, node.seg});
                    break;
                }
            }

            long long m = mid(l, r);
            if (xl < m && m < xr) {
                node.l = add_segment_rec(node.l, xl, m, fid, l, m);
                if constexpr (!PERSISTENT) pool[c].l = node.l;
                xl = m;
            }
            bool right = xl >= m;
            if (right) l = m;
            else r = m;
            int& child = right ? node.r : node.l;
            // 非永続で子が既にあれば、親の更新が不要なのでそのまま降りる。
            if (!PERSISTENT && child != -1) {
                c = child;
                continue;
            }
            child = add_segment_rec(child, xl, xr, fid, l, r);
            c = update(c, node);
            break;
        }
        return PERSISTENT || root == -1 ? c : root;
    }

    np add_line(np c, int fid, long long l, long long r) {
        if (c == -1) return new_node({fid, -1, -1});
        np root = c;
        while (true) {
            Node node = pool[c];
            bool left = node.fid == -1 || better_at(fid, node.fid, l);
            bool right = node.fid == -1 || better_at(fid, node.fid, r - 1);
            if (left == right) {
                if (!left) return root;
                if constexpr (PERSISTENT) return new_node({fid, node.l, node.r, node.seg});
                pool[c].fid = fid;
                return root;
            }

            long long m = mid(l, r);
            bool win = better_at(fid, node.fid, m);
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
