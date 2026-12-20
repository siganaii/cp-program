#pragma once

// 更新端点で分かれた区間の開始位置をキーにした Patricia Trie。長さ N >= 0。
// init(l, r) は初期状態の [l, r) の積。init(l, r) == op(init(l, m), init(m, r))。
// op は非可換でもよい。作用は op に分配でき、composition(f, g) は g の後に f を適用する合成。
// 区間数 M <= 2^30。葉 M 個、内部節点 max(0, M-1) 個。取得・境界探索では分割しない。
// 各操作 O(log(N+1))（vector 拡張は償却）。all_prod は O(1)。
template <class S, S (*op)(S, S), S (*e)(), class F,
    S (*mapping)(F, S), F (*composition)(F, F), F (*id)(),
    auto init, class Index = long long>
struct dynamic_lazy_segtree {
private:
    static_assert(is_same_v<Index, int> || is_same_v<Index, long long>);
    struct Node {
        Index key; // 葉の開始位置、または右部分木の最小キー。
        int link; // 左の子の添字（葉は 0）。未伝播の作用があればビット反転して保持。
        S val;
        F tag;
        int child() const { return link < 0 ? ~link : link; }
        S mapped(S x) const { return link < 0 ? mapping(tag, x) : x; }
        void apply(const F& f) {
            val = mapping(f, val);
            defer(f);
        }
        void defer(const F& f) {
            if (link < 0) tag = composition(f, tag);
            else {
                tag = f;
                link = ~link;
            }
        }
    };
    vector<Node> t;
    Index n;

    void push(int k) {
        if (t[k].link >= 0) return;
        int c = t[k].link = ~t[k].link;
        t[c].apply(t[k].tag);
        t[c + 1].apply(t[k].tag);
    }
    void pull(int k) {
        int c = t[k].link;
        t[k].val = op(t[c].val, t[c + 1].val);
    }
    void rotate(int k, Index a, int c, Index m, bool right) {
        // 高い分岐を根に上げ、内側の 2 部分木だけを再結合する。
        int s = c + right;
        push(s);
        int p = t[s].link, inner = p + !right;
        Index split = t[s].key;
        t[s] = t[inner];
        t[inner].key = m;
        t[inner].link = c;
        t[k].key = split;
        t[k].link = p;
        join(inner, right ? a : split);
    }
    // 最上位の相違ビットで左右に分かれるよう、隣接する 2 本の Trie を結合する。
    void join(int k, Index a) {
        int c = t[k].link;
        Index m = t[k].key, l = t[c].key, r = t[c + 1].key;
        // 昇順の 3 キーでは隣接する 2 組の最上位相違ビットは異なる。
        bool right = (m ^ r) > (a ^ m);
        if (right || (a ^ l) > (l ^ m)) [[unlikely]] {
            rotate(k, a, c, m, right);
        }
        pull(k);
    }
    void branch(int k, Index split, const Node& left, const Node& right) {
        assert(t.size() < (1U << 31) - 1);
        int c = int(t.size());
        t.push_back(left);
        t.push_back(right);
        t[k].key = split;
        t[k].link = c;
    }
    template <bool Set>
    using Change = conditional_t<Set, S, F>;
    template <bool Set>
    static void change(Node& v, const Change<Set>& x) {
        if constexpr (Set) {
            v.val = x;
            v.link = 0;
        } else v.apply(x);
    }
    // [a, b) のうち左端側なら [p, b)、右端側なら [a, p) を更新する。
    // 分岐ビットは降りるたびに小さくなるので、経路長は添字のビット数以下。
    template <bool Left>
    struct Path {
        int k;
        Index a, b, p;
        struct Entry { int parent; Index start; };
        Entry stack[numeric_limits<Index>::digits];
        int len = 0;

        Path(int i, Index lo, Index hi, Index pos) : k(i), a(lo), b(hi), p(pos) {}
        bool step(Node* v, const F& x) {
            Node& u = v[k];
            int c = u.child();
            if (!c || p == (Left ? a : b)) return false;
            Index m = u.key;
            bool right = Left ? p >= m : p > m;
            Node& other = v[c + !right];
            if (u.link < 0) {
                u.link = c;
                if (right != Left) other.apply(composition(x, u.tag));
                else other.apply(u.tag);
                // 部分更新する子の val は帰りに作り直す。境界が一致する場合だけ今必要。
                if (p == m) v[c + right].apply(u.tag);
                else v[c + right].defer(u.tag);
            } else if (right != Left) other.apply(x);
            stack[len++] = {k, a};
            k = c + right;
            if (right) a = m;
            else b = m;
            return true;
        }
    };
    template <bool Left>
    void unwind(Path<Left>& path, const F& x) {
        edit<false>(path.k, path.a, path.b, Left ? path.p : path.a, Left ? path.b : path.p, x);
        while (path.len) {
            auto [k, a] = path.stack[--path.len];
            Index old = t[k].key;
            join(k, a);
            // 分岐位置が変わらなければ、祖先の分岐も変わらない。
            if (t[k].key == old) break;
        }
        while (path.len) pull(path.stack[--path.len].parent);
    }
    template <bool Set>
    void edit(int k, Index a, Index b, Index l, Index r, const Change<Set>& x) {
        if (a == l && b == r) {
            change<Set>(t[k], x);
            return;
        }
        int c = t[k].child();
        if (!c) {
            Node old = t[k];
            auto piece = [&](Index lo, Index hi) {
                return Node{lo, old.link, old.mapped(init(lo, hi)), old.tag};
            };
            Node mid = piece(l, r);
            change<Set>(mid, x);
            if (l == a) branch(k, r, mid, piece(r, b));
            else if (r == b) branch(k, l, piece(a, l), mid);
            else {
                branch(k, l, piece(a, l), mid);
                int j = t[k].link + 1;
                branch(j, r, mid, piece(r, b));
                pull(j);
                join(k, a);
                return;
            }
            pull(k);
            return;
        }
        Index m = t[k].key;
        push(k);
        if (r <= m) edit<Set>(c, a, m, l, r, x);
        else if (l >= m) edit<Set>(c + 1, m, b, l, r, x);
        else if constexpr (!Set) {
            Path<true> left(c, a, m, l);
            Path<false> right(c + 1, m, b, r);
            Node* v = t.data();
            while (left.step(v, x) && right.step(v, x)) {}
            while (left.step(v, x)) {}
            while (right.step(v, x)) {}
            // ここから先は葉の分割で t が再確保され得るため、節点番号だけを使う。
            unwind(left, x);
            unwind(right, x);
        }
        join(k, a);
    }
    // 取得では木に書き戻さず、祖先の作用を上から合成しながら兄弟の積を集める。
    template <bool Left>
    struct Fold {
        int k;
        Index a, b, p;
        S acc = e();
        F up = id();
        bool pending = false;
        S mapped(S x) const { return pending ? mapping(up, x) : x; }
        void add(S x) { acc = Left ? op(mapped(x), acc) : op(acc, mapped(x)); }
        bool step(const Node* v) {
            const auto& u = v[k];
            int c = u.child();
            if (!c || p == (Left ? a : b)) return false;
            if (u.link < 0) {
                up = pending ? composition(up, u.tag) : u.tag;
                pending = true;
            }
            bool right = Left ? p >= u.key : p > u.key;
            if (right != Left) add(v[c + Left].val);
            if (right) a = u.key;
            else b = u.key;
            k = c + right;
            return true;
        }
        S finish(const Node* v) {
            if (p == (Left ? a : b)) add(v[k].val);
            else add(v[k].mapped(Left ? init(p, b) : init(a, p)));
            return acc;
        }
    };
    S query_edges(int c, Index a, Index m, Index b, Index l, Index r) const {
        const Node* v = t.data();
        Fold<true> x{c, a, m, l};
        Fold<false> y{c + 1, m, b, r};
        while (x.step(v) && y.step(v)) {}
        while (x.step(v)) {}
        while (y.step(v)) {}
        return op(x.finish(v), y.finish(v));
    }
    S query(int k, Index a, Index b, Index l, Index r) const {
        const auto& v = t[k];
        if (l == a && r == b) return v.val;
        int c = v.child();
        if (!c) return v.mapped(init(l, r));
        Index m = v.key;
        if (r <= m) return v.mapped(query(c, a, m, l, r));
        if (l >= m) return v.mapped(query(c + 1, m, b, l, r));
        return v.mapped(query_edges(c, a, m, b, l, r));
    }
    // pos から進めるだけ進む。大きな葉の内部で止まるときだけ二分探索する。
    template <bool Right, class G>
    bool search(int k, Index a, Index b, Index& pos, S& acc, F up, G& g) const {
        const auto& v = t[k];
        bool whole = pos == (Right ? a : b);
        auto append = [&](S x) { return Right ? op(acc, x) : op(x, acc); };
        if (whole || !v.child()) {
            S x = whole ? v.val : v.mapped(Right ? init(pos, b) : init(a, pos));
            S next = append(mapping(up, x));
            if (g(next)) {
                pos = Right ? b : a;
                acc = next;
                return true;
            }
        }
        if (v.link < 0) up = composition(up, v.tag);
        if (!v.child()) {
            Index lo = 0, hi = Right ? b - pos : pos - a;
            while (hi - lo > 1) {
                Index mid = lo + (hi - lo) / 2;
                S x = Right ? init(pos, pos + mid) : init(pos - mid, pos);
                if (g(append(mapping(up, x)))) lo = mid;
                else hi = mid;
            }
            pos += Right ? lo : -lo;
            return false;
        }
        int c = v.child();
        Index m = v.key;
        if constexpr (Right) {
            if (pos < m && !search<true>(c, a, m, pos, acc, up, g)) return false;
            return search<true>(c + 1, m, b, pos, acc, up, g);
        } else {
            if (pos > m && !search<false>(c + 1, m, b, pos, acc, up, g)) return false;
            return search<false>(c, a, m, pos, acc, up, g);
        }
    }

public:
    explicit dynamic_lazy_segtree(Index size = 0) : n(size) {
        assert(n >= 0);
        if (n) t.push_back({0, 0, init(0, n), id()});
    }
    // m は更新後の区間数の見積もり。区間更新 Q 回なら 2Q+1 で十分。
    void reserve_nodes(size_t m) {
        m = min(m, size_t(n));
        assert(m <= (1U << 30));
        if (m) t.reserve(2 * m - 1);
    }
    // 現在の葉の数。空の木なら 0。
    int node_count() const { return int((t.size() + 1) / 2); }
    void set(Index p, S x) {
        assert(0 <= p && p < n);
        edit<true>(0, 0, n, p, p + 1, x);
    }
    S get(Index p) const {
        assert(0 <= p && p < n);
        return query(0, 0, n, p, p + 1);
    }
    void apply(Index p, F f) {
        assert(0 <= p && p < n);
        edit<false>(0, 0, n, p, p + 1, f);
    }
    // [l, r) に f を適用する。空区間では何もしない。
    void apply(Index l, Index r, F f) {
        assert(0 <= l && l <= r && r <= n);
        if (l < r) edit<false>(0, 0, n, l, r, f);
    }
    // [l, r) の左からの積。空区間なら e()。
    S prod(Index l, Index r) const {
        assert(0 <= l && l <= r && r <= n);
        return l == r ? e() : query(0, 0, n, l, r);
    }
    S all_prod() const { return n ? t[0].val : e(); }

    // g(e()) は true、区間を広げて一度 false になれば以降も false とする。
    // g(prod(l, r)) が true となる最大の r。境界探索は O(log(N+1))。
    template <class G>
    Index max_right(Index l, G g) const {
        assert(0 <= l && l <= n && g(e()));
        S acc = e();
        if (l < n) search<true>(0, 0, n, l, acc, id(), g);
        return l;
    }
    // 同じ条件の下で g(prod(l, r)) が true となる最小の l。
    template <class G>
    Index min_left(Index r, G g) const {
        assert(0 <= r && r <= n && g(e()));
        S acc = e();
        if (r > 0) search<false>(0, 0, n, r, acc, id(), g);
        return r;
    }
};
