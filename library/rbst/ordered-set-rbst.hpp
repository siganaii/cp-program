#pragma once
#include "library/rbst/rbst-base.hpp"

/// Compare 順の順位付き集合。部分木のサイズに応じた確率で結合する。
/// insert は重複なし、add は重複あり。要素数は int に収まること。
/// 1 要素につき 1 ノード。検索・1 要素の更新・分割・結合は期待 O(log N)。
/// 同じ型の木で共有し、初回の挿入から 4096 ノードずつ確保。clear 後も再利用し、最後の木の破棄で解放する。
/// 区間集約を使う場合は結合的な op と単位元を返す e を指定する。各キーを decltype(e()) に変換して集約する。
/// 区間和を使う例は OrderedSetRBST<int, plus<long long>{}, [] { return 0LL; }> s;
template<class T, auto op = nullptr, auto e = nullptr, class Compare = less<T>>
class OrderedSetRBST {
    static constexpr bool aggregate = !is_same_v<decltype(op), nullptr_t>;
    static_assert(aggregate == !is_same_v<decltype(e), nullptr_t>);
    struct Empty {};
    static auto lift(const T& x) {
        if constexpr (aggregate) return decltype(e())(x);
        else return Empty{};
    }
    using S = decltype(lift(declval<const T&>()));

    struct Node {
        Node *l = nullptr, *r = nullptr;
        T key;
        int cnt = 1;
        [[no_unique_address]] S acc;
        explicit Node(const T& x) : key(x), acc(lift(x)) {}
        Node(const Node& t) : key(t.key), cnt(t.cnt), acc(t.acc) {}
        ~Node() { delete l; delete r; }

        static void* operator new(size_t) { return Pool::allocate(); }
        static void operator delete(void* p) noexcept { Pool::recycle(p); }
    };

    struct Pool {
        static constexpr int capacity = 4096;
        struct Block {
            Block* prev;
            explicit Block(Block* p) : prev(p) {}
            alignas(Node) unsigned char slots[capacity][sizeof(Node)];
        };
        struct Free { Free* next; };
        inline static Block* blocks = nullptr;
        inline static Free* head = nullptr;
        inline static int used = capacity;
        inline static size_t owners = 0;

        Pool() { ++owners; }
        Pool(const Pool&) = delete;
        ~Pool() {
            if (--owners) return;
            while (blocks) delete exchange(blocks, blocks->prev);
            head = nullptr;
            used = capacity;
        }
        static void* allocate() {
            if (head) return exchange(head, head->next);
            if (used == capacity) {
                blocks = new Block(blocks);
                used = 0;
            }
            return blocks->slots[used++];
        }
        static void recycle(void* p) noexcept { head = ::new (p) Free{head}; }
    };
    [[no_unique_address]] Pool pool;

    static int len(Node* t) { return t ? t->cnt : 0; }

    struct Tree final : RBSTBase<Node> {
        // 新しい要素を n 個の部分木の根にする確率は 1/(n+1)。
        static bool promote(int n) { return (RBSTBase<Node>::rng() * (n + 1ULL) >> 32) == 0; }
        void push(Node*) override {}
        Node* update(Node* t) override {
            t->cnt = len(t->l) + 1 + len(t->r);
            if constexpr (aggregate) {
                t->acc = lift(t->key);
                if (t->l) t->acc = op(t->l->acc, t->acc);
                if (t->r) t->acc = op(t->acc, t->r->acc);
            }
            return t;
        }
    } tree;

    [[no_unique_address]] Compare cmp;
    Node* root = nullptr;

    static Node* clone(Node* t) {
        if (!t) return nullptr;
        auto u = make_unique<Node>(*t);
        u->l = clone(t->l);
        u->r = clone(t->r);
        return u.release();
    }

    struct Path {
        static constexpr int limit = 64;
        Node* v[limit];
        int n, pos; // pos は挿入時は x 以下の末尾、削除時は x 以上の先頭の位置。
        bool right(int i) const { return i + 1 == n ? pos == i : v[i]->r == v[i + 1]; }
        Node*& link(Node*& root, int i) const {
            if (!i) return root;
            return right(i - 1) ? v[i - 1]->r : v[i - 1]->l;
        }
    };

    // 配列に収まらない場合は順位による分割・結合に切り替える。
    template<bool upper>
    bool find_path(const T& x, Path& path) const {
        int n = 0, pos = -1;
        for (Node* t = root; t; ) {
            if (n == Path::limit) return false;
            path.v[n] = t;
            bool right = upper ? !cmp(x, t->key) : cmp(t->key, x);
            pos = right == upper ? n : pos;
            t = right ? t->r : t->l;
            ++n;
        }
        path.n = n;
        path.pos = pos;
        return true;
    }

    template<bool upper>
    pair<int, Node*> bound(const T& x) const {
        int k = 0;
        Node* candidate = nullptr;
        for (Node* t = root; t; ) {
            bool right = upper ? !cmp(x, t->key) : cmp(t->key, x);
            if (right) k += len(t->l) + 1;
            if (right == upper) candidate = t;
            t = right ? t->r : t->l;
        }
        return {k, candidate};
    }

    template<bool unique>
    bool insert_impl(const T& x, int c) {
        Path path;
        if (c > 1 || !find_path<true>(x, path)) {
            if (unique && contains(x)) return false;
            int k = upper_bound(x);
            Node* block = c == 1 ? new Node(x) : tree.build(vector<T>(c, x));
            auto [l, r] = tree.split(root, k);
            root = tree.merge(tree.merge(l, block), r);
            return true;
        }
        if (unique && path.pos >= 0 && !cmp(path.v[path.pos]->key, x)) return false;
        Node* p = new Node(x);
        int i = 0;
        for (; i < path.n && !tree.promote(path.v[i]->cnt); ++i) {
            if constexpr (!aggregate) ++path.v[i]->cnt;
        }
        for (int j = path.n - 1; j >= i; --j) {
            Node* t = path.v[j];
            bool right = path.right(j);
            Node*& child = right ? t->r : t->l;
            Node*& mid = right ? p->l : p->r;
            child = mid;
            mid = tree.update(t);
        }
        path.link(root, i) = tree.update(p);
        if constexpr (aggregate) {
            while (i--) tree.update(path.v[i]);
        }
        return true;
    }

    void erase_range(int l, int r) {
        auto [a, bc] = tree.split(root, l);
        auto [b, c] = tree.split(bc, r - l);
        delete b;
        root = tree.merge(a, c);
    }

    static S fold(Node* t, int l, int r) {
        if (l == r) return e();
        if (l == 0 && r == t->cnt) return t->acc;
        int k = len(t->l);
        if (r <= k) return fold(t->l, l, r);
        if (k < l) return fold(t->r, l - k - 1, r - k - 1);
        S res = lift(t->key);
        if (l < k) res = op(fold(t->l, l, k), res);
        if (k + 1 < r) res = op(res, fold(t->r, 0, r - k - 1));
        return res;
    }

public:
    explicit OrderedSetRBST(Compare comp = Compare()) : cmp(comp) {}
    OrderedSetRBST(const OrderedSetRBST& s) : cmp(s.cmp), root(clone(s.root)) {}
    OrderedSetRBST(OrderedSetRBST&& s) noexcept(is_nothrow_move_constructible_v<Compare>)
        : cmp(static_cast<Compare&&>(s.cmp)), root(exchange(s.root, nullptr)) {}
    OrderedSetRBST& operator=(OrderedSetRBST s) {
        swap(cmp, s.cmp);
        swap(root, s.root);
        return *this;
    }
    ~OrderedSetRBST() { delete root; }

    /// 重複を含む総要素数を返す。
    int size() const { return len(root); }
    bool empty() const { return !root; }
    void clear() { delete root; root = nullptr; }

    /// Compare でソート済みの列から重複を残して O(N) で構築。元の要素は破棄する。
    void build_sorted(const vector<T>& v) {
        assert(is_sorted(v.begin(), v.end(), cmp));
        clear();
        root = tree.build(v);
    }

    /// Compare 順で x 未満の要素数を返す。重複を含む。
    int lower_bound(const T& x) const { return bound<false>(x).first; }
    /// Compare 順で x 以下の要素数を返す。重複を含む。
    int upper_bound(const T& x) const { return bound<true>(x).first; }
    /// x と同値の要素数を返す。
    int count(const T& x) const { return upper_bound(x) - lower_bound(x); }
    bool contains(const T& x) const {
        Node* t = bound<false>(x).second;
        return t && !cmp(x, t->key);
    }

    /// 未登録なら挿入し true。同値のキーが既にあれば変更せず false。
    bool insert(const T& x) { return insert_impl<true>(x, 1); }
    /// 同値のキーの末尾に c 個追加する。c >= 0、期待 O(log N + c)。
    void add(const T& x, int c = 1) {
        assert(c >= 0);
        if (c) insert_impl<false>(x, c);
    }
    /// 同値のキーを先頭から c 個削除。足りなければ変更せず false。c >= 0。
    bool erase(const T& x, int c = 1) {
        assert(c >= 0);
        if (!c) return true;
        Path path;
        if (c == 1 && find_path<false>(x, path)) {
            int i = path.pos;
            if (i < 0 || cmp(x, path.v[i]->key)) return false;
            Node* p = path.v[i];
            path.link(root, i) = tree.merge(p->l, p->r);
            p->l = p->r = nullptr;
            delete p;
            while (i--) {
                if constexpr (aggregate) tree.update(path.v[i]);
                else --path.v[i]->cnt;
            }
            return true;
        }
        int k = lower_bound(x);
        if (upper_bound(x) - k < c) return false;
        erase_range(k, k + c);
        return true;
    }
    /// 全て削除し、削除数を返す。c 個の削除は期待 O(log N + c)。
    int erase_all(const T& x) {
        int l = lower_bound(x), r = upper_bound(x);
        if (l < r) erase_range(l, r);
        return r - l;
    }

    /// 0 <= k < size()。0 始まりの k 番目。参照先を削除すると無効。
    const T& kth_element(int k) const {
        assert(0 <= k && k < size());
        Node* t = root;
        while (true) {
            int l = len(t->l);
            if (k == l) return t->key;
            t = k < l ? t->l : t->r;
            if (k > l) k -= l + 1;
        }
    }
    /// 0 始まりの k 番目を返す。0 <= k < size()。
    const T& operator[](int k) const { return kth_element(k); }
    /// Compare 順で最初の要素を返す。空でないこと。
    const T& min_element() const { return kth_element(0); }
    /// Compare 順で最後の要素を返す。空でないこと。
    const T& max_element() const { return kth_element(size() - 1); }

    using bound_type = conditional_t<is_integral_v<T> && is_signed_v<T>, T, optional<T>>;
    static bound_type not_found() {
        if constexpr (is_same_v<bound_type, T>) return -1;
        else return nullopt;
    }
    /// Compare 順で x 以下の最後の要素を返す。該当なしなら none を返す。
    /// 符号付き整数は既定値 -1（負数と区別するなら別の番兵を指定）。他は optional<T> で既定値 nullopt。
    bound_type prev(const T& x, bound_type none = not_found()) const {
        Node* t = bound<true>(x).second;
        return t ? bound_type(t->key) : none;
    }
    /// Compare 順で x 以上の最初の要素を返す。該当なしなら none を返す。
    /// 符号付き整数は既定値 -1（負数と区別するなら別の番兵を指定）。他は optional<T> で既定値 nullopt。
    bound_type next(const T& x, bound_type none = not_found()) const {
        Node* t = bound<false>(x).second;
        return t ? bound_type(t->key) : none;
    }

    /// 順位 [l, r) を Compare 順に集約。0 <= l <= r <= size()。空区間は e()。
    S prod(int l, int r) const requires (aggregate) {
        assert(0 <= l && l <= r && r <= size());
        return fold(root, l, r);
    }
    /// 全体を Compare 順に集約する。空なら e()。
    S all_prod() const requires (aggregate) { return root ? root->acc : e(); }

    /// 先頭 k 個を残し、残りを別の木に移して返す。0 <= k <= size()。
    OrderedSetRBST split(int k) {
        assert(0 <= k && k <= size());
        OrderedSetRBST suffix(cmp);
        auto [l, r] = tree.split(root, k);
        root = l;
        suffix.root = r;
        return suffix;
    }
    /// 同じ順序で、左の最大値 <= 右の最小値が前提。結合後は rhs が空になる。
    void merge(OrderedSetRBST& rhs) {
        assert(this != &rhs);
        assert(empty() || rhs.empty() || !cmp(rhs.min_element(), max_element()));
        root = tree.merge(root, rhs.root);
        rhs.root = nullptr;
    }
};
