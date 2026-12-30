#pragma once
// 格納できる値は 0 <= x < 2^LOG。LOG は T の値ビット数以下。
template <typename T, int LOG = 30, typename D = int>
struct BinaryTrie {
    using bound_type = conditional_t<is_signed_v<T>, T, optional<T>>;
    static_assert(0 <= LOG && LOG <= numeric_limits<T>::digits,
        "LOG must fit in the value bits of T");
    // 上位の完全二分木は cnt のみ使用。下位は共通経路を圧縮し、同時に存在する
    // 異なるキー数の最大値 M に対して追加ノード数は O(M)。
    struct Node {
        D cnt = 0;
        int child = 0; // 圧縮部分では左右の子を連続して確保。0 なら葉。
        T key = 0; // 葉では値、内部では右部分木の範囲の下端。最下位の 1 が分岐ビット。
        T bit() const { return key & -key; }
        int dir(T x) const { return (x & bit()) != 0; }
        // 分岐ビットより上の共通部分が一致するか。
        bool matches(T x) const { return ((x ^ key) >> 1) < bit(); }
    };
    vector<Node> ns;
    // 根だけで開始し、キー数と分布に応じて完全二分木を拡張する。
    // 拡張時は O(M) かかるが、更新は償却 O(LOG + 1)。clear で根だけに戻る。
    // ノード番号は int に収まること。
    BinaryTrie() : ns(1) {}
    // n は同時に存在する異なるキー数の見積もり。超えても自動拡張する。
    void reserve(int n) {
        assert(n >= 0);
        if (!n) return;
        // 完全二分木の葉が B 個のとき、全体で最大 2(B+n)-3 ノード。
        // 8B-1 ノードで次の段を追加できるのは B <= n/3 の場合だけ。
        size_t leaves = base + 1;
        if (n >= initial_keys) leaves = max(leaves, 2 * bit_floor(size_t(n) / 3));
        ns.reserve(2 * (leaves + n) - 3);
    }
    D size() const { return ns[0].cnt; }
    bool empty() const { return size() == 0; }
    void clear() {
        ns.assign(1, Node{});
        base = free_head = 0;
        height = LOG;
        grow_at = initial_growth;
    }
    T operator[](D k) const { return kth_element(k, 0); }
    // 検索時の xor_add は [0, 2^LOG)。各値を XOR した後の順序・値を用いる。
    // 0 <= k < size()。昇順で 0 始まりの k 番目の値を返す。
    T kth_element(D k, T xor_add = 0) const {
        assert(0 <= k && k < size() && in_range(xor_add));
        int idx = 0, i = LOG;
        auto select_child = [&](int p, int b) {
            D cnt = ns[p + b].cnt;
            bool right = k >= cnt;
            k -= right ? cnt : D(0);
            return p + (b ^ right);
        };
        while (idx < base) idx = select_child(idx * 2 + 1, xor_add >> --i & 1);
        while (ns[idx].child) idx = select_child(ns[idx].child, ns[idx].dir(xor_add));
        return ns[idx].key ^ xor_add;
    }
    // 重複を許す。更新後の各要素の個数は非負、総数は D に収まること。
    void add(T val, D cnt = 1) {
        assert(in_range(val));
        if (cnt) put(val, cnt, false);
    }

    // 未登録の場合だけ挿入し、挿入できたら true。
    bool insert(T val) {
        assert(in_range(val));
        return put(val, 1, true);
    }
    // c >= 0。c 個に満たないときは変更せず false。
    bool erase(T val, D c = 1) {
        assert(c >= 0);
        return c == 0 || remove(val, c) != 0;
    }
    // 全て削除して削除数を返す。
    D erase_all(T val) { return remove(val, 0); }

    D count(T val) const {
        if (!in_range(val)) return 0;
        int idx = subtree(val);
        while (ns[idx].child) idx = ns[idx].child + ns[idx].dir(val);
        return ns[idx].key == val ? ns[idx].cnt : 0;
    }
    bool contains(T val) const { return count(val) != 0; }

    // XOR 後の値が val 未満、val 以下の要素数。val は範囲外でもよい。
    D lower_bound(T val, T xor_add = 0) const { return rank(val, xor_add, false); }
    D upper_bound(T val, T xor_add = 0) const { return rank(val, xor_add, true); }
    // [L, R) の要素数。
    D count(T L, T R, T xor_add = 0) const {
        assert(L <= R);
        return lower_bound(R, xor_add) - lower_bound(L, xor_add);
    }
    // 空でないこと。XOR 後の最小値、最大値。
    T min_element(T xor_add = 0) const {
        assert(!empty() && in_range(xor_add));
        return best(xor_add, false);
    }
    T max_element(T xor_add = 0) const {
        assert(!empty() && in_range(xor_add));
        return best(xor_add, true);
    }

    // XOR 後の値のうち x 以下の最大値、x 以上の最小値。x は範囲外でもよい。
    // 符号付きなら T で返し、存在しなければ -1。
    // 符号なしなら optional<T> で返し、存在しなければ nullopt。
    bound_type prev(T x, T xor_add = 0) const { return bound(x, xor_add, true); }
    bound_type next(T x, T xor_add = 0) const { return bound(x, xor_add, false); }

private:
    int base = 0, height = LOG, free_head = 0;
    static constexpr int initial_keys = 256;
    static constexpr size_t initial_growth = 2 * initial_keys - 1;
    size_t grow_at = initial_growth;

    void release_pair(int p) {
        ns[p].child = free_head;
        free_head = p;
    }

    // 空きペアがないときに限り、圧縮部分の先頭に完全二分木の次の 1 段を挿入する。
    void grow_prefix() {
        int start = base * 2 + 1, extra = start + 1;
        T bit = T(1) << (height - 1);
        int splits = 0;
        for (int j = base; j < start; ++j)
            splits += ns[j].child && ns[j].bit() == bit;
        // 上位ビットが偏っているときは、ノード数が倍になるまで再判定しない。
        if (2 * splits < base + 1 || ns.size() + extra > numeric_limits<int>::max()) {
            grow_at = ns.size() * 2;
            return;
        }
        int n = int(ns.size());
        ns.resize(n + extra);
        // 圧縮部分の番号を一律 extra だけずらす。上位のノードは添字で子を求める。
        move_backward(ns.begin() + start, ns.begin() + n, ns.end());
        for (int j = start + extra; j < n + extra; ++j)
            if (ns[j].child) ns[j].child += extra;
        for (int j = base; j < start; ++j) {
            Node& v = ns[j];
            int p = 2 * j + 1;
            if (v.child) v.child += extra;
            if (v.child && v.bit() == bit) {
                int old = v.child;
                ns[p] = ns[old];
                ns[p + 1] = ns[old + 1];
                release_pair(old);
            } else {
                int b = (v.key & bit) != 0;
                ns[p + b] = v;
                ns[p + (b ^ 1)] = {};
            }
            v.child = 0;
        }
        base = start;
        --height;
        // 次の 1 段の追加量を現在のノード数の約 1/4 以内に抑える。
        grow_at = max(initial_growth, 8 * size_t(base + 1) - 1);
    }

    int subtree(T val, bool rev = false) const {
        if (!base) return 0;
        int prefix = int(val >> height);
        return base + (rev ? base - prefix : prefix);
    }

    // 上位の完全二分木で idx から h 段上にある祖先の兄弟。1 始まりの添字で計算する。
    static int sibling(int idx, int h) {
        return (((idx + 1) >> h) ^ 1) - 1;
    }

    int trace(T val, int* path) const {
        int d = 0, idx = path[0] = subtree(val);
        while (ns[idx].child && ns[idx].matches(val)) {
            idx = ns[idx].child + ns[idx].dir(val);
            path[++d] = idx;
        }
        return d;
    }

    void update(const int* path, int d, D delta) {
        for (int j = 0; j <= d; ++j) ns[path[j]].cnt += delta;
        for (int idx = path[0]; idx; ) {
            idx = (idx - 1) >> 1;
            ns[idx].cnt += delta;
        }
        // 最後の 1 個が消えたら兄弟を親に繰り上げ、子のペアを再利用する。
        if (d && !ns[path[d]].cnt) {
            int parent = path[d - 1], p = ns[parent].child;
            ns[parent] = ns[p + (path[d] == p)];
            release_pair(p);
        }
    }

    int alloc_pair() {
        if (free_head) {
            int p = free_head;
            free_head = ns[p].child;
            return p;
        }
        int p = int(ns.size());
        ns.resize(ns.size() + 2);
        return p;
    }

    bool put(T val, D cnt, bool unique) {
        if (ns.size() >= grow_at && !free_head && height) grow_prefix();
        int path[LOG + 1];
        int d = trace(val, path), idx = path[d];
        assert(cnt >= 0 || (ns[idx].key == val && cnt >= -ns[idx].cnt));
        if (!ns[idx].cnt) ns[idx].key = val;
        else if (ns[idx].key == val) {
            if (unique) return false;
        } else {
            // 共通部分が初めて異なるビットで、既存の部分木と新しい葉に分岐させる。
            T bit = bit_floor(make_unsigned_t<T>(ns[idx].key ^ val));
            int p = alloc_pair(), b = (val & bit) != 0;
            ns[p + (b ^ 1)] = ns[idx];
            ns[p + b] = {cnt, 0, val};
            ns[idx].key = (val & -bit) | bit;
            ns[idx].child = p;
        }
        update(path, d, cnt);
        return true;
    }

    // c == 0 は全削除。
    D remove(T val, D c) {
        if (!in_range(val)) return 0;
        int path[LOG + 1];
        int d = trace(val, path), idx = path[d];
        if (ns[idx].key != val || c > ns[idx].cnt) return 0;
        if (c == 0) c = ns[idx].cnt;
        update(path, d, -c);
        return c;
    }

    D rank(T val, T mask, bool inclusive) const {
        assert(in_range(mask));
        if (val < 0) return 0;
        if (!in_range(val)) return size();
        T target = val ^ mask;
        int idx = subtree(target);
        D cnt = 0;
        // val の上位ビットのうち 1 の位置だけ、XOR 後に小さくなる兄弟部分木を足す。
        if (base) {
            for (unsigned bits = val >> height; bits; bits &= bits - 1)
                cnt += ns[sibling(idx, __builtin_ctz(bits))].cnt;
        }
        while (ns[idx].child && ns[idx].matches(target)) {
            const Node& v = ns[idx];
            if (v.dir(val)) cnt += ns[v.child + v.dir(mask)].cnt;
            idx = v.child + v.dir(target);
        }
        T y = ns[idx].key ^ mask;
        if (y < val || (inclusive && y == val)) cnt += ns[idx].cnt;
        return cnt;
    }

    T best(T mask, bool rev) const {
        // 上位ビットが最適な部分木から、空なら最初の空でない祖先まで戻る。
        int idx = subtree(mask, rev), i = height;
        while (!ns[idx].cnt) {
            idx = (idx - 1) >> 1;
            ++i;
        }
        return extreme(idx, i, mask, rev);
    }

    T extreme(int idx, int i, T mask, bool rev) const {
        while (idx < base) {
            int b = (mask >> --i & 1) ^ rev;
            int p = idx * 2 + 1;
            idx = p + (b ^ (ns[p + b].cnt == 0));
        }
        while (ns[idx].child) idx = ns[idx].child + (ns[idx].dir(mask) ^ rev);
        return ns[idx].key ^ mask;
    }

    static constexpr bound_type not_found() {
        if constexpr (is_signed_v<T>) return -1;
        else return nullopt;
    }

    bound_type bound(T x, T mask, bool rev) const {
        assert(in_range(mask));
        if (empty()) return not_found();
        if (x < 0) return rev ? not_found() : min_element(mask);
        if (!in_range(x)) return rev ? max_element(mask) : not_found();
        // x と同じ経路をたどり、条件を満たす最も深い兄弟部分木を覚える。
        T target = x ^ mask;
        int start = subtree(target), idx = start, other = -1;
        while (ns[idx].child && ns[idx].matches(target)) {
            const Node& v = ns[idx];
            int dir = v.dir(target);
            if (v.dir(x) == rev) other = v.child + (dir ^ 1);
            idx = v.child + dir;
        }
        T y = ns[idx].key ^ mask;
        if (!ns[idx].cnt || (rev ? y > x : y < x)) idx = other;
        if (idx >= 0) return extreme(idx, height, mask, rev);
        // 同じ上位ビットの候補がなければ、条件を満たす近い兄弟から探す。
        if (base) {
            unsigned bits = unsigned(x >> height) ^ (rev ? 0 : base);
            for (; bits; bits &= bits - 1) {
                int h = __builtin_ctz(bits);
                int p = sibling(start, h);
                if (ns[p].cnt) return extreme(p, height + h, mask, rev);
            }
        }
        return not_found();
    }

    static bool in_range(T val) {
        if (val < 0) return false;
        using U = make_unsigned_t<T>;
        if constexpr (LOG == numeric_limits<U>::digits) return true;
        else return U(val) < (U(1) << LOG);
    }
};
