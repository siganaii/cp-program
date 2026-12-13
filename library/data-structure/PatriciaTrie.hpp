#pragma once

// 非負整数の多重集合。キーと xor_add は [0, 2^LOG)、総要素数は D に収まること。
// 各操作は O(LOG + 1)（vector の拡張は償却）。異なるキー数の最大値を M として
// 領域は O(M + 1)。ノード番号 2M - 2 は int に収まること。
template <class T, int LOG = numeric_limits<T>::digits, class D = int>
struct PatriciaTrie {
    static_assert(is_integral_v<T> && !is_same_v<T, bool>);
    static_assert(0 <= LOG && LOG <= numeric_limits<T>::digits);
    using U = make_unsigned_t<T>;
    using bound_type = conditional_t<is_signed_v<T>, T, optional<T>>;

private:
    struct Node {
        T key; // 葉では値そのもの。内部では上位の共通部分だけが有効。
        D cnt;
        int width, child; // width == 0 なら葉。それ以外は bit (width - 1) で分岐。

        int diff(T x) const { return bit_width(U(key ^ x)); }
        int bit(T x) const { return (U(x) >> (width - 1)) & 1; }
    };
    vector<Node> tr{Node{}};
    int free_head = 0;

    static bool in_range(T x) {
        return x >= 0 && bit_width(U(x)) <= LOG;
    }

    // 左右の子を連続した 2 ノードとして確保・再利用する。
    int alloc_pair() {
        if (free_head) {
            int p = free_head;
            free_head = tr[p].child;
            return p;
        }
        int p = (int)tr.size();
        tr.resize(tr.size() + 2);
        return p;
    }

    // x の葉、または共通部分が初めて一致しないノードまでの経路。
    int trace(T x, int* path) const {
        int d = 0, i = 0;
        path[0] = 0;
        if constexpr (LOG == 0) return 0;
        while (tr[i].width && tr[i].diff(x) <= tr[i].width) {
            i = tr[i].child + tr[i].bit(x);
            path[++d] = i;
        }
        return d;
    }

    bool put(T x, D c, bool unique) {
        assert(in_range(x) && c > 0);
        if (empty()) {
            tr[0] = {x, c, 0, 0};
            return true;
        }
        int path[LOG + 1];
        int d = trace(x, path), i = path[d];
        int w = tr[i].diff(x);
        if (w == 0 && unique) return false;
        assert(c <= numeric_limits<D>::max() - size());
        if (w) {
            int p = alloc_pair();
            Node parent{x, tr[i].cnt, w, p};
            int b = parent.bit(x);
            tr[p + b] = {x, c, 0, 0};
            tr[p + (b ^ 1)] = tr[i];
            tr[i] = parent;
        }
        for (int j = 0; j <= d; ++j) tr[path[j]].cnt += c;
        return true;
    }

    D remove(T x, D c, bool all) {
        int path[LOG + 1];
        int d = trace(x, path), i = path[d];
        if (tr[i].width || tr[i].key != x) return 0;
        if (all) c = tr[i].cnt;
        if (c == 0 || c > tr[i].cnt) return 0;
        for (int j = 0; j <= d; ++j) tr[path[j]].cnt -= c;
        if (tr[i].cnt == 0 && d > 0) {
            int parent = path[d - 1], p = tr[parent].child;
            int sibling = i == p ? p + 1 : p;
            tr[parent] = tr[sibling];
            tr[p].child = free_head;
            free_head = p;
        }
        return c;
    }

    D rank(T x, T mask, bool inclusive) const {
        assert(in_range(mask));
        D ans = 0;
        int i = 0;
        T target = x ^ mask;
        while (true) {
            const Node& v = tr[i];
            if (!v.width || v.diff(target) > v.width) {
                T y = v.key ^ mask;
                if (y < x || (inclusive && y == x)) ans += v.cnt;
                return ans;
            }
            if (v.bit(x)) ans += tr[v.child + v.bit(mask)].cnt;
            i = v.child + v.bit(target);
        }
    }

    T extreme(int i, T mask, bool largest) const {
        while (tr[i].width) i = tr[i].child + (tr[i].bit(mask) ^ largest);
        return tr[i].key ^ mask;
    }

    static constexpr bound_type not_found() {
        if constexpr (is_signed_v<T>) return -1;
        else return nullopt;
    }

    bound_type bound(T x, T mask, bool rev) const {
        assert(in_range(mask));
        if (empty()) return not_found();
        int i = 0, other = -1;
        T target = x ^ mask;
        while (tr[i].width && tr[i].diff(target) <= tr[i].width) {
            const Node& v = tr[i];
            int b = v.bit(target);
            if (v.bit(x) == rev) other = v.child + (b ^ 1);
            i = v.child + b;
        }
        T y = tr[i].key ^ mask;
        if (rev ? y > x : y < x) i = other;
        if (i < 0) return not_found();
        return extreme(i, mask, rev);
    }

public:
    D size() const { return tr[0].cnt; }
    bool empty() const { return size() == 0; }
    // m は異なるキーの個数。
    void reserve(int m) {
        assert(m >= 0 && m <= numeric_limits<int>::max() / 2 + 1);
        if (m) tr.reserve(size_t(m) * 2 - 1);
    }
    void clear() {
        tr.resize(1);
        tr[0] = {};
        free_head = 0;
    }

    // 未登録の場合だけ挿入し、挿入できたら true。
    bool insert(T x) { return put(x, 1, true); }
    // c >= 0。重複を許して c 個追加する。
    void add(T x, D c = 1) {
        assert(c >= 0);
        if (c) put(x, c, false);
    }
    // c >= 0。c 個に満たないときは変更せず false。
    bool erase(T x, D c = 1) {
        assert(c >= 0);
        return c == 0 || remove(x, c, false) != 0;
    }
    // 全て削除して削除数を返す。
    D erase_all(T x) { return remove(x, 0, true); }

    D count(T x) const {
        int i = 0;
        while (tr[i].width) i = tr[i].child + tr[i].bit(x);
        return tr[i].key == x ? tr[i].cnt : 0;
    }
    bool contains(T x) const { return count(x) != 0; }

    // 以下の検索は各キー y を y ^ xor_add に置き換えた多重集合に対して行う。
    // x 未満、x 以下の要素数。x はキーの範囲外でもよい。
    D lower_bound(T x, T xor_add = 0) const { return rank(x, xor_add, false); }
    D upper_bound(T x, T xor_add = 0) const { return rank(x, xor_add, true); }
    // [l, r) の要素数。
    D count(T l, T r, T xor_add = 0) const {
        assert(l <= r);
        return lower_bound(r, xor_add) - lower_bound(l, xor_add);
    }

    // 0 <= k < size()。昇順で 0 始まりの k 番目の XOR 後の値。
    T kth_element(D k, T xor_add = 0) const {
        assert(0 <= k && k < size() && in_range(xor_add));
        int i = 0;
        while (tr[i].width) {
            const Node& v = tr[i];
            int b = v.bit(xor_add);
            D cnt = tr[v.child + b].cnt;
            if (k >= cnt) {
                k -= cnt;
                b ^= 1;
            }
            i = v.child + b;
        }
        return tr[i].key ^ xor_add;
    }
    T operator[](D k) const { return kth_element(k); }
    // 空でないこと。XOR 後の最小値、最大値。
    T min_element(T xor_add = 0) const {
        assert(!empty() && in_range(xor_add));
        return extreme(0, xor_add, false);
    }
    T max_element(T xor_add = 0) const {
        assert(!empty() && in_range(xor_add));
        return extreme(0, xor_add, true);
    }
    // XOR 後の値のうち x 以下の最大値、x 以上の最小値。
    // 符号付きなら T で返し、存在しなければ -1。
    // 符号なしなら optional<T> で返し、存在しなければ nullopt。
    bound_type prev(T x, T xor_add = 0) const { return bound(x, xor_add, true); }
    bound_type next(T x, T xor_add = 0) const { return bound(x, xor_add, false); }
};
