#pragma once
// 格納できる値は 0 <= x < 2^LOG。LOG は T の値ビット数以下。
template <typename T,int LOG = 30,typename D = int>
struct BinaryTrie {
    using bound_type = conditional_t<is_signed_v<T>, T, optional<T>>;
    static_assert(0 <= LOG && LOG <= numeric_limits<T>::digits,
        "LOG must fit in the value bits of T");
    struct Node {
        D cnt = 0;
        int ch[2] = {-1, -1};
    };
    vector<Node> ns;
    BinaryTrie() : ns(1) {}
    D size() const { return ns[0].cnt; }
    bool empty() const { return size() == 0; }
    void clear() { ns.assign(1, Node{}); }
    T operator[](D k) const { return kth_element(k, 0); }
    // 検索時の xor_add は [0, 2^LOG)。各値を XOR した後の順序・値を用いる。
    // 0 <= k < size()。昇順で 0 始まりの k 番目の値を返す。
    T kth_element(D k, T xor_add = 0) const {
        assert(0 <= k && k < size() && in_range(xor_add));
        int idx = 0;
        T val = 0;
        for(int i = LOG - 1;i >= 0;i--) {
            T c = xor_add >> i & 1;
            int low_ch = ns[idx].ch[c];
            D low_cnt = (low_ch >= 0 ? ns[low_ch].cnt : 0);
            if (k < low_cnt) {
                idx = low_ch;
            } else {
                k -= low_cnt;
                idx = ns[idx].ch[c ^ 1];
                val ^= T(1) << i;
            }
            assert(idx >= 0);
        }
        return val;
    }
    // 重複を許す。更新後の各要素の個数は非負、総数は D に収まること。
    void add(T val, D cnt = 1) {
        assert(in_range(val));
        if (cnt == 0) return;
        int idx = 0;
        for (int i = LOG - 1; i >= 0; --i) {
            ns[idx].cnt += cnt;
            assert(ns[idx].cnt >= 0);
            idx = ensure_child(idx, val >> i & 1);
        }
        ns[idx].cnt += cnt;
        assert(ns[idx].cnt >= 0);
    }

    // 未登録の場合だけ挿入し、挿入できたら true。
    bool insert(T val) {
        assert(in_range(val));
        int path[LOG + 1];
        trace(val, path, true);
        if (ns[path[LOG]].cnt) return false;
        for (int idx : path) ++ns[idx].cnt;
        return true;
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
        int idx = 0;
        for (int i = LOG - 1; i >= 0; --i) {
            idx = ns[idx].ch[val >> i & 1];
            if (!live(idx)) return 0;
        }
        return ns[idx].cnt;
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
    T min_element(T xor_add = 0) const { return kth_element(0, xor_add); }
    T max_element(T xor_add = 0) const { return kth_element(size() - 1, xor_add); }

    // XOR 後の値のうち x 以下の最大値、x 以上の最小値。x は範囲外でもよい。
    // 符号付きなら T で返し、存在しなければ -1。
    // 符号なしなら optional<T> で返し、存在しなければ nullopt。
    bound_type prev(T x, T xor_add = 0) const { return bound(x, xor_add, true); }
    bound_type next(T x, T xor_add = 0) const { return bound(x, xor_add, false); }

private:
    bool live(int idx) const { return idx >= 0 && ns[idx].cnt != 0; }

    int ensure_child(int idx, int b) {
        int child = ns[idx].ch[b];
        if (child < 0) {
            child = (int)ns.size();
            ns.emplace_back();
            ns[idx].ch[b] = child;
        }
        return child;
    }

    bool trace(T val, int* path, bool create) {
        int idx = path[0] = 0;
        for (int i = LOG - 1; i >= 0; --i) {
            int b = val >> i & 1;
            idx = create ? ensure_child(idx, b) : ns[idx].ch[b];
            if (!create && !live(idx)) return false;
            path[LOG - i] = idx;
        }
        return true;
    }

    // c == 0 は全削除。
    D remove(T val, D c) {
        int path[LOG + 1];
        if (!in_range(val) || !trace(val, path, false)) return 0;
        D cnt = ns[path[LOG]].cnt;
        if (c > cnt) return 0;
        if (c == 0) c = cnt;
        for (int idx : path) ns[idx].cnt -= c;
        return c;
    }

    D rank(T val, T mask, bool inclusive) const {
        assert(in_range(mask));
        if (val < 0) return 0;
        if (!in_range(val)) return size();
        int idx = 0;
        D cnt = 0;
        for (int i = LOG - 1; i >= 0; --i) {
            int b = val >> i & 1, c = mask >> i & 1;
            int low = ns[idx].ch[c];
            if (b && low >= 0) cnt += ns[low].cnt;
            idx = ns[idx].ch[b ^ c];
            if (!live(idx)) return cnt;
        }
        return inclusive ? cnt + ns[idx].cnt : cnt;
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
        int idx = 0, other = -1, split = 0;
        for (int i = LOG - 1; i >= 0; --i) {
            int b = x >> i & 1, dir = b ^ (mask >> i & 1);
            int sibling = ns[idx].ch[dir ^ 1];
            if (b == rev && live(sibling)) {
                other = sibling;
                split = i;
            }
            idx = ns[idx].ch[dir];
            if (!live(idx)) break;
        }
        if (live(idx)) return x;
        if (other < 0) return not_found();

        T val = (x >> split) ^ 1;
        for (int i = split - 1; i >= 0; --i) {
            int b = rev, c = mask >> i & 1;
            if (!live(ns[other].ch[b ^ c])) b ^= 1;
            other = ns[other].ch[b ^ c];
            val = (val << 1) | b;
        }
        return val;
    }

    static bool in_range(T val) {
        if (val < 0) return false;
        using U = make_unsigned_t<T>;
        if constexpr (LOG == numeric_limits<U>::digits) return true;
        else return U(val) < (U(1) << LOG);
    }
};
