#pragma once

namespace inner {
template <class T, auto op, auto e, bool Commutative, auto inv, class Action>
struct BlockSequenceBase {
protected:
    static constexpr int B = 640, min_len = B / 12;
    static constexpr bool has_inv = !is_same_v<decltype(inv), nullptr_t>;
    static_assert(!has_inv || (Commutative && is_invocable_r_v<T, decltype(inv), const T&>));
    vector<vector<T>> pool;
    vector<T> tmp;
    vector<int> free_ids, tag, pos{0}; // tag が負なら ~tag 番の配列を逆に読む。
    vector<T> front_prod, back_prod;
    static constexpr bool has_lazy = !is_void_v<Action>;
    struct NoLazy {};
    [[no_unique_address]] conditional_t<has_lazy, vector<Action>, NoLazy> lazy;

    void reflect(int i, T& x, int len) const {
        if constexpr (has_lazy) {
            if (lazy[i].pending) x = Action::map(lazy[i].f, x, len);
        }
    }
    void push(int i) {
        if constexpr (has_lazy) lazy[i].push(pool[index(i)]);
    }

    pair<int, int> locate(int p, int q = 0) const {
        int i = 0, j = 0;
        for (int len = (int)tag.size(); len > 1; len -= len / 2) {
            int d = len / 2;
            if (pos[i + d] <= p) i += d;
            if (pos[j + d] <= q) j += d;
        }
        return {i, j};
    }
    int index(int i) const { return tag[i] < 0 ? ~tag[i] : tag[i]; }
    int offset(int i, int p) const { return tag[i] < 0 ? pos[i + 1] - 1 - p : p - pos[i]; }
    static void invert(auto first, auto last) {
        while (first < last && first < --last) iter_swap(first++, last);
    }
    vector<T>& unpack(int i) {
        push(i);
        auto& v = pool[index(i)];
        if (tag[i] < 0) {
            invert(v.begin(), v.end());
            tag[i] = ~tag[i];
        }
        return v;
    }
    // 左からの演算順を保ち、8 要素ずつまとめて処理する。
    static void fold(T& res, const vector<T>& v, int l, int r) {
        for (; r - l >= 8; l += 8)
            for (int j = 0; j < 8; ++j) res = op(res, v[l + j]);
        for (; l < r; ++l) res = op(res, v[l]);
    }
    T part(int i, int l, int r) const {
        const auto& v = pool[index(i)];
        int n = (int)v.size();
        if (l == 0 && r == n) return front_prod[i];
        T res = e();
        if (tag[i] < 0) {
            if constexpr (!Commutative) {
                for (int p = n - l; p > n - r; ) res = op(res, v[--p]);
                reflect(i, res, r - l);
                return res;
            }
            swap(l, r);
            l = n - l;
            r = n - r;
        }
        if constexpr (has_inv) {
            if (r - l > n / 2 && (l == 0 || r == n)) {
                int a = l ? 0 : r, b = l ? l : n;
                fold(res, v, a, b);
                reflect(i, res, b - a);
                return op(front_prod[i], inv(res));
            }
        }
        fold(res, v, l, r);
        reflect(i, res, r - l);
        return res;
    }
    void pull(int i) {
        const auto& v = pool[index(i)];
        T x = e();
        fold(x, v, 0, (int)v.size());
        front_prod[i] = x;
        if constexpr (!Commutative) {
            x = e();
            for (auto it = v.rbegin(); it != v.rend(); ++it) x = op(x, *it);
            back_prod[i] = x;
            if (tag[i] < 0) iter_swap(front_prod.begin() + i, back_prod.begin() + i);
        }
    }
    void open(int i, int end) {
        int k = (int)pool.size();
        if (free_ids.empty()) pool.emplace_back();
        else {
            k = free_ids.back();
            free_ids.pop_back();
        }
        tag.insert(tag.begin() + i, k);
        pos.insert(pos.begin() + i + 1, end);
        front_prod.insert(front_prod.begin() + i, e());
        if constexpr (has_lazy) lazy.emplace(lazy.begin() + i);
        if constexpr (!Commutative) back_prod.insert(back_prod.begin() + i, e());
    }
    void close(int i) {
        int k = index(i);
        pool[k].clear();
        free_ids.push_back(k);
        tag.erase(tag.begin() + i);
        pos.erase(pos.begin() + i + 1);
        front_prod.erase(front_prod.begin() + i);
        if constexpr (has_lazy) lazy.erase(lazy.begin() + i);
        if constexpr (!Commutative) back_prod.erase(back_prod.begin() + i);
    }
    // 小さなブロックは隣と結合し、B を超えたら二分する。
    void fix(int i) {
        if (pos[i + 1] - pos[i] < min_len && tag.size() > 1) {
            if (i) --i;
            auto& a = unpack(i);
            auto& b = unpack(i + 1);
            a.insert(a.end(), b.begin(), b.end());
            pos[i + 1] = pos[i + 2];
            close(i + 1);
        }
        int len = pos[i + 1] - pos[i];
        if (len > B) {
            open(i + 1, pos[i + 1]);
            pos[i + 1] = pos[i] + len / 2;
            auto& a = unpack(i);
            auto& b = pool[tag[i + 1]];
            b.assign(a.begin() + len / 2, a.end());
            a.erase(a.begin() + len / 2, a.end());
            pull(i + 1);
        }
        pull(i);
    }
    // 反転区間内のブロック境界 p を l + r - p に移す。
    static void mirror(int* a, int n, unsigned sum) {
        for (int i = 0; i < n / 2; ++i) {
            int x = a[i];
            a[i] = sum - a[n - 1 - i];
            a[n - 1 - i] = sum - x;
        }
        if (n & 1) a[n / 2] = sum - a[n / 2];
    }
    void flip_blocks(int l, int r) {
        int n = r - l;
        if constexpr (has_lazy) invert(lazy.begin() + l, lazy.begin() + r);
        for (int i = 0; i < n / 2; ++i) {
            int x = tag[l + i];
            tag[l + i] = ~tag[r - 1 - i];
            tag[r - 1 - i] = ~x;
            iter_swap(front_prod.begin() + (l + i), front_prod.begin() + (r - 1 - i));
        }
        if (n & 1) tag[l + n / 2] = ~tag[l + n / 2];
        if constexpr (!Commutative) {
            invert(back_prod.begin() + l, back_prod.begin() + r);
            swap_ranges(front_prod.begin() + l, front_prod.begin() + r, back_prod.begin() + l);
        }
    }
    // a[x..] と b[y..] を交換する。
    void swap_tails(vector<T>& a, int x, vector<T>& b, int y) {
        int n = (int)a.size() - x, m = (int)b.size() - y;
        swap_ranges(a.begin() + x, a.begin() + (x + min(n, m)), b.begin() + y);
        if (n < m) {
            a.insert(a.end(), b.begin() + (y + n), b.end());
            b.erase(b.begin() + (y + n), b.end());
        } else if (n > m) {
            b.insert(b.end(), a.begin() + (x + m), a.end());
            a.erase(a.begin() + (x + m), a.end());
        }
    }
    // a[x..] と b[..y) を反転しながら交換する。
    void swap_reversed(int i, vector<T>& a, int x, vector<T>& b, int y) {
        tmp.assign(a.rbegin(), a.rend() - x);
        tmp.insert(tmp.end(), b.begin() + y, b.end());
        // 長い方の接頭辞を残し、短い方だけを逆順に追記する。
        if (x < y) {
            a.swap(b);
            swap(x, y);
            tag[i] = ~tag[i];
        }
        a.erase(a.begin() + x, a.end());
        a.insert(a.end(), b.rend() - y, b.rend());
        b.swap(tmp);
    }
public:
    explicit BlockSequenceBase(const vector<T>& a) {
        int n = (int)a.size(), width = B * 3 / 4;
        int count = n ? (n - 1) / width + 1 : 0;
        for (int i = 0; i < count; ++i) {
            open(i, (long long)n * (i + 1) / count);
            pool[i].assign(a.begin() + pos[i], a.begin() + pos[i + 1]);
            pull(i);
        }
    }
    int size() const { return pos.back(); }
    bool empty() const { return size() == 0; }
    // 0 <= p < size()。
    T get(int p) const {
        assert(0 <= p && p < size());
        int i = locate(p).first;
        T x = pool[index(i)][offset(i, p)];
        reflect(i, x, 1);
        return x;
    }
    void set(int p, T x) {
        assert(0 <= p && p < size());
        int i = locate(p).first;
        push(i);
        pool[index(i)][offset(i, p)] = x;
        pull(i);
    }
    // 0 <= p <= size()。位置 p の直前に挿入。p == size() なら末尾。
    void insert(int p, T x) {
        assert(0 <= p && p <= size());
        if (empty()) open(0, 0);
        int i = p == size() ? (int)tag.size() - 1 : locate(p).first;
        push(i);
        auto& v = pool[index(i)];
        int k = tag[i] < 0 ? pos[i + 1] - p : p - pos[i];
        v.insert(v.begin() + k, x);
        for (int j = i + 1; j < (int)pos.size(); ++j) ++pos[j];
        fix(i);
    }
    // 0 <= p < size()。位置 p の要素を削除。
    void erase(int p) {
        assert(0 <= p && p < size());
        int i = locate(p).first;
        push(i);
        auto& v = pool[index(i)];
        v.erase(v.begin() + offset(i, p));
        for (int j = i + 1; j < (int)pos.size(); ++j) --pos[j];
        if (empty()) close(i);
        else fix(i);
    }
    // 0 <= l <= r <= size()。[l, r) の左からの積。空区間なら単位元。
    T prod(int l, int r) const {
        assert(0 <= l && l <= r && r <= size());
        if (l == r) return e();
        auto [i, j] = locate(l, r - 1);
        if (i == j) return part(i, l - pos[i], r - pos[i]);
        T res = l == pos[i] ? front_prod[i] : part(i, l - pos[i], pos[i + 1] - pos[i]);
        fold(res, front_prod, i + 1, j);
        return op(res, r == pos[j + 1] ? front_prod[j] : part(j, 0, r - pos[j]));
    }
    T all_prod() const {
        T res = e();
        fold(res, front_prod, 0, (int)front_prod.size());
        return res;
    }
    // 0 <= l <= r <= size()。[l, r) を反転する。
    void reverse(int l, int r) {
        assert(0 <= l && l <= r && r <= size());
        if (r - l <= 1) return;
        auto [i, j] = locate(l, r - 1);
        auto& a = pool[index(i)];
        if (i == j) {
            if constexpr (!Commutative) push(i);
            int start = tag[i] < 0 ? pos[i + 1] - r : l - pos[i];
            invert(a.begin() + start, a.begin() + start + (r - l));
            if constexpr (!Commutative) pull(i);
            return;
        }
        mirror(pos.data() + i + 1, j - i, unsigned(l) + r);
        int x = l - pos[i], y = pos[j + 1] - r;
        if (!x && !y) return flip_blocks(i, j + 1);
        push(i);
        push(j);
        auto& b = pool[index(j)];
        int u = (int)a.size() - x, v = (int)b.size() - y;
        if (tag[i] >= 0 && tag[j] >= 0) swap_reversed(i, a, x, b, v);
        else if (tag[i] < 0 && tag[j] < 0) swap_reversed(j, b, y, a, u);
        else if (tag[i] >= 0) swap_tails(a, x, b, y);
        else {
            swap_tails(b, v, a, u);
            int t = tag[i];
            tag[i] = ~tag[j];
            tag[j] = ~t;
        }
        flip_blocks(i + 1, j);
        if constexpr (has_inv) {
            int left = x + v, right = y + u;
            if (min(left, right) >= min_len && max(left, right) <= B) {
                T total = op(front_prod[i], front_prod[j]);
                if (left > right) swap(i, j);
                pull(i);
                front_prod[j] = op(total, inv(front_prod[i]));
                return;
            }
        }
        fix(j);
        fix(i);
    }
};
}

// 区間反転と挿入・削除ができる数列。要素数は int に収まること。
// T は要素と区間積の型。
// op は結合的、e() は単位元。op, e, inv は関数やキャプチャなしラムダを直接指定する。
// op が可換なら第4テンプレート引数に true を指定できる（既定は false）。
// 可換群なら第5テンプレート引数に op(x, inv(x)) == e() を満たす逆元関数 inv を指定できる。
// inv 指定時は補区間や両端のブロックの積を含め、中間計算でも op と inv が定義されていること。
template <class T, auto op, auto e, bool Commutative = false, auto inv = nullptr>
using ReversibleBlockSequence = inner::BlockSequenceBase<T, op, e, Commutative, inv, void>;
