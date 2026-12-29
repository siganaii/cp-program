#pragma once

#if defined(__GNUC__) && !defined(__clang__) && !defined(LOCAL)
#pragma GCC push_options
#pragma GCC optimize("O3")
#endif

namespace inner {
template <class T, auto op, auto e, bool Commutative, auto inv, class Lazy>
struct BlockSequenceBase {
protected:
    static constexpr bool has_lazy = !is_void_v<Lazy>;
    static constexpr bool has_inv = !is_same_v<decltype(inv), nullptr_t>;
    static constexpr int B = has_lazy ? (has_inv ? 576 : 512) : 640;
    static constexpr int min_len = has_lazy ? B / 6 : B / 12;
    static_assert(!has_inv || (Commutative && is_invocable_r_v<T, decltype(inv), const T&>));
    vector<vector<T>> pool;
    vector<T> tmp;
    vector<int> free_ids, tag, pos{0}; // tag が負なら ~tag 番の配列を逆に読む。
    vector<T> front_prod, back_prod;
    friend Lazy;
    struct NoLazy {};
    [[no_unique_address]] conditional_t<has_lazy, Lazy, NoLazy> lazy;

    static pair<int, int> locate(const vector<int>& bounds, int p, int q = 0) {
        int i = 0, j = 0;
        for (int len = (int)bounds.size() - 1; len > 1; len -= len / 2) {
            int d = len / 2;
            if (bounds[i + d] <= p) i += d;
            if (bounds[j + d] <= q) j += d;
        }
        return {i, j};
    }
    int index(int i) const { return tag[i] < 0 ? ~tag[i] : tag[i]; }
    int offset(int i, int p) const { return tag[i] < 0 ? pos[i + 1] - 1 - p : p - pos[i]; }
    static void invert(auto first, auto last) {
        int n = (int)(last - first);
        for (int i = 0; i < n / 2; ++i) iter_swap(first + i, first + (n - 1 - i));
    }
    vector<T>& unpack(int i) {
        if constexpr (has_lazy) lazy.push(*this, i);
        auto& v = pool[index(i)];
        if (tag[i] < 0) {
            invert(v.begin(), v.end());
            tag[i] = ~tag[i];
        }
        return v;
    }
    static T fold(const vector<T>& v, int l, int r, T res = e()) {
        if constexpr (has_inv && !is_arithmetic_v<T> && is_trivially_copyable_v<T> && sizeof(T) <= 8) {
            T a[8] = {res, e(), e(), e(), e(), e(), e(), e()};
            for (; r - l >= 8; l += 8)
                for (int j = 0; j < 8; ++j) a[j] = op(a[j], v[l + j]);
            for (int i = 4; i; i /= 2)
                for (int j = 0; j < i; ++j) a[j] = op(a[j], a[j + i]);
            res = a[0];
        } else {
            for (; r - l >= 8; l += 8)
                for (int j = 0; j < 8; ++j) res = op(res, v[l + j]);
        }
        for (; l < r; ++l) res = op(res, v[l]);
        return res;
    }
    static void reflect_range(int& l, int& r, int n) {
        swap(l, r);
        l = n - l;
        r = n - r;
    }
    T part(int i, int l, int r) const {
        int k = index(i);
        const auto& v = pool[k];
        int n = (int)v.size();
        if (l == 0 && r == n) return front_prod[i];
        T res = e();
        if (tag[i] < 0) {
            if constexpr (!Commutative) {
                for (int p = n - l; p > n - r; ) res = op(res, v[--p]);
                if constexpr (has_lazy) lazy.reflect(k, res, r - l);
                return res;
            }
            reflect_range(l, r, n);
        }
        bool complement = has_inv && r - l > n / 2 && (l == 0 || r == n);
        if (complement) {
            if (l) r = l, l = 0;
            else l = r, r = n;
        }
        if constexpr (has_lazy) res = lazy.part(v, k, l, r);
        else res = fold(v, l, r);
        if constexpr (has_inv) if (complement) return op(front_prod[i], inv(res));
        return res;
    }
    void pull(int i) {
        const auto& v = pool[index(i)];
        front_prod[i] = fold(v, 0, (int)v.size());
        if constexpr (!Commutative) {
            T x = e();
            for (auto it = v.rbegin(); it != v.rend(); ++it) x = op(x, *it);
            back_prod[i] = x;
            if (tag[i] < 0) iter_swap(front_prod.begin() + i, back_prod.begin() + i);
        }
    }
    void shift(int i, int d) {
        int n = (int)pos.size();
        for (; n - i >= 8; i += 8)
            for (int j = 0; j < 8; ++j) pos[i + j] += d;
        for (; i < n; ++i) pos[i] += d;
    }
    void open(int i, int end) {
        int k = (int)pool.size();
        if (free_ids.empty()) {
            pool.emplace_back();
            if constexpr (has_lazy) lazy.add_block();
        } else {
            k = free_ids.back();
            free_ids.pop_back();
        }
        tag.insert(tag.begin() + i, k);
        pos.insert(pos.begin() + i + 1, end);
        front_prod.insert(front_prod.begin() + i, e());
        if constexpr (!Commutative) back_prod.insert(back_prod.begin() + i, e());
    }
    void close(int i) {
        int k = index(i);
        pool[k].clear();
        free_ids.push_back(k);
        tag.erase(tag.begin() + i);
        pos.erase(pos.begin() + i + 1);
        front_prod.erase(front_prod.begin() + i);
        if constexpr (has_lazy) lazy.remove_block(k);
        if constexpr (!Commutative) back_prod.erase(back_prod.begin() + i);
    }
    // 小さなブロックは隣と結合し、B を超えたら二分する。
    void fix(int i) {
        int len = pos[i + 1] - pos[i];
        if (len <= B && (len >= min_len || tag.size() == 1)) return pull(i);
        int n = (int)tag.size();
        if (len < min_len) {
            if (i) --i;
            if constexpr (has_lazy) {
                lazy.expose(*this, i);
                lazy.expose(*this, i + 1);
            }
            auto& a = unpack(i);
            auto& b = unpack(i + 1);
            a.insert(a.end(), b.begin(), b.end());
            pos[i + 1] = pos[i + 2];
            close(i + 1);
        }
        len = pos[i + 1] - pos[i];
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
        if constexpr (has_lazy) lazy.resize_group(*this, i, (int)tag.size() - n);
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
        mirror(tag.data() + l, r - l, ~0u); // ~0u - x == ~x
        if constexpr (Commutative) invert(front_prod.begin() + l, front_prod.begin() + r);
        else swap_ranges(front_prod.begin() + l, front_prod.begin() + r, back_prod.rend() - r);
    }
    void reverse_blocks(int i, int j, unsigned sum, bool aligned) {
        mirror(pos.data() + i + 1, j - i, sum);
        if (aligned) flip_blocks(i, j + 1);
        else flip_blocks(i + 1, j);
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
        int n = (int)a.size(), width = has_lazy ? 320 : B * 3 / 4;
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
        int i = locate(pos, p).first;
        int k = index(i), j = offset(i, p);
        T x = pool[k][j];
        if constexpr (has_lazy) lazy.reflect_point(i, k, j, x);
        return x;
    }
    void set(int p, T x) {
        assert(0 <= p && p < size());
        int i = locate(pos, p).first;
        if constexpr (has_lazy) {
            lazy.expose(*this, i);
            lazy.push(*this, i);
        }
        auto& v = pool[index(i)];
        int k = offset(i, p);
        if constexpr (has_inv) front_prod[i] = op(op(front_prod[i], inv(v[k])), x);
        v[k] = x;
        if constexpr (!has_inv) pull(i);
    }
    // 0 <= p <= size()。位置 p の直前に挿入。p == size() なら末尾。
    void insert(int p, T x) {
        assert(0 <= p && p <= size());
        if (empty()) open(0, 0);
        int i = p == size() ? (int)tag.size() - 1 : locate(pos, p).first;
        int k = tag[i] < 0 ? pos[i + 1] - p : p - pos[i];
        if constexpr (has_lazy) lazy.before_insert(*this, i, k);
        auto& v = pool[index(i)];
        v.insert(v.begin() + k, x);
        shift(i + 1, 1);
        if (Commutative && (int)v.size() <= B) front_prod[i] = op(front_prod[i], x);
        else fix(i);
    }
    // 0 <= p < size()。位置 p の要素を削除。
    void erase(int p) {
        assert(0 <= p && p < size());
        int i = locate(pos, p).first;
        int id = index(i), k = offset(i, p);
        auto& v = pool[id];
        if constexpr (has_lazy) lazy.before_erase(*this, i, k);
        else if constexpr (has_inv) front_prod[i] = op(front_prod[i], inv(v[k]));
        v.erase(v.begin() + k);
        shift(i + 1, -1);
        if (empty()) {
            if constexpr (has_lazy) lazy.clear_groups();
            close(i);
        } else if (!has_inv || ((int)v.size() < min_len && tag.size() > 1)) fix(i);
    }
private:
    T prod_blocks(int i, int j, int l, int r) const {
        if (i == j) return part(i, l - pos[i], r - pos[i]);
        T left = fold(front_prod, i + 1, j, part(i, l - pos[i], pos[i + 1] - pos[i]));
        return op(left, part(j, 0, r - pos[j]));
    }
public:
    // 0 <= l <= r <= size()。[l, r) の左からの積。空区間なら単位元。
    T prod(int l, int r) const {
        assert(0 <= l && l <= r && r <= size());
        if (l == r) return e();
        auto [i, j] = locate(pos, l, r - 1);
        if constexpr (has_lazy) return lazy.prod(*this, i, j, l, r);
        else return prod_blocks(i, j, l, r);
    }
    T all_prod() const {
        if constexpr (has_lazy) if (lazy.grouped()) return prod(0, size());
        return fold(front_prod, 0, (int)front_prod.size());
    }
    // 0 <= l <= r <= size()。[l, r) を反転する。
    void reverse(int l, int r) {
        assert(0 <= l && l <= r && r <= size());
        if (r - l <= 1) return;
        auto [i, j] = locate(pos, l, r - 1);
        auto& a = pool[index(i)];
        if (i == j) {
            if constexpr (has_lazy) lazy.before_reverse(*this, i);
            int start = tag[i] < 0 ? pos[i + 1] - r : l - pos[i];
            invert(a.begin() + start, a.begin() + start + (r - l));
            if constexpr (!Commutative) pull(i);
            return;
        }
        int x = l - pos[i], y = pos[j + 1] - r;
        bool aligned = !x && !y;
        if constexpr (has_lazy) lazy.reverse_blocks(*this, i, j, unsigned(l) + r, aligned);
        else reverse_blocks(i, j, unsigned(l) + r, aligned);
        if (aligned) return;
        if constexpr (has_lazy) {
            lazy.push(*this, i);
            lazy.push(*this, j);
        }
        auto& b = pool[index(j)];
        int u = (int)a.size() - x, v = (int)b.size() - y;
        if (tag[i] >= 0 && tag[j] >= 0) swap_reversed(i, a, x, b, v);
        else if (tag[i] < 0 && tag[j] < 0) swap_reversed(j, b, y, a, u);
        else if (tag[i] >= 0) swap_tails(a, x, b, y);
        else {
            swap_tails(b, v, a, u);
            swap(tag[i], tag[j]);
            tag[i] = ~tag[i];
            tag[j] = ~tag[j];
        }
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

#if defined(__GNUC__) && !defined(__clang__) && !defined(LOCAL)
#pragma GCC pop_options
#endif

// 区間反転と挿入・削除ができる数列。要素数は int に収まること。
// T は要素と区間積の型。
// op は結合的、e() は単位元。op, e, inv は関数やキャプチャなしラムダを直接指定する。
// op が可換なら第4テンプレート引数に true を指定できる（既定は false）。
// 可換群なら第5テンプレート引数に op(x, inv(x)) == e() を満たす逆元関数 inv を指定できる。
// inv 指定時は補区間や両端のブロックの積を含め、中間計算でも op と inv が定義されていること。
template <class T, auto op, auto e, bool Commutative = false, auto inv = nullptr>
using ReversibleBlockSequence = inner::BlockSequenceBase<T, op, e, Commutative, inv, void>;
