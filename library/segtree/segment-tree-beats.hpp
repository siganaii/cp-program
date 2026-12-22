#pragma once
// 0 <= l <= r <= n <= 2^30。すべて半開区間 [l, r) に作用する。
// 要素・区間和・遅延加算は伝播中も long long に収まること。
// 構築・空間 O(n)、chmin / chmax は償却 O(log^2 n)、他は O(log n)。
struct segtree_beats {
private:
    using i64 = long long;
    static constexpr i64 inf = numeric_limits<i64>::max(), neg_inf = numeric_limits<i64>::lowest();
    struct alignas(64) Node {
        i64 mn, mx, mn2, mx2, sum, add;
        int nmin, nmax;
        // cut != 0 のとき、先頭 |cut| 個と残りがそれぞれ一様。正なら昇順。
        int cut;
        bool pending; // 加算以外の更新が未伝播

        // 一様な区間と、値が 1 回だけ切り替わる区間の両端。
        i64 first() const { return cut > 0 ? mn : mx; }
        i64 last() const { return cut > 0 ? mx : mn; }
        void assign(i64 x, int len) {
            *this = {x, x, inf, neg_inf, x * len, 0, len, len, 0, true};
        }
        void split(i64 x, i64 y, int m, int len) {
            if (m <= 0 || x == y) return assign(y, len);
            if (m >= len) return assign(x, len);
            i64 total = (__int128)x * m + (__int128)y * (len - m);
            if (x < y) *this = {x, y, y, x, total, 0, m, len - m, m, true};
            else *this = {y, x, x, y, total, 0, len - m, m, -m, true};
        }
        void shift(i64 x, int len) {
            if (mn == mx) return assign(mn + x, len);
            mn += x;
            mx += x;
            mn2 += x;
            mx2 += x;
            sum += (__int128)x * len;
            if (!cut) add += x;
        }
        // 値が 2 種類に絞られた区間。元の並びと未伝播の加算は変わらない。
        void set_two(i64 lo, i64 hi, int cnt, int len) {
            mn = mx2 = lo;
            mx = mn2 = hi;
            nmin = cnt;
            nmax = len - cnt;
            sum = (__int128)lo * nmin + (__int128)hi * nmax;
            pending = true;
        }
        void lower_max(i64 x) {
            sum += ((__int128)x - mx) * nmax;
            if (mn2 == mx) mn2 = x;
            mx = x;
            pending = true;
        }
        void raise_min(i64 x) {
            sum += ((__int128)x - mn) * nmin;
            if (mx2 == mn) mx2 = x;
            mn = x;
            pending = true;
        }
        void clamp(i64 lo, i64 hi, int len) {
            if (mx > hi) {
                if (mn >= hi) return assign(hi, len);
                lower_max(hi);
            }
            if (mn < lo) {
                if (mx <= lo) return assign(lo, len);
                raise_min(lo);
            }
        }
        void clamp_pair(i64 lo, i64 hi, int len) {
            if (mx <= lo) return assign(lo, len);
            if (mn >= hi) return assign(hi, len);
            // 元の最小値だけが lo に残るか、元の最大値だけが hi に残る。
            set_two(lo, hi, mn2 >= hi ? nmin : len - nmax, len);
        }
    };
    int n;
    vector<Node> d;

    // 構築時か push の直後に呼ぶので、親の遅延情報は空。
    void pull(int k, int right) {
        Node& p = d[k];
        const Node &a = d[k + 1], &b = d[right];
        p.sum = a.sum + b.sum;
        p.mn = min(a.mn, b.mn);
        p.mx = max(a.mx, b.mx);
        p.nmin = (a.mn == p.mn ? a.nmin : 0) + (b.mn == p.mn ? b.nmin : 0);
        p.nmax = (a.mx == p.mx ? a.nmax : 0) + (b.mx == p.mx ? b.nmax : 0);
        p.mn2 = min(a.mn == p.mn ? a.mn2 : a.mn, b.mn == p.mn ? b.mn2 : b.mn);
        p.mx2 = max(a.mx == p.mx ? a.mx2 : a.mx, b.mx == p.mx ? b.mx2 : b.mx);
    }
    // 隣接 2 要素を 1 葉とし、末尾だけ 1 要素でもよい。行きがけ順で格納する。
    // 左部分木は幅の半分の葉を持つので、右の子は k + (m - l)。
    static int left_size(int len) { return 2 * ((len + 1) / 4); }
    void build(int k, int l, int r, const i64* a) {
        if (r - l <= 2) return d[k].split(a[l], a[r - 1], 1, r - l);
        int m = l + left_size(r - l), right = k + (m - l);
        build(k + 1, l, m, a);
        build(right, m, r, a);
        pull(k, right);
    }
    int push(int k, int left_len, int right_len) {
        if (d[k].pending || d[k].add) propagate(k, left_len, right_len);
        return k + left_len;
    }
    void propagate(int k, int left_len, int right_len) {
        int right = k + left_len;
        Node& p = d[k];
        Node &u = d[k + 1], &v = d[right];
        if (p.add) {
            u.shift(p.add, left_len);
            v.shift(p.add, right_len);
            p.add = 0;
            if (!p.pending) return;
        }
        if (p.mn == p.mx) {
            u.assign(p.mn, left_len);
            v.assign(p.mn, right_len);
        } else if (p.cut) {
            i64 x = p.first(), y = p.last();
            int m = abs(p.cut);
            u.split(x, y, m, left_len);
            v.split(x, y, m - left_len, right_len);
            p.cut = 0;
        } else if (p.mn2 == p.mx) {
            u.clamp_pair(p.mn, p.mx, left_len);
            v.clamp_pair(p.mn, p.mx, right_len);
        } else {
            u.clamp(p.mn, p.mx, left_len);
            v.clamp(p.mn, p.mx, right_len);
        }
        p.pending = false;
    }
    enum Op { Chmin, Chmax, Add, Assign, Min, Max, Sum };
    template <Op op>
    static i64 changed(i64 y, i64 x) {
        if constexpr (op == Chmin) return min(y, x);
        if constexpr (op == Chmax) return max(y, x);
        if constexpr (op == Add) return y + x;
        return x;
    }
    // 区間全体が対象で、少なくとも 1 要素が変わる場合だけ呼ぶ。
    template <Op op>
    void clamp_all(int k, int len, i64 x) {
        Node& p = d[k];
        if constexpr (op == Chmin) {
            if (x <= p.mn) return p.assign(x, len);
            if (x > p.mx2) return p.lower_max(x);
            if (x <= p.mn2) return p.set_two(p.mn, x, p.nmin, len);
        } else {
            if (x >= p.mx) return p.assign(x, len);
            if (x < p.mn2) return p.raise_min(x);
            if (x >= p.mx2) return p.set_two(x, p.mx, len - p.nmax, len);
        }
        int m = left_size(len), right = push(k, m, len - m);
        const Node &u = d[k + 1], &v = d[right];
        if constexpr (op == Chmin) {
            if (u.mx > x) clamp_all<op>(k + 1, m, x);
            if (v.mx > x) clamp_all<op>(right, len - m, x);
        } else {
            if (u.mn < x) clamp_all<op>(k + 1, m, x);
            if (v.mn < x) clamp_all<op>(right, len - m, x);
        }
        pull(k, right);
    }
    template <Op op>
    void apply_all(int k, int len, i64 x) {
        if constexpr (op == Add) d[k].shift(x, len);
        if constexpr (op == Assign) d[k].assign(x, len);
        if (op == Chmin && d[k].mx > x) clamp_all<op>(k, len, x);
        if (op == Chmax && d[k].mn < x) clamp_all<op>(k, len, x);
    }
    // [l, r) は節点内の相対位置。完全に覆われる子は apply_all で処理する。
    template <Op op>
    void apply(int l, int r, i64 x, int k, int len) {
        Node& p = d[k];
        if (op == Chmin && p.mx <= x) return;
        if (op == Chmax && p.mn >= x) return;
        if (len == 2) {
            i64 u = p.first(), v = p.last();
            if (!l) u = changed<op>(u, x);
            else v = changed<op>(v, x);
            return p.split(u, v, 1, 2);
        }
        if (p.mn == p.mx && (!l || len == r)) {
            i64 y = changed<op>(p.mn, x);
            if (!l) p.split(y, p.mn, r, len);
            else p.split(p.mn, y, l, len);
            return;
        }
        int m = left_size(len), right = push(k, m, len - m);
        if (l < m) {
            if (!l && m <= r) apply_all<op>(k + 1, m, x);
            else apply<op>(l, min(r, m), x, k + 1, m);
        }
        if (m < r) {
            if (l <= m && r == len) apply_all<op>(right, len - m, x);
            else apply<op>(max(l - m, 0), r - m, x, right, len - m);
        }
        pull(k, right);
    }
    template <Op op>
    void apply(int l, int r, i64 x) {
        assert(0 <= l && l <= r && r <= n);
        if (l == r) return;
        if (!l && r == n) apply_all<op>(0, n, x);
        else apply<op>(l, r, x, 0, n);
    }
    template <Op op>
    i64 query(int l, int r, int k, int len) {
        const Node& p = d[k];
        if (!l && r == len) {
            if constexpr (op == Min) return p.mn;
            if constexpr (op == Max) return p.mx;
            return p.sum;
        }
        if (p.pending && (p.cut || p.mn == p.mx)) {
            int m = abs(p.cut);
            i64 x = p.first(), y = p.last();
            if constexpr (op == Sum) {
                int t = clamp(m, l, r);
                return (__int128)x * (t - l) + (__int128)y * (r - t);
            }
            if (r <= m) return x;
            if (l >= m) return y;
            return op == Min ? p.mn : p.mx;
        }
        int m = left_size(len), right = k + m;
        // 加算と上下限の適用は単調なので、最小・最大は子から得た値に後で適用できる。
        if (op == Sum && p.pending) propagate(k, m, len - m);
        i64 ans;
        if (r <= m) ans = query<op>(l, r, k + 1, m);
        else if (m <= l) ans = query<op>(l - m, r - m, right, len - m);
        else {
            i64 u = query<op>(l, m, k + 1, m);
            i64 v = query<op>(0, r - m, right, len - m);
            if constexpr (op == Min) ans = min(u, v);
            if constexpr (op == Max) ans = max(u, v);
            if constexpr (op == Sum) ans = (__int128)u + v;
        }
        if constexpr (op == Sum) return ans + (__int128)p.add * (r - l);
        return clamp(ans + p.add, p.mn, p.mx);
    }
    template <Op op>
    i64 query(int l, int r) {
        assert(0 <= l && l <= r && r <= n);
        if (l == r) return op == Min ? inf : op == Max ? neg_inf : 0;
        return query<op>(l, r, 0, n);
    }

    segtree_beats(int _n, const i64* a) : n(_n) {
        assert(0 <= n && n <= (1 << 30));
        if (!n) return;
        d.resize(n);
        if (a) build(0, 0, n, a);
        else d[0].assign(0, n);
    }

public:
    segtree_beats() : segtree_beats(0) {}
    explicit segtree_beats(int _n) : segtree_beats(_n, nullptr) {}
    explicit segtree_beats(const vector<i64>& a) : segtree_beats(int(a.size()), a.data()) {}
    void range_chmin(int l, int r, i64 x) { apply<Chmin>(l, r, x); }
    void range_chmax(int l, int r, i64 x) { apply<Chmax>(l, r, x); }
    void range_add(int l, int r, i64 x) { apply<Add>(l, r, x); }
    void range_update(int l, int r, i64 x) { apply<Assign>(l, r, x); }
    // 空区間では順に LLONG_MAX, LLONG_MIN, 0 を返す。
    i64 range_min(int l, int r) { return query<Min>(l, r); }
    i64 range_max(int l, int r) { return query<Max>(l, r); }
    i64 range_sum(int l, int r) { return query<Sum>(l, r); }
};

using AngelBeats = segtree_beats;
