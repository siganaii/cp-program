#pragma once
// is_min = true で区間最小値、false で区間最大値。
// 0 <= l <= r <= n <= 2^30。T は 64 bit 以下の符号付き整数。更新後の各要素は T に収まること。
// 構築・空間 O(n)、apply / set は最悪 O(log^2 n)、get は O(log n)。
// prod は n <= 131072 で枝刈りが効かないと区間全体を走査する。
// それより大きい場合は上位で最大 2048 個の部分木に分け、共通接線を使って探索する。
template <class T = long long, bool is_min = true>
struct RangeLinearAddRangeMinMax {
private:
    static_assert(is_integral_v<T> && is_signed_v<T> && sizeof(T) <= 8);
    using Wide = __int128;
    using Word = unsigned long long;
    static constexpr int B = 32, K = 2048;
    static constexpr T unit = is_min ? numeric_limits<T>::max() : numeric_limits<T>::lowest();
    static constexpr Wide limit = Wide(numeric_limits<T>::max()) / 4;
    static Wide mag(Wide x) { return x < 0 ? -x : x; }
    template <class I> static bool prefer(I x, I y) { return is_min ? x <= y : x >= y; }
    static T best(T x, T y) { return is_min ? min(x, y) : max(x, y); }

    template <class I> struct Line {
        I b, c;
        Line operator+(Line<Wide> f) const { return {b + I(f.b), c + I(f.c)}; }
        T eval(int i, T y) const { return T(Word(b) * i + Word(c) + y); }
    };
    using Add = Line<Wide>;
    struct Node {
        Add lazy;
        T bound;
        int l, r;
        template <class I> I estimate(Line<I> f) const {
            return bound + f.c + f.b * (prefer(f.b, I(0)) ? r - 1 : l);
        }
    };
    struct Point { int x; T y; };
    struct Bridge { Point p, q; };
    int n, base, depth = 0;
    Wide magnitude = 0;
    vector<T> a;
    vector<Node> d;
    vector<Bridge> edge;
    vector<int> hull, finish;
    bool small() const { return n <= 131072; }
    // 4 分木は 32 要素ごと。2 分木は空の葉が生じないよう n 要素を均等に分ける。
    template <int F> int leaf(int i) const {
        return base + (F == 4 ? i / B : int((long long)i * (base + 1) / n));
    }

    // 2 分木の内部節点では共通接線、葉では凸包の中央の辺で候補を二分する。
    struct Cursor {
        int k, l = 0, r = 0;
        Line<Word> f{};
        Bridge e{};
        bool point() const { return r - l == 1; }
    };
    void load(Cursor& t) const {
        if (t.k >= 0) {
            t.f = t.f + d[t.k].lazy;
            if (t.k < base) t.e = edge[t.k];
            else t = {-1, d[t.k].l, finish[t.k - base], t.f};
        }
        if (t.k < 0) {
            int m = (t.l + t.r) / 2, x = hull[m - !t.point()], y = hull[m];
            t.e = {{x, a[x]}, {y, a[y]}};
        }
        auto& [p, q] = t.e;
        p.y = t.f.eval(p.x, p.y);
        q.y = t.f.eval(q.x, q.y);
    }
    void descend(Cursor& t, bool right) const {
        if (t.k >= 0) t.k = 2 * t.k + 1 + right;
        else (right ? t.l : t.r) = (t.l + t.r) / 2;
        load(t);
    }
    static Wide height(Point p, Point q, int x) {
        return Wide(p.y) * (q.x - x) + Wide(q.y) * (x - p.x);
    }
    static bool outside(Point p, Point q, Point v) {
        return prefer(Wide(v.y) * (q.x - p.x), height(p, q, v.x));
    }
    void bridge(int k) {
        Cursor u{2 * k + 1}, v{2 * k + 2};
        int m = d[v.k].l;
        load(u);
        load(v);
        while (!u.point() || !v.point()) {
            auto [p, q] = u.e;
            auto [s, w] = v.e;
            if (!u.point() && outside(p, q, s)) descend(u, false);
            else if (!v.point() && outside(s, w, q)) descend(v, true);
            else if (v.point() || (!u.point() &&
                     prefer(height(p, q, m) * (w.x - s.x), height(s, w, m) * (q.x - p.x)))) descend(u, true);
            else descend(v, false);
        }
        edge[k] = {u.e.p, v.e.p};
    }
    void rebuild(int k) {
        int l = d[k].l, end = l;
        auto point = [&](int i) { return Point{i, a[i]}; };
        for (int i = l; i < d[k].r; ++i) {
            while (end >= l + 2 && outside(point(hull[end - 2]), point(hull[end - 1]), point(i))) --end;
            hull[end++] = i;
        }
        finish[k - base] = end;
    }

    // 子のうち節点番号が [l, r) に入るものに f を加え、親の上下界を更新する。
    template <int F, class I = Wide>
    [[gnu::always_inline]] void pull(int k, int l = 0, int r = 0, Line<I> f = {}) {
        I x = unit;
        for (int j = k * F + 1; j < k * F + 1 + F; ++j) {
            auto& t = d[j];
            auto g = (l <= j && j < r ? f : Line<I>{}) + t.lazy;
            t.lazy = {g.b, g.c};
            I y = t.estimate(g);
            if (prefer(y, x)) x = y;
        }
        if constexpr (is_same_v<I, Wide>)
            x = clamp(x, Wide(numeric_limits<T>::lowest()), Wide(numeric_limits<T>::max()));
        d[k].bound = T(x);
        if (F == 2 && k >= K - 1) bridge(k);
    }
    // ほぼ直線の区間は、初期の傾きを遅延加算に移して枝刈りを効かせる。
    void factor_slope(int k, int l, int r) {
        int len = r - l - 1;
        if (!len || magnitude > limit) return;
        long long diff = (long long)a[r - 1] - a[l];
        long long b = (diff + (diff > 0 ? len / 2 : -len / 2)) / len;
        if (!b || magnitude + mag(b) * n > limit) return;
        for (int i = l + 1; i < r; ++i)
            if (mag((long long)a[i] - a[l] - b * (i - l)) * 4 > mag(diff)) return;
        for (int i = l; i < r; ++i) a[i] -= b * i;
        magnitude += mag(b) * n;
        d[k].lazy.b = b;
    }
    template <int F> void build(int k, int start, int width) {
        auto border = [&](int i) {
            if constexpr (F == 4) return min(n, i * B);
            else return int(((long long)i * n + base) >> depth);
        };
        int l = border(start), r = border(start + width);
        d[k] = {{}, unit, l, r};
        if (l == r) return;
        if (width == 1) {
            for (int i = l; i < r; ++i) d[k].bound = best(d[k].bound, a[i]);
            if (F == 2) rebuild(k);
            return;
        }
        if (k < (F == 4 ? 5 : 7)) factor_slope(k, l, r);
        width /= F;
        for (int i = 0; i < F; ++i) build<F>(k * F + 1 + i, start + width * i, width);
        pull<F>(k);
    }
    void init() {
        assert(0 <= n && n <= (1 << 30));
        a.resize(n);
        for (T x : a) magnitude = max(magnitude, mag(x));
        int leaves = 1, fanout = small() ? 4 : 2;
        for (; leaves * B < n; ++depth) leaves *= fanout;
        base = (leaves - 1) / (fanout - 1);
        d.resize(base + leaves);
        if (small()) return build<4>(0, 0, leaves);
        hull.resize(n);
        finish.resize(leaves);
        edge.resize(base);
        build<2>(0, 0, leaves);
    }
    template <int F> void push_path(int k) {
        if (!k) return;
        int p = (k - 1) / F;
        push_path<F>(p);
        Add& f = d[p].lazy;
        if (!f.b && !f.c) return;
        for (int j = p * F + 1; j <= p * F + F; ++j) {
            auto& t = d[j];
            if (t.l == t.r) break;
            t.lazy = t.lazy + f;
            if (t.r - t.l == 1) t.lazy = {0, t.lazy.b * t.l + t.lazy.c};
        }
        f = {};
    }
    template <int F, class I> [[gnu::always_inline]] void update_leaf(int k, int x, int y, Line<I> f) {
        auto& t = d[k];
        Line<I> g{I(t.lazy.b), I(t.lazy.c)};
        T val = unit;
        auto part = [&](int l, int r, Line<I> delta) {
            for (int i = l; i < r; ++i) {
                a[i] = delta.eval(i, a[i]);
                val = best(val, a[i]);
            }
        };
        part(t.l, x, g);
        part(x, y, f + t.lazy);
        part(y, t.r, g);
        t.lazy = {};
        t.bound = val;
        if constexpr (F == 2) rebuild(k);
    }
    template <int F, class I> void update(int l, int r, Line<I> f) {
        auto parent = [](int k) { return (k - 1) / F; };
        int i = leaf<F>(l), j = leaf<F>(r - 1);
        if constexpr (is_same_v<I, Wide>) {
            push_path<F>(i);
            if (i != j) push_path<F>(j);
        }
        if (i == j) update_leaf<F>(i, l, r, f);
        else {
            update_leaf<F>(i, l, d[i].r, f);
            update_leaf<F>(j, d[j].l, r, f);
            while (parent(i) != parent(j)) {
                int p = parent(i), q = parent(j);
                pull<F>(p, i + 1, (p + 1) * F + 1, f);
                pull<F>(q, q * F + 1, j, f);
                i = p;
                j = q;
            }
            pull<F>(parent(i), i + 1, j, f);
            i = parent(i);
        }
        while (i) {
            i = parent(i);
            pull<F, I>(i);
        }
    }
    void modify(int l, int r, Wide b, Wide c) {
        if (n == 1) b = 0;
        if (magnitude <= limit) magnitude += mag(b) * n + mag(c);
        if (!l && r == n) d[0].lazy = d[0].lazy + Add{b, c};
        else if (small()) update_range<4>(l, r, b, c);
        else update_range<2>(l, r, b, c);
    }
    template <int F> void update_range(int l, int r, Wide b, Wide c) {
        if (magnitude <= limit) update<F, long long>(l, r, {(long long)b, (long long)c});
        else update<F, Wide>(l, r, {b, c});
    }
    template <int F, class I> T query(int k, int l, int r, Line<I> f, T ans) const {
        f = f + d[k].lazy;
        if (F == 2 && k >= K - 1 && l <= d[k].l && d[k].r <= r) {
            while (k < base) {
                auto [p, q] = edge[k];
                k = 2 * k + 1 + !prefer(I(p.y) - q.y, f.b * (q.x - p.x));
                f = f + d[k].lazy;
            }
        }
        const auto& t = d[k];
        if (k >= base) {
            if (!f.b && l <= t.l && t.r <= r) return best(ans, T(t.bound + f.c));
            for (int i = max(l, t.l); i < min(r, t.r); ++i) ans = best(ans, f.eval(i, a[i]));
            return ans;
        }
        I b[F], x = ans;
        int pos = -1;
        for (int j = 0; j < F; ++j) {
            const auto& u = d[k * F + 1 + j];
            b[j] = u.l < r && l < u.r ? u.estimate(f + u.lazy) : I(unit);
            if (!prefer(x, b[j])) x = b[j], pos = j;
        }
        if (pos < 0) return ans;
        ans = query<F>(k * F + 1 + pos, l, r, f, ans);
        for (int j = 0; j < F; ++j)
            if (j != pos && !prefer(I(ans), b[j])) ans = query<F>(k * F + 1 + j, l, r, f, ans);
        return ans;
    }

public:
    RangeLinearAddRangeMinMax() : RangeLinearAddRangeMinMax(0) {}
    explicit RangeLinearAddRangeMinMax(int size) : n(size) { init(); }
    explicit RangeLinearAddRangeMinMax(vector<T> v) : n(int(v.size())) {
        a.swap(v);
        init();
    }
    // [l, r) の a[i] に b*i+c を加算する。i は配列先頭を 0 とする添字。
    void apply(int l, int r, T b, T c) {
        assert(0 <= l && l <= r && r <= n);
        if (l < r) modify(l, r, b, c);
    }
    // [l, r) の最小値または最大値。空区間ならそれぞれ T の最大値または最小値を返す。
    T prod(int l, int r) const {
        assert(0 <= l && l <= r && r <= n);
        if (l == r) return unit;
        auto get_range = [&](auto f) { return small() ? query<4>(0, l, r, f, unit) : query<2>(0, l, r, f, unit); };
        return magnitude <= limit ? get_range(Line<long long>{}) : get_range(Add{});
    }
    T all_prod() const { return prod(0, n); }
    T get(int i) const {
        assert(0 <= i && i < n);
        Add f = d[0].lazy;
        int k = small() ? leaf<4>(i) : leaf<2>(i);
        for (; k; k = (k - 1) / (small() ? 4 : 2)) f = f + d[k].lazy;
        return f.eval(i, a[i]);
    }
    void set(int i, T x) {
        assert(0 <= i && i < n);
        modify(i, i + 1, 0, Wide(x) - get(i));
    }
};

template <class T = long long>
using RangeLinearAddRangeMin = RangeLinearAddRangeMinMax<T, true>;
template <class T = long long>
using RangeLinearAddRangeMax = RangeLinearAddRangeMinMax<T, false>;
