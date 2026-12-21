#pragma once
// https://judge.yosupo.jp/submission/426250
// 区間代入・区間積。op は結合的、e() は単位元。非可換でもよい。
// 0 <= n <= 2^30。構築・空間 O(n)、all_prod は O(1)、他の操作は最悪 O(log(n+1))。
template <class S, S (*op)(S, S), S (*e)()>
struct range_set_segtree {
private:
    static constexpr int B = 4, levels = 16, slots = 64;
    static constexpr unsigned expired = ~0u;
    struct Tag { S x; unsigned id; }; // 0 は代入なし、expired はキャッシュなし
    struct Power { Tag tag; S value; int start, top; };
    int n, height, width, base[levels] = {};
    vector<S> d, table;
    vector<Tag> lazy;
    unsigned serial = 0, owner[slots] = {};

    static int digits(unsigned x) { return (bit_width(x) + 1) / 2; }
    static int aligned(unsigned p) { return countr_zero(p) / 2; }
    static int span(int h) { return 1 << (2 * h); }
    int count(int h) const { return ((n - 1) >> (2 * h)) + 1; }
    void pull(int h, int p) {
        int k = base[h + 1] + p, i = base[h] + p * B;
        d[k] = op(op(d[i], d[i + 1]), op(d[i + 2], d[i + 3]));
        lazy[k].id = 0;
    }
    // x, x^2, x^4, ... を保存。同じ ID を再利用するまでの 2 周で古い ID を順に消す。
    unsigned reserve_slot() {
        constexpr unsigned period = 1u << 30;
        unsigned t = serial++ % (2 * period), i = (t + period / 2) % period;
        if (i < lazy.size() && lazy[i].id) lazy[i].id = expired;
        owner[(t + 1) % slots] = t + 1;
        return t + 1;
    }
    int lookup(unsigned id) const {
        int slot = id % slots;
        return owner[slot] == id ? slot * width : -1;
    }
    // 高さ low より上の最上位の遅延代入を {節点番号, 区間長 - 1} で返す。0 は該当なし。
    pair<int, int> ancestor(int p, int low) const {
        for (int h = height - 1; h > low; --h) {
            int i = base[h] + (p >> (2 * h));
            if (lazy[i].id) return {i, span(h) - 1};
        }
        return {0, 0};
    }
    // 更新区間の外側に残る長さだけ、代入前の積が必要。
    Power boundary(int p, int low, int outside) const {
        auto [i, mask] = ancestor(p, low);
        if (!i) return {{e(), 0}, e(), -1, 0};
        Tag t = lazy[i];
        int start = lookup(t.id);
        if (start < 0) t.id = expired;
        return {t, t.x, start, digits(outside & mask)};
    }
    void advance(Power& f, int h, bool save) {
        if (h + 1 >= f.top) return;
        if (!save && f.start >= 0) {
            f.value = table[f.start + 2 * (h + 1)];
            return;
        }
        for (int j = 1; j <= 2; ++j) {
            f.value = op(f.value, f.value);
            if (save) table[f.start + 2 * h + j] = f.value;
        }
    }
    void paint(int h, int l, int r, const Power& f) {
        for (int i = base[h] + l; i < base[h] + r; ++i) {
            d[i] = f.value;
            if (h) lazy[i] = f.tag;
        }
    }
    template <bool Left>
    void edge(int h, int p, int low, const Power& old, const Power& f) {
        if (h < low) return;
        int start = p & -B;
        if (h < old.top) {
            int k = base[h] + p;
            S keep = d[k];
            for (int j = start; j < start + B; ++j) {
                const auto& v = (Left ? j >= p : j <= p) ? f : old;
                d[base[h] + j] = v.value;
                if (h) lazy[base[h] + j] = v.tag;
            }
            if (h > low) {
                d[k] = keep;
                lazy[k].id = 0;
            }
        } else if constexpr (Left) paint(h, p + (h > low), start + B, f);
        else paint(h, start, p + (h == low), f);
        pull(h, p >> 2);
    }
    S repeat(const Tag& t, unsigned len) const {
        if (int s = lookup(t.id); s >= 0) {
            S res = table[s + countr_zero(len)];
            while ((len &= len - 1)) res = op(res, table[s + countr_zero(len)]);
            return res;
        }
        S res = t.x;
        for (unsigned b = bit_floor(len) >> 1; b; b >>= 1) {
            res = op(res, res);
            if (len & b) res = op(res, t.x);
        }
        return res;
    }
    template <bool Left>
    S side(int h, int p) const {
        int low = aligned(Left ? p : p + 1);
        if (h <= low) return d[base[h] + (p >> (2 * h))];
        S acc = e();
        auto append = [&](S v) { return Left ? op(v, acc) : op(acc, v); };
        while (h > low) {
            const Tag& t = lazy[base[h] + (p >> (2 * h))];
            if (t.id) return append(repeat(t, (Left ? -p : p + 1) & (span(h) - 1)));
            --h;
            int child = p >> (2 * h);
            int start = Left ? child | (B - 1) : child & -B;
            for (int i = start; i != child; i += Left ? -1 : 1) acc = append(d[base[h] + i]);
        }
        return append(d[base[h] + (p >> (2 * h))]);
    }
    template <bool Right, class G>
    int search(int p, G& g) const {
        constexpr int step = Right ? 1 : -1;
        S acc = e();
        auto accept = [&](S x) {
            S next = Right ? op(acc, x) : op(x, acc);
            if (!g(next)) return false;
            acc = next;
            return true;
        };
        // 一様区間では 2 個組で取れる最大数を求め、さらに 1 個取れるか試す。
        auto take = [&](auto&& self, S x, int len) -> int {
            if (len == 1) return accept(x);
            int used = 2 * self(self, op(x, x), len / 2);
            return used + (used < len && accept(x));
        };
        if (auto [i, mask] = ancestor(p, aligned(p)); i) {
            int rem = (-step * p) & mask, used = take(take, lazy[i].x, rem);
            p += step * used;
            if (used != rem) return p;
        }
        // 最初に条件を満たさなかった節点の中だけを降りる。
        int h, k;
        while (true) {
            if (Right ? p >= n : p == 0) return Right ? n : 0;
            h = min(height, aligned(p));
            k = (Right ? p : p - 1) >> (2 * h);
            if (!accept(d[base[h] + k])) break;
            p += step * span(h);
        }
        while (h) {
            const Tag& t = lazy[base[h] + k];
            if (t.id) return p + step * take(take, t.x, span(h) - 1);
            --h;
            k = k * B + (Right ? 0 : B - 1);
            for (int j = 1; j < B && accept(d[base[h] + k]); ++j) {
                p += step * span(h);
                k += step;
            }
        }
        return p;
    }

public:
    range_set_segtree() : range_set_segtree(0) {}
    explicit range_set_segtree(int _n) : n(_n) {
        assert(0 <= n && n <= (1 << 30));
        height = digits(max(1, n) - 1);
        int size = 1;
        for (int h = height; h; --h) {
            base[h - 1] = size;
            size += B * count(h);
        }
        d.assign(size, e());
        lazy.assign(base[0], {e(), 0});
        width = max(0, 2 * height - 1);
        table.assign(slots * width, e());
    }
    explicit range_set_segtree(const vector<S>& v) : range_set_segtree(int(v.size())) {
        copy(v.begin(), v.end(), d.begin() + base[0]);
        for (int h = 0; h < height; ++h)
            for (int p = 0; p < count(h + 1); ++p) pull(h, p);
    }
    // [l, r) の各要素を x に置き換える。空区間なら何もしない。
    void set(int l, int r, S x) {
        assert(0 <= l && l <= r && r <= n);
        if (l == r) return;
        int a = aligned(l), b = aligned(r), split = digits(l ^ (r - 1));
        int top = min(split, digits(r - l));
        unsigned id = top > 1 ? reserve_slot() : expired;
        Power f{{x, id}, x, int(id % slots) * width, top};
        if (top > 1) table[f.start] = x;
        Power left = boundary(l, a, l), right = boundary(r, b, -r);
        if (!split) d[base[0] + l] = x;
        // 両端を下から並行して更新し、共通祖先からは 1 本の経路にまとめる。
        for (int h = 0, u = l, v = r - 1; h < height; ++h, u >>= 2, v >>= 2) {
            if (h + 1 < split) {
                edge<true>(h, u, a, left, f);
                edge<false>(h, v, b, right, f);
            } else {
                if (h < left.top) paint(h, u & -B, u, left);
                if (h + 1 == split) paint(h, u + (h > a), v + (h <= b), f);
                if (h < right.top) paint(h, v + 1, (v & -B) + B, right);
                pull(h, u >> 2);
            }
            advance(f, h, true);
            advance(left, h, false);
            advance(right, h, false);
        }
    }
    void set(int p, S x) {
        assert(0 <= p && p < n);
        set(p, p + 1, x);
    }
    S get(int p) const {
        assert(0 <= p && p < n);
        return prod(p, p + 1);
    }
    // [l, r) の左から右への積。空区間なら e() を返す。
    S prod(int l, int r) const {
        assert(0 <= l && l <= r && r <= n);
        if (l == r) return e();
        if (l == 0 && r == n) return all_prod();
        int split = digits(l ^ (r - 1));
        bool whole = r - l == span(split);
        if (int i = ancestor(l, whole ? split : split - 1).first) return repeat(lazy[i], r - l);
        if (whole) return d[base[split] + (l >> (2 * split))];
        int h = split - 1, row = base[h];
        int u = l >> (2 * h), v = (r - 1) >> (2 * h);
        S x = side<true>(h, l), y = side<false>(h, r - 1);
        for (int i = u + 1; i < v; ++i) x = op(x, d[row + i]);
        return op(x, y);
    }
    S all_prod() const { return d[0]; }

    // 境界探索は g(e()) が true で、区間を伸ばすと単調に true から false になること。
    // g(prod(l, r)) が true となる最大の r。右端まで true なら n を返す。
    template <bool (*g)(S)> int max_right(int l) const { return max_right(l, g); }
    template <class G> int max_right(int l, G g) const {
        assert(0 <= l && l <= n && g(e()));
        return l == n ? n : search<true>(l, g);
    }
    // g(prod(l, r)) が true となる最小の l。左端まで true なら 0 を返す。
    template <bool (*g)(S)> int min_left(int r) const { return min_left(r, g); }
    template <class G> int min_left(int r, G g) const {
        assert(0 <= r && r <= n && g(e()));
        return r == 0 ? 0 : search<false>(r, g);
    }
};
