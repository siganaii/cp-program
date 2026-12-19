#pragma once
template <typename T, typename OP>
struct segtree {
    int N;
    int size;
    vector<T> seg;
    const OP op;
    const T I;
    segtree(OP _op, const T I_) : segtree(0, _op, I_) {}
    explicit segtree(int _N, const OP _op, const T I_) : op(_op), I(I_) { init(_N); }
    explicit segtree(const vector<T> &v, const OP _op, const T I_) : op(_op), I(I_) {
        init(v.size());
        for (int i = 0; i < (int)v.size(); i++) {
            seg[i + size] = v[i];
        }
        build();
    }
    void init(int _N) {
        N = _N;
        size = 1;
        while (size < N) size <<= 1;
        seg.assign(2 * size, I);
    }
    void build() {
        for (int k = size - 1; k > 0; k--) {
            seg[k] = op(seg[2 * k], seg[2 * k + 1]);
        }
    }
private:
    void pull(int p) {
        if constexpr (is_trivially_copyable_v<T> && sizeof(T) <= 8) {
            T x = seg[p];
            while (p > 1) {
                T y = seg[p ^ 1];
                T l = (p & 1) ? y : x, r = (p & 1) ? x : y;
                x = op(l, r);
                p >>= 1;
                seg[p] = x;
            }
        } else {
            while (p >>= 1) seg[p] = op(seg[2 * p], seg[2 * p + 1]);
        }
    }
public:
    void set(int p, T x) {
        assert(0 <= p && p < N);
        p += size;
        seg[p] = x;
        pull(p);
    }
    void add(int p, T x) {
        assert(0 <= p && p < N);
        p += size;
        seg[p] += x;
        pull(p);
    }
    T get(int p) const {
        assert(0 <= p && p < N);
        return seg[p + size];
    }
    // [l, r) の積。空区間なら I を返す。
    T prod(int l, int r) {
        assert(0 <= l && l <= r && r <= N);
        if (l == r) return I;
        int h = bit_width(unsigned(l ^ (r - 1)));
        if (r - l == (1 << h)) return seg[(l + size) >> h];

        // 両端の共通祖先の中央で分け、左右の長さの立っているビットを下から拾う。
        int mid = (r - 1) & -(1 << (h - 1));
        unsigned a = mid - l, b = r - mid;
        mid += size;
        T L = seg[(mid - a) >> countr_zero(a)];
        T R = seg[(mid + b - 1) >> countr_zero(b)];
        while ((a &= a - 1) != 0) L = op(L, seg[(mid - a) >> countr_zero(a)]);
        while ((b &= b - 1) != 0) R = op(seg[(mid + b - 1) >> countr_zero(b)], R);
        return op(L, R);
    }
    T all_prod() {return seg[1];}
    // check(a[l] * ...  * a[r-1]) が true となる最大の r
    // (右端まですべて true なら N を返す)
    template <class C>
    int max_right(int l, C check) {
        assert(0 <= l && l <= N);
        assert(check(I) == true);
        if (l == N) return N;
        l += size;
        T sm = I;
        do {
            while (l % 2 == 0) l >>= 1;
            if (!check(op(sm, seg[l]))) {
                while (l < size) {
                    l = (2 * l);
                    if (check(op(sm, seg[l]))) {
                        sm = op(sm, seg[l]);
                        l++;
                    }
                }
                return l - size;
            }
            sm = op(sm, seg[l]);
            l++;
        } while ((l & -l) != l);
        return N;
    }
    // check(a[l] * ... * a[r-1]) が true となる最小の l
    // (左端まで true なら 0 を返す)
    template <typename C>
    int min_left(int r, C check) {
        assert(0 <= r && r <= N);
        assert(check(I) == true);
        if (r == 0) return 0;
        r += size;
        T sm = I;
        do {
            r--;
            while (r > 1 && (r % 2)) r >>= 1;
            if (!check(op(seg[r], sm))) {
                while (r < size) {
                    r = (2 * r + 1);
                    if (check(op(seg[r], sm))) {
                        sm = op(seg[r], sm);
                        r--;
                    }
                }
                return r + 1 - size;
            }
            sm = op(seg[r], sm);
        } while ((r & -r) != r);
        return 0;
    }
};
