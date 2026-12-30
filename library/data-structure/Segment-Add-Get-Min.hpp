#pragma once
#include "library/data-structure/Dynamic-Li-Chao-Tree.hpp"

// 整数区間 [L, R) で線分を追加し、最小値 (true) / 最大値 (false) を取得する。
// L < R。追加する直線の a*x と a*x+b が定義域全体で long long に収まること。
// W = R - L、N = 追加本数として、追加は償却 O(log^2 W)、取得は O(log W + log N + BLOCK)。
// 上位の木は最大 2^HEIGHT 個の区間を持ち、各区間で BLOCK 本を超えた分は動的 Li Chao 木に入れる。
template<bool MINIMIZE = true, int HEIGHT = 15, int BLOCK = 32>
struct SegmentAddGetMinMax {
private:
    static_assert(0 <= HEIGHT && HEIGHT <= 30 && BLOCK > 0);
    static constexpr long long worst = MINIMIZE ? LLONG_MAX : LLONG_MIN;

    struct Line {
        using value_type = long long;
        long long a, b;
        long long operator()(int x) const { return a * x + b; }
    };
    struct Segment {
        int l, r;
        Line f;
    };
    struct Bucket {
        int count = 0, overflow = -1;
        Segment items[BLOCK];
    };
    struct Overflow {
        Dynamic_LiChao_Tree<Line, false, MINIMIZE> tree;
        int root;
        Overflow(int l, int r) : tree(l, r), root(tree.new_root()) {}
    };

    // 昇順の端点列。上位ビットで二分探索の範囲を絞る。
    struct Endpoints {
        vector<int> xs, offset;

        void append(int x, int k) {
            if (k >= (int)offset.size()) offset.resize(k + 1, xs.size());
            xs.push_back(x);
        }
        int count_le(int x, int k) const {
            if (k >= (int)offset.size()) return xs.size();
            int l = offset[k], r = k + 1 < (int)offset.size() ? offset[k + 1] : (int)xs.size();
            if (r - l > 32) return upper_bound(xs.begin() + l, xs.begin() + r, x) - xs.begin();
            int count = l;
            for (int i = l; i < r; ++i) count += xs[i] <= x;
            return count;
        }
    };

    int L, R, size = 1, shift;
    Endpoints lefts, rights;
    vector<Line> prefix;
    bool ordered = true;
    vector<Line> top;
    vector<int> cut, index;
    vector<Bucket> buckets;
    vector<Overflow> extra;

    static bool better(long long a, long long b) {
        return MINIMIZE ? a < b : a > b;
    }
    // f と g の差は単調なので、f に有利な端点だけで判定できる。
    static bool dominated(Line f, Line g, int l, int r) {
        int x = better(f.a, g.a) ? r - 1 : l;
        return !better(f(x), g(x));
    }

    int key(int x) const { return (unsigned(x) - L) >> shift; }

    // 左右の端点がそれぞれ単調なら、x を覆う線分の番号は連続する。
    // 各 x で値の列が上に凸 (最大値なら下に凸) なら、両端のどちらかが最適。
    bool can_append(int l, int r, Line f) const {
        int n = prefix.size();
        if (!n) return true;
        if (l < lefts.xs.back() || r < rights.xs.back()) return false;
        if (n == 1) return true;
        // 2 階差分も一次関数なので定義域の両端だけ調べる。
        auto valid = [&](int x) {
            __int128 middle = (__int128)prefix[n - 1](x) * 2;
            __int128 ends = (__int128)prefix[n - 2](x) + f(x);
            return MINIMIZE ? middle >= ends : middle <= ends;
        };
        return valid(L) && valid(R - 1);
    }

    long long query_prefix(int x) const {
        int k = key(x);
        int l = rights.count_le(x, k), r = lefts.count_le(x, k);
        if (l == r) return worst;
        long long a = prefix[l](x), b = prefix[r - 1](x);
        return better(a, b) ? a : b;
    }

    int bucket_index(int x) const {
        return (((long long)x - L + 1) * size - 1) / ((long long)R - L);
    }

    void add_bucket(int k, int lo, int hi, int l, int r, Line f) {
        int& id = index[k - size];
        if (id == -1) {
            id = buckets.size();
            buckets.emplace_back();
        }
        Bucket& bucket = buckets[id];
        if (bucket.count < BLOCK) {
            bucket.items[bucket.count++] = {l, r, f};
            return;
        }
        if (bucket.overflow == -1) {
            bucket.overflow = extra.size();
            extra.emplace_back(lo, hi);
        }
        auto& [tree, root] = extra[bucket.overflow];
        if constexpr (MINIMIZE) root = tree.chmin_segment(root, l, r, f);
        else root = tree.chmax_segment(root, l, r, f);
    }

    // [lo, hi) 全体を覆う直線を追加する。
    void add_full(int k, int lo, int hi, Line f) {
        while (k < size) {
            Line& g = top[k];
            int m = cut[k];
            if (better(f(m), g(m))) swap(f, g);
            bool right = better(f.a, g.a);
            int x = right ? hi - 1 : lo;
            if (!better(f(x), g(x))) return;
            k = 2 * k + right;
            if (right) lo = m;
            else hi = m;
        }
        add_bucket(k, lo, hi, lo, hi, f);
    }

    // 分岐後は [lo, t) または [t, hi) の片方の端だけをたどる。
    template<bool Prefix>
    void add_edge(int k, int lo, int hi, int t, Line f) {
        while (k < size) {
            if (dominated(f, top[k], Prefix ? lo : t, Prefix ? t : hi)) return;
            if (t == (Prefix ? hi : lo)) {
                add_full(k, lo, hi, f);
                return;
            }
            int m = cut[k];
            bool right = Prefix ? t > m : t >= m;
            if (right == Prefix) {
                if constexpr (Prefix) add_full(2 * k, lo, m, f);
                else add_full(2 * k + 1, m, hi, f);
            }
            k = 2 * k + right;
            if (right) lo = m;
            else hi = m;
        }
        add_bucket(k, lo, hi, Prefix ? lo : t, Prefix ? t : hi, f);
    }

    void add_tree(int l, int r, Line f) {
        int k = 1, lo = L, hi = R;
        // 短い区間は両端のバケットの最小共通祖先から始める。
        long long width = (long long)R - L;
        if (((long long)r - l) * size <= width * 16) {
            int i = bucket_index(l), j = bucket_index(r - 1);
            int h = bit_width(unsigned(i ^ j));
            k = (size + i) >> h;
            int first = (i >> h) << h;
            lo = L + width * first / size;
            hi = L + width * (first + (1 << h)) / size;
        }
        while (k < size) {
            if (l == lo && r == hi) {
                add_full(k, lo, hi, f);
                return;
            }
            if (dominated(f, top[k], l, r)) return;
            int m = cut[k];
            if (l < m && m < r) {
                add_edge<false>(2 * k, lo, m, l, f);
                add_edge<true>(2 * k + 1, m, hi, r, f);
                return;
            }
            bool right = l >= m;
            k = 2 * k + right;
            if (right) lo = m;
            else hi = m;
        }
        add_bucket(k, lo, hi, l, r, f);
    }

public:
    SegmentAddGetMinMax(int left, int right) : L(left), R(right) {
        assert(L < R);
        shift = max(0, int(bit_width(unsigned(R) - L)) - min(HEIGHT, 14));
        long long width = (long long)R - L;
        while (size < (1 << HEIGHT) && size * 2 <= width) size *= 2;
        // 末端の区間 i の左端を L + floor(width * i / size) に揃える。
        cut.resize(size);
        for (int p = 1; p < size; p *= 2) {
            for (int i = 0; i < p; ++i) cut[p + i] = L + width * (2 * i + 1) / (2 * p);
        }
        top.assign(size, {0, worst});
        index.assign(size, -1);
        buckets.reserve(size);
    }

    // [l, r) と [L, R) の共通部分に y = a*x + b を追加する。空区間なら何もしない。
    void add(int l, int r, long long a, long long b) {
        l = max(l, L);
        r = min(r, R);
        if (l >= r) return;
        Line f{a, b};
        if (ordered) {
            if (can_append(l, r, f)) {
                lefts.append(l, key(l));
                rights.append(r, key(r));
                prefix.push_back(f);
                return;
            }
            ordered = false;
            // 短い列は木に移し、以後の問い合わせを木だけで処理する。
            if (prefix.size() < 64) {
                for (int i = 0; i < (int)prefix.size(); ++i)
                    add_tree(lefts.xs[i], rights.xs[i], prefix[i]);
                prefix.clear();
            }
        }
        add_tree(l, r, f);
    }

    // x を覆う線分がなければ最小値は LLONG_MAX、最大値は LLONG_MIN。
    long long query(int x) {
        if (x < L || R <= x) return worst;
        long long ans = prefix.empty() ? worst : query_prefix(x);
        if (ordered) return ans;
        int k = bucket_index(x);
        for (int p = (k + size) / 2; p; p >>= 1) {
            long long y = top[p](x);
            if (better(y, ans)) ans = y;
        }
        int id = index[k];
        if (id == -1) return ans;
        const Bucket& bucket = buckets[id];
        for (int i = 0; i < bucket.count; ++i) {
            const auto& [l, r, f] = bucket.items[i];
            if (unsigned(x) - l < unsigned(r) - l) {
                long long y = f(x);
                if (better(y, ans)) ans = y;
            }
        }
        if (bucket.overflow != -1) {
            auto& [tree, root] = extra[bucket.overflow];
            auto [y, fid] = tree.query(root, x);
            if (fid != -1 && better(y, ans)) ans = y;
        }
        return ans;
    }
};
