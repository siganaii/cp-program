#pragma once
#include "library/misc/radix-sort.hpp"

/// 静的な重み付き点集合の矩形和。構築・空間 O(N log(N+2))、クエリ O(log(N+2))。
/// 座標 T は < と == が整合すること。重み S は S{} を零元とし、累積和・差が S に収まること。
template<class T, class S = long long>
class RectangleSum {
    static constexpr bool integer = is_integral_v<T> && !is_same_v<T, bool> && sizeof(T) <= 8;
    struct Axis {
        vector<T> keys;
        vector<int> bucket;
        int shift = 0;

        // 符号付き座標の両端にまたがる差も符号なしで求める。
        unsigned long long offset(T x) const {
            return (unsigned long long)x - (unsigned long long)keys.front();
        }
        void build() {
            if constexpr (integer) {
                if (keys.empty()) return;
                // 上位ビットで二分探索の範囲を絞る。表の大きさは O(keys.size())。
                shift = max(0, int(bit_width(offset(keys.back()))) - int(bit_width(keys.size())));
                bucket.assign((offset(keys.back()) >> shift) + 2, 0);
                for (T x : keys) ++bucket[(offset(x) >> shift) + 1];
                partial_sum(bucket.begin(), bucket.end(), bucket.begin());
            }
        }
        int lower(const T& x) const {
            auto first = keys.begin(), last = keys.end();
            if constexpr (integer) {
                if (x <= keys.front()) return 0;
                if (keys.back() < x) return keys.size();
                auto b = offset(x) >> shift;
                first = keys.begin() + bucket[b];
                last = keys.begin() + bucket[b + 1];
            }
            return lower_bound(first, last, x) - keys.begin();
        }
    };
    struct Point { T x, y; S w; };
    struct Level {
        struct Block { unsigned long long mask = 0; int before = 0; };
        vector<Block> blocks;
        vector<S> pref;
        int zeros = 0;

        __attribute__((always_inline)) int rank0(unsigned i) const {
            const auto& b = blocks[i / 64];
            return b.before + __builtin_popcountll(b.mask & ((1ULL << (i % 64)) - 1));
        }
    };
    vector<Point> points;
    Axis xs, ys;
    vector<Level> levels;
    bool built = false;

    __attribute__((always_inline)) S query(int l, int r, int low, int high) const {
        int h = int(levels.size()) - 1;
        // 上下端の共通ビットでは加算分が相殺される。分岐後は両端を並行して追う。
        int split = int(bit_width(unsigned(low ^ high))) - 1;
        for (; h > split; --h) {
            const auto& v = levels[h];
            int l0 = v.rank0(l), r0 = v.rank0(r);
            if (high >> h & 1) {
                l += v.zeros - l0;
                r += v.zeros - r0;
            } else l = l0, r = r0;
            if (l == r) return S{};
        }
        int a = l, b = r;
        S hi{}, lo{};
        for (; h >= 0; --h) {
            const auto& v = levels[h];
            int l0 = v.rank0(l), r0 = v.rank0(r);
            int a0 = v.rank0(a), b0 = v.rank0(b);
            if (high >> h & 1) {
                hi += v.pref[r0] - v.pref[l0];
                l += v.zeros - l0;
                r += v.zeros - r0;
            } else l = l0, r = r0;
            if (low >> h & 1) {
                lo += v.pref[b0] - v.pref[a0];
                a += v.zeros - a0;
                b += v.zeros - b0;
            } else a = a0, b = b0;
        }
        return hi - lo;
    }

#if defined(__x86_64__) && !defined(__POPCNT__)
    __attribute__((target("popcnt"))) S query_popcnt(int l, int r, int low, int high) const {
        return query(l, r, low, high);
    }
#endif

public:
    /// 同一座標の点もすべて加算する。追加後は prod の前に build が必要。
    void add_point(T x, T y, S w) {
        points.push_back({x, y, w});
        built = false;
    }

    void build() {
        int n = points.size();
        if constexpr (integer) radix_sort(points, [](const Point& p) { return p.x; });
        else sort(points.begin(), points.end(), [](const Point& a, const Point& b) { return a.x < b.x; });
        xs.keys.clear();
        ys.keys.clear();
        xs.keys.reserve(n);
        ys.keys.reserve(n);
        for (const auto& p : points) {
            xs.keys.push_back(p.x);
            ys.keys.push_back(p.y);
        }
        auto& keys = ys.keys;
        if constexpr (integer) radix_sort(keys);
        else sort(keys.begin(), keys.end());
        keys.erase(unique(keys.begin(), keys.end()), keys.end());
        xs.build();
        ys.build();

        vector<pair<int, S>> cur(n), next(n);
        for (int i = 0; i < n; ++i) cur[i] = {ys.lower(points[i].y), points[i].w};
        // 右端の順位 keys.size() も表現できる段数にする。
        levels.clear();
        levels.resize(bit_width(keys.size()));
        for (int h = int(levels.size()) - 1; h >= 0; --h) {
            auto& v = levels[h];
            v.blocks.resize(n / 64 + 1);
            int i = 0;
            for (auto& block : v.blocks) {
                int len = min(n - i, 64);
                unsigned long long mask = 0;
                for (int j = 0; j < len; ++j)
                    mask |= (1ULL - (cur[i + j].first >> h & 1)) << j;
                block = {mask, v.zeros};
                v.zeros += popcount(mask);
                i += len;
            }
            // この段で 0 側に進む点だけの累積和を持つ。
            v.pref.resize(v.zeros + 1);
            int zero = 0, one = v.zeros;
            for (const auto& p : cur) {
                int bit = p.first >> h & 1;
                next[bit ? one : zero] = p;
                one += bit;
                zero += 1 - bit;
            }
            for (int j = 0; j < zero; ++j) v.pref[j + 1] = v.pref[j] + next[j].second;
            cur.swap(next);
        }
        built = true;
    }

    /// build 後に [l, r) × [d, u) の重みの和を返す。空矩形は S{}。
    S prod(T l, T r, T d, T u) const {
        assert(built);
        if (points.empty() || !(l < r && d < u)) return S{};
        int left = xs.lower(l), right = xs.lower(r);
        if (left == right) return S{};
        int low = ys.lower(d), high = ys.lower(u);
        if (low == high) return S{};
#if defined(__x86_64__) && !defined(__POPCNT__)
        if (__builtin_cpu_supports("popcnt")) return query_popcnt(left, right, low, high);
#endif
        return query(left, right, low, high);
    }
};
