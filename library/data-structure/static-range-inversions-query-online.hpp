#pragma once
#include "library/data-structure/FenwickTree01.hpp"
#include "library/misc/radix-sort.hpp"

/// 静的な列の区間転倒数。要素の < は狭義弱順序とし、重複を許す。
/// 構築 O(N√N)、空間 O(N + N√N/64) ワード、クエリ O(√N)。
class StaticRangeInversionsQuery {
    int n, stride, half, width, cols, words;
    struct Entry { int value, index; };
    vector<Entry> sorted;
    vector<int> rank, higher;
    vector<unsigned long long> bits;
    vector<long long> prefix, table;

    int boundary(int b) const { return min(n, b * width); }

    // C(p,x) = #{i < p, j < x : rank[i] > rank[j]}。p は b 番目の境界。
    // 標本点から x までの差分は、順位のビット列から 1 項ずつ求める。
    long long from_boundary(int b, int x) const {
        int k = (x + stride / 2) / stride, y = min(n, k * stride);
        long long delta = 0;
        for (int i = min(x, y); i < max(x, y); ++i) {
            int v = rank[i];
            size_t j = size_t(b) * words + (v >> 6);
            delta += higher[j] + __builtin_popcountll((bits[j] >> (v & 63)) >> 1);
        }
        return table[size_t(b) * cols + k] + (x < y ? -delta : delta);
    }

public:
    template<class T>
    explicit StaticRangeInversionsQuery(const vector<T>& a)
        : n(a.size()), sorted(n), rank(n), prefix(n + 1) {
        stride = max(1, int(sqrt(n) / 10 + 0.5));
        half = 3 * stride;
        width = 2 * half;
        cols = (n + stride - 1) / stride + 1;
        words = (n + 63) / 64;
        int rows = (n + width - 1) / width + 1;
        table.resize(size_t(rows) * cols);
        bits.resize(size_t(rows) * words);
        higher.resize(bits.size());

        // 同値なら添字順に順位を付ける。各半ブロック内でも順位順に並べておく。
        vector<int> pos(n);
        iota(pos.begin(), pos.end(), 0);
        if constexpr (is_integral_v<T> && !is_same_v<T, bool> && sizeof(T) <= 8)
            radix_sort(pos, [&](int i) { return a[i]; });
        else
            stable_sort(pos.begin(), pos.end(), [&](int i, int j) { return a[i] < a[j]; });
        vector<int> next((n + half - 1) / half), group(n);
        for (int b = 0; b < (int)next.size(); ++b) next[b] = b * half;
        for (int v = 0; v < n; ++v) {
            int i = pos[v];
            rank[i] = v;
            sorted[next[i / half]++] = {v, i};
            group[v] = i / stride;
        }
        FenwickTree_01 seen(n);
        for (int i = 0; i < n; ++i) {
            prefix[i + 1] = prefix[i] + (i - seen.prod(rank[i]));
            seen.add(rank[i]);
        }

        for (int b = 1; b < rows; ++b) {
            int p = boundary(b);
            // [0,p) に出現する順位と、各ワードより上位のワードの合計個数。
            auto mask = bits.data() + size_t(b) * words;
            copy_n(mask - words, words, mask);
            for (int i = (b - 1) * width; i < p; ++i)
                mask[rank[i] >> 6] |= 1ULL << (rank[i] & 63);
            int count = 0;
            for (int j = words - 1; j >= 0; --j) {
                higher[size_t(b) * words + j] = count;
                count += __builtin_popcountll(mask[j]);
            }

            // 順位の降順に、各 j への寄与を集計し C(p, k*stride) を作る。
            auto row = table.data() + size_t(b) * cols;
            count = 0;
            for (int v = n - 1; v >= 0; --v) {
                row[group[v] + 1] += count;
                count += pos[v] < p;
            }
            partial_sum(row, row + cols, row);
        }
    }

    /// 0 <= l <= r <= N。[l, r) で i < j かつ a[j] < a[i] となる組数を返す。空区間は 0。
    long long query(int l, int r) const {
        assert(0 <= l && l <= r && r <= n);
        if (r - l <= 1) return 0;
        if (!l) return prefix[r];
        int b = (l + half) / width, c = (r + half) / width;
        int left = boundary(b), right = boundary(c);

        // C(l,r) のうち両端の差分以外は C(left,r) + C(l,right) - C(left,right)。
        // C(x,y) + C(y,x) = xy - min(x,y) で右端が境界の項を転置する。
        // [0,l) と [l,r) をまたぐ転倒数は C(l,r) - C(l,l)。
        long long ans = prefix[r] - prefix[l] + 1LL * l * (l - 1) / 2;
        if (l == left) return ans - from_boundary(b, r);
        if (r == right) return ans - 1LL * l * (r - 1) + from_boundary(c, l);
        ans -= from_boundary(b, r) + 1LL * (l - left) * right
             - min(l, right) + left - from_boundary(c, l)
             + table[size_t(c) * cols + (left + stride - 1) / stride];

        // 端点と最寄りの境界の間はそれぞれ半ブロックに収まる。
        int i = l / half * half, j = r / half * half;
        int end = min(n, i + half), last = min(n, j + half);
        int count = 0;
        long long delta = 0;
        for (; i < end; ++i) {
            auto [value, index] = sorted[i];
            if ((index < l) != (left < l)) continue;
            while (j < last && sorted[j].value < value) {
                int x = sorted[j++].index;
                count += (x < r) == (right < r);
            }
            delta += count;
        }
        return (l < left) == (r < right) ? ans - delta : ans + delta;
    }
};
