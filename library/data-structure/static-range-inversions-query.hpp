#pragma once
#include "library/data-structure/FenwickTree01.hpp"
#include "library/misc/radix-sort.hpp"

/// 各 [l, r) の転倒数 (l <= i < j < r かつ a[j] < a[i] となる組数) を入力順に返す。
/// 0 <= l <= r <= N。空区間は 0。要素の < は狭義弱順序とし、重複を許す。
/// N = a.size(), Q = queries.size()。時間 O((N + Q)√N)、空間 O(N + Q)。
template<class T>
vector<long long> static_range_inversions_query(const vector<T>& a, const vector<pair<int, int>>& queries) {
    int n = 0, q = queries.size();
    vector<long long> ans(q);
    for (int i = 0; i < q; ++i) {
        auto [l, r] = queries[i];
        assert(0 <= l && l <= r && r <= (int)a.size());
        if (r - l > 16) n = max(n, r);
        else {
            for (int j = l; j < r; ++j)
                for (int k = l; k < j; ++k) ans[i] += a[j] < a[k];
        }
    }
    if (!n) return ans;

    // 同値なら元の添字順に順位を付け、転倒数を保ったまま順列にする。
    vector<int> pos(n), rank(n);
    iota(pos.begin(), pos.end(), 0);
    if constexpr (is_integral_v<T> && !is_same_v<T, bool> && sizeof(T) <= 8)
        radix_sort(pos, [&](int i) { return a[i]; });
    else
        stable_sort(pos.begin(), pos.end(), [&](int i, int j) { return a[i] < a[j]; });
    for (int i = 0; i < n; ++i) rank[pos[i]] = i;

    // 転倒 (i,j) のうち j < r の個数から i < l の個数を引く。
    // 引きすぎた i < l, r <= j の組を右端の降順に走査して足し戻す。
    FenwickTree_01 seen(n);
    vector<long long> right(n + 1), left(n + 1);
    for (int i = 0; i < n; ++i) {
        int x = rank[i], less = seen.prod(x);
        right[i + 1] = right[i] + (i - less);
        left[i + 1] = left[i] + (x - less);
        seen.add(x);
    }
    int first = n, m = 0;
    vector<int> head(n + 1, -1), next(q);
    for (int i = 0; i < q; ++i) {
        auto [l, r] = queries[i];
        if (r - l <= 16) continue;
        ans[i] = right[r] - left[l];
        if (l && r < n) {
            next[i] = exchange(head[r], i);
            first = min(first, r);
            ++m;
        }
    }
    if (first == n) return ans;

    auto sweep = [&]<class Acc, class Count>() {
        int shift = bit_width(unsigned(n)) / 2;
        int width = 1 << shift;
        // 更新が主なら順位ブロックを狭くし、クエリが多いほど内積を短くする。
        int step = max(16, int(sqrt(n / 6.0 + min(0.5 * m, 2.0 * n))));
        int rows = (n - 1) / width + 1, cols = ((n - 1) / step + 16) & ~15;
        vector<Count> id(n);
        // freq[row] は添字ブロック row より前にある各順位ブロックの要素数。
        vector<Count> freq(size_t(rows + 1) * cols);
        for (int i = 0; i < n; ++i) {
            id[i] = rank[i] / step;
            ++freq[size_t((i >> shift) + 1) * cols + id[i]];
        }
        for (size_t i = 2 * cols; i < freq.size(); ++i) freq[i] += freq[i - cols];

        // i < r では val[i] + tag[id[i]] が [r,n) にある a[i] 未満の要素数。
        vector<Count> tag(cols);
        vector<int> val(n);
        vector<Acc> partial(rows);
        vector<unsigned long long> active((n + 63) / 64, ~0ULL);
        vector<int> last(rows + 1, -1);
        vector<Acc> cache(rows + 1);
        for (int r = n - 1; r >= first; --r) {
            // 16 bit の積和を使えるよう、加算値が上限に達するたびに実体化する。
            if constexpr (is_same_v<Count, short>) {
                if (r + 1 < n && (n - 1 - r) % 32767 == 0) {
                    for (int i = 0; i < n; ++i) {
                        val[i] += tag[id[i]];
                        partial[i >> shift] += tag[id[i]];
                    }
                    fill(tag.begin(), tag.end(), 0);
                }
            }
            int x = rank[r], b = id[r];
            active[x >> 6] &= ~(1ULL << (x & 63));
            int lo = b * step, hi = min(n, lo + step), delta = -1;
            if (x - lo < hi - x) hi = x;
            else lo = x + 1, ++b, delta = 1;
            for (int j = b; j < cols; ++j) ++tag[j];

            // 順位ブロックの近い端との差だけを個別に更新する。
            auto update = [&](int i) {
                val[i] += delta;
                partial[i >> shift] += delta;
            };
            if (r > n - n / 3) {
                for (int j = lo; j < hi; ++j) update(pos[j]);
            } else {
                for (int j = lo; j < hi; j = (j | 63) + 1) {
                    auto mask = active[j >> 6] & (~0ULL << (j & 63));
                    if (hi - (j & ~63) < 64) mask &= (1ULL << (hi & 63)) - 1;
                    while (mask) {
                        update(pos[(j & ~63) + __builtin_ctzll(mask)]);
                        mask &= mask - 1;
                    }
                }
            }

            // 最寄りの境界までの和を内積で求め、端数だけ直接補正する。
            for (int i = head[r]; i != -1; i = next[i]) {
                int l = queries[i].first, row = (l + width / 2) >> shift;
                int cut = min(n, row * width);
                if (last[row] != r) {
                    last[row] = r;
                    Acc total = 0;
                    const Count* f = freq.data() + size_t(row) * cols;
                    using Product = conditional_t<is_same_v<Count, short>, int, long long>;
                    for (int j = 0; j < cols; ++j) total += Product(tag[j]) * f[j];
                    for (int j = 0; j < row; ++j) total += partial[j];
                    cache[row] = total;
                }
                Acc rest = 0;
                int end = max(cut, l);
                for (int j = min(cut, l); j < end; ++j) rest += val[j] + tag[id[j]];
                ans[i] += cut <= l ? cache[row] + rest : cache[row] - rest;
            }
        }
    };
    // 足し戻す組数は l*(n-r) <= n²/4。途中の和は符号なし整数の剰余でよい。
    if (n <= 131071) sweep.template operator()<unsigned, short>();
    else sweep.template operator()<long long, int>();
    return ans;
}
