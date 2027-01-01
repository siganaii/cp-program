#pragma once
#include "library/data-structure/FenwickTree01.hpp"
#include "library/misc/radix-sort.hpp"

/// 各クエリ [l, r) に現れる異なる値の個数を入力順に返す。空区間は 0。
/// 0 <= l <= r <= N。T の < による同値関係と == が一致すること。
/// N = a.size(), Q = queries.size()。時間 O((N + Q) log(N + 2))、空間 O(N + Q)。
template<class T>
vector<int> static_range_count_distinct(const vector<T>& a, const vector<pair<int, int>>& queries) {
    if (queries.empty()) return {};
    int n = a.size(), q = queries.size();
    vector<int> previous(n, -1);
    auto find_previous = [&] {
        if constexpr (is_integral_v<T> && sizeof(T) <= 8) {
            if (n < 2) return;
            int bits = bit_width(unsigned(n - 1)) + 1;
            vector<int> last(1ULL << bits, -1);
            // 衝突が合計 N 回に達したら安定ソートに切り替える。
            int budget = n;
            for (int i = 0; i < n; ++i) {
                unsigned long long h = (unsigned long long)a[i] * 0x9e3779b97f4a7c15ULL;
                size_t pos = h >> (64 - bits);
                while (last[pos] >= 0 && a[last[pos]] != a[i]) {
                    if (--budget == 0) break;
                    pos = (pos + 1) & (last.size() - 1);
                }
                if (!budget) break;
                previous[i] = exchange(last[pos], i);
            }
            if (budget) return;
            fill(previous.begin(), previous.end(), -1);
        }
        vector<int> order(n);
        iota(order.begin(), order.end(), 0);
        if constexpr (is_integral_v<T> && !is_same_v<T, bool> && sizeof(T) <= 8)
            radix_sort(order, [&](int i) { return a[i]; });
        else
            stable_sort(order.begin(), order.end(), [&](int i, int j) { return a[i] < a[j]; });
        for (int k = 1; k < n; ++k) {
            int i = order[k - 1], j = order[k];
            if (a[i] == a[j]) previous[j] = i;
        }
    };
    find_previous();

    vector<int> offset(n + 2), ans(q);
    for (auto [l, r] : queries) {
        assert(0 <= l && l <= r && r <= n);
        ++offset[r];
    }
    partial_sum(offset.begin(), offset.end(), offset.begin());
    vector<pair<int, int>> order(q);
    for (int i = 0; i < q; ++i) {
        auto [l, r] = queries[i];
        order[--offset[r]] = {l, i};
    }

    FenwickTree_01 repeated(n);
    int distinct = 0;
    for (int r = 1; r <= n; ++r) {
        int p = previous[r - 1];
        if (p < 0) ++distinct;
        else repeated.add(p);
        for (int k = offset[r]; k < offset[r + 1]; ++k) {
            auto [l, i] = order[k];
            // [0, r) の最終出現位置のうち、[0, l) にあるものを除く。
            ans[i] = distinct - l + repeated.prod(l - 1);
        }
    }
    return ans;
}
