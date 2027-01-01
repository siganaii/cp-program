#pragma once
#include "library/misc/radix-sort.hpp"

/// 静的な列の区間最頻値。T の < による同値関係と == が一致すること。
/// 構築 O(N√N)、空間 O(N)、クエリ O(√N)。2 種類以下なら構築 O(N)、クエリ O(1)。
template<class T>
class StaticRangeModeQuery {
    int n, second = 0, width = 1, height = 0, peak = 0;
    vector<T> a;
    vector<int> pos, heavy, prefix, rise;
    vector<unsigned short> prefix16;
    // pos[rank] == i。同じ値の出現位置が前後に before, after 個並ぶ。
    struct Occurrence { int rank, before, after; };
    vector<Occurrence> occ;

    // 完全なブロック内の頻出値だけを比較する。
    pair<int, int> frequent(int left, int right) const {
        int h = heavy.size();
        if (!prefix16.empty()) {
            // 上位 16 bit に度数、下位 16 bit に ID を入れて一度に最大値を求める。
            int stride = (h + 15) & ~15;
            auto x = prefix16.data() + size_t(left) * stride;
            auto y = prefix16.data() + size_t(right) * stride;
            unsigned best = 0;
            for (int i = 0; i < stride; ++i)
                best = max(best, (unsigned(y[i] - x[i]) << 16) | unsigned(i));
            if (best < 65536) return {0, 0};
            return {heavy[best & 65535], int(best >> 16)};
        }
        const int *x = prefix.data() + size_t(left) * h;
        const int *y = prefix.data() + size_t(right) * h;
        int win = 0;
        for (int i = 1; i < h; ++i)
            if (y[i] - x[i] > y[win] - x[win]) win = i;
        return {heavy[win], y[win] - x[win]};
    }

public:
    explicit StaticRangeModeQuery(vector<T> v) : n(v.size()) {
        a.swap(v);
        while (second < n && a[second] == a[0]) ++second;
        if (second == n) return;
        int p = second + 1;
        while (p < n && (a[p] == a[0] || a[p] == a[second])) ++p;
        if (p == n) {
            prefix.resize(size_t(n) + 1);
            for (int i = 0; i < n; ++i) prefix[i + 1] = prefix[i] + (a[i] == a[second]);
            return;
        }

        pos.resize(n);
        iota(pos.begin(), pos.end(), 0);
        if constexpr (is_integral_v<T> && !is_same_v<T, bool> && sizeof(T) <= 8)
            radix_sort(pos, [&](int i) { return a[i]; });
        else
            stable_sort(pos.begin(), pos.end(), [&](int i, int j) { return a[i] < a[j]; });
        vector<int> start{0};
        for (int i = 1; i < n; ++i)
            if (!(a[pos[i - 1]] == a[pos[i]])) start.push_back(i);
        int kinds = start.size();
        if (kinds == n) {
            peak = 1;
            return;
        }
        start.push_back(n);
        int limit = kinds <= 512 && n / kinds >= 16 ? 0 : int(sqrt(n));
        occ.resize(n);
        for (int i = 0; i < kinds; ++i) {
            int l = start[i], r = start[i + 1];
            peak = max(peak, r - l);
            if (r - l > limit) heavy.push_back(pos[l]);
            else height = max(height, r - l);
            for (int k = l; k < r; ++k) occ[pos[k]] = {k, k - l, r - k - 1};
        }

        // 各境界に頻出値 h 個の累積度数と、残りの値の頻度別初到達位置を持つ。
        int h = heavy.size();
        width = (height + 3) / 4;
        if (h) width = max({width, 16, (h + 15) / 16});
        int blocks = (n - 1) / width + 1;
        auto build_prefix = [&](auto& table, int stride) {
            table.resize((size_t(blocks) + 1) * stride);
            for (int i = 0; i < h; ++i) {
                auto [rank, before, after] = occ[heavy[i]];
                for (int j = 0; j <= after; ++j)
                    ++table[size_t(pos[rank + j] / width + 1) * stride + i];
            }
            for (size_t i = stride; i < table.size(); ++i) table[i] += table[i - stride];
        };
        if (peak <= 65535) build_prefix(prefix16, (h + 15) & ~15);
        else build_prefix(prefix, h);

        if (!height) return;
        rise.assign(size_t(blocks) * height, n);
        for (int i = 0; i < kinds; ++i) {
            int l = start[i], r = start[i + 1];
            if (r - l > limit) continue;
            // 同じブロック内ではこの値の初出から数えれば十分。
            for (int k = l; k < r; ++k) {
                int b = pos[k] / width;
                if (k > l && pos[k - 1] / width == b) continue;
                int* row = rise.data() + size_t(b) * height;
                for (int j = 0; j < r - k; ++j) row[j] = min(row[j], pos[k + j]);
            }
        }
        for (int b = blocks - 2; b >= 0; --b) {
            int* row = rise.data() + size_t(b) * height;
            for (int j = 0; j < height; ++j) row[j] = min(row[j], row[j + height]);
        }
    }

    /// 0 <= l < r <= N。[l, r) の {最頻値, 出現回数} を返す。同率ならどれか一つ。
    pair<T, int> query(int l, int r) const {
        assert(0 <= l && l < r && r <= n);
        if (second == n) return {a[0], r - l};
        if (peak == 0) {
            int y = prefix[r] - prefix[l], x = r - l - y;
            return {a[x >= y ? 0 : second], max(x, y)};
        }
        if (peak == 1) return {a[l], 1};

        int first = l / width + (l % width != 0);
        int mid = min(unsigned(first) * width, unsigned(r)), mode = l, freq = 0;
        if (mid < r && height) {
            // 第 k 回の初到達位置が r 未満なら [mid, r) に k 回出る値がある。
            const int* row = rise.data() + size_t(first) * height;
            freq = lower_bound(row, row + height, r) - row;
            if (freq) mode = row[freq - 1];
        }
        if (mid < r && !heavy.empty()) {
            int last = r / width;
            auto [index, count] = frequent(first, last);
            if (count > freq) mode = index, freq = count;
            // 右端は頻出値だけが最大頻度を更新し得る。
            for (int i = last * width; i < r; ++i) {
                auto [rank, before, after] = occ[i];
                if (before >= freq && pos[rank - freq] >= mid) mode = i, ++freq;
            }
        }
        for (int i = mid - 1; i >= l; --i) {
            auto [rank, before, after] = occ[i];
            if (after >= freq && pos[rank + freq] < r) mode = i, ++freq;
        }
        return {a[mode], freq};
    }
};
