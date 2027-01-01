#pragma once
#include "library/misc/radix-sort.hpp"

/// Mo 法。Q 個のクエリの並べ替えと追加領域は O(Q)。
/// 初期ブロック幅での端点の移動回数は O(N√Q + Q)。
struct Mo {
    int width;
    vector<int> left, right, order;
    int nl = 0, nr = 0;

    Mo(int N, int Q) : order(Q) {
        width = max(1, int(N / max(1.0, sqrt(Q * 2.0 / 3.0))));
        left.reserve(Q);
        right.reserve(Q);
        iota(order.begin(), order.end(), 0);
    }

    /// 半開区間 [l, r) を登録する。0 <= l <= r <= N。空区間も可。
    void insert(int l, int r) {
        left.push_back(l);
        right.push_back(r);
    }

    /// Q 個の登録後に、空区間 [0, 0) から開始する。
    /// 追加・削除時は対象の添字、rem にはクエリの登録番号 (0-indexed) を渡す。
    template<class AL, class AR, class DL, class DR, class REM>
    void run(const AL& add_left, const AR& add_right, const DL& delete_left,
             const DR& delete_right, const REM& rem) {
        assert(left.size() == order.size() && right.size() == order.size());
        sort_queries();
        nl = nr = 0;
        for (int i : order) {
            int l = left[i], r = right[i];
            while (nl > l) add_left(--nl);
            while (nr < r) add_right(nr++);
            while (nl < l) delete_left(nl++);
            while (nr > r) delete_right(--nr);
            rem(i);
        }
    }

private:
    void sort_queries() {
        int q = order.size();
        if (q <= 1) return;
        int n = *max_element(right.begin(), right.end());
        // 左端のブロックごとに (右端, 左端) の昇順と降順を交互に使う。
        if (n <= 2LL * q) {
            vector<int> starts(size_t(n) + 1), ends(size_t(n) + 2);
            vector<int> blocks(size_t(n / width) + 2), tmp(q);
            for (int i = 0; i < q; ++i) {
                ++starts[left[i]];
                ++ends[right[i] + 1];
                ++blocks[left[i] / width];
            }
            partial_sum(starts.begin(), starts.end(), starts.begin());
            partial_sum(ends.begin(), ends.end(), ends.begin());
            partial_sum(blocks.begin(), blocks.end(), blocks.begin());
            for (int i = q - 1; i >= 0; --i) order[--starts[left[i]]] = i;
            for (int i : order) tmp[ends[right[i]]++] = i;
            for (int i : tmp) order[--blocks[left[i] / width]] = i;
            for (size_t b = 0; b + 1 < blocks.size(); b += 2)
                reverse(order.begin() + blocks[b], order.begin() + blocks[b + 1]);
        } else {
            // 端点が疎なときは N に比例する配列を作らず、3 キーを 64 bit にまとめる。
            vector<unsigned long long> key(q);
            unsigned long long span = (n + 1ULL) * width;
            for (int i = 0; i < q; ++i) {
                int b = left[i] / width;
                auto x = 1ULL * right[i] * width + left[i] % width;
                key[i] = b * span + (b & 1 ? span - 1 - x : x);
            }
            radix_sort(order, [&](int i) { return key[i]; });
        }

        // 短い移動が多いときは、並べ直すコストを避ける。
        auto dist = [&](int i, int j) {
            int a = order[i], b = order[j];
            return 1LL * abs(left[a] - left[b]) + abs(right[a] - right[b]);
        };
        long long moves = 0;
        for (int i = 1; i < q; ++i) moves += dist(i - 1, i);
        if (moves < 128LL * (q - 1)) return;

        // 連続する 2, 3 件の順序を反転し、前後を含む移動距離が縮む場合だけ採用する。
        for (int i = 0; i < q - 3; ++i) {
            for (int j = i + 2; j <= min(i + 3, q - 2); ++j) {
                if (dist(i, j) + dist(i + 1, j + 1) < dist(i, i + 1) + dist(j, j + 1))
                    swap(order[i + 1], order[j]);
            }
        }
    }
};
