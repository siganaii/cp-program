#pragma once
#include "library/data-structure/FenwickTree01.hpp"
#include "library/data-structure/wavelet-matrix.hpp"

/// 静的な列の区間 LIS。要素の < は狭義弱順序とし、重複を許す。
/// 構築 O(N log^2 N)、クエリ O(log N)。構築時の追加領域は O(N)。
class StaticRangeLISQuery {
    WaveletMatrix<int> wm;

    // 各ラベルと carry の小さい方を残し、大きい方を次へ送る。
    // 各位置に入る carry は直前までの累積最大値なので、4 項ずつ計算できる。
    __attribute__((target("sse4.1")))
    static int propagate(int* labels, int len, int carry) {
        int j = 0;
        if (len >= 4) {
            __m128i c = _mm_set1_epi32(carry);
            for (; j <= len - 4; j += 4) {
                auto p = (__m128i*)(labels + j);
                auto v = _mm_loadu_si128(p);
                auto t = _mm_max_epi32(v, _mm_slli_si128(v, 4));
                t = _mm_max_epi32(t, _mm_slli_si128(t, 8));
                auto low = _mm_max_epi32(c, _mm_slli_si128(t, 4));
                _mm_storeu_si128(p, _mm_min_epi32(low, v));
                c = _mm_max_epi32(c, _mm_shuffle_epi32(t, 255));
            }
            carry = _mm_cvtsi128_si32(c);
        }
        for (; j < len; ++j) {
            int x = labels[j];
            labels[j] = min(carry, x);
            carry = max(carry, x);
        }
        return carry;
    }

    // tails[j] は長さ j+1 の増加部分列の最小末尾の添字。
    // 左端を l に制限したときの末尾列は labels[j] >= l の項を残したもの。
    template<class T>
    static bool sweep(const vector<T>& a, vector<int>& to) {
        int n = a.size(), len = 0;
        vector<int> tails(n), labels(n);
        int lg = bit_width(unsigned(n));
        constexpr int block = 256;
        long long work = 0;
        for (int i = 0; i < n; ++i) {
            if (i % block == 0) work = 0;
            if (!len || a[tails[len - 1]] < a[i]) {
                tails[len] = labels[len] = i;
                ++len;
                continue;
            }
            int j = len - 1;
            if (j && !(a[tails[j - 1]] < a[i])) {
                j = 0;
                for (int step = len - 1; step > 1; step -= step / 2) {
                    int mid = j + step / 2;
                    if (a[tails[mid - 1]] < a[i]) j = mid;
                }
            }
            // 長い走査が続くときは分割統治に切り替え、最悪計算量を保つ。
            work += len - j;
            if (work > block * 2 * lg * lg) return false;
            tails[j] = i;
            // 置き換え対象のうち最初の 1 項だけを各 l について同時に取り除く。
            int carry = exchange(labels[j], i);
            carry = propagate(labels.data() + j + 1, len - j - 1, carry);
            to[carry] = i;
        }
        return true;
    }

    // to[i] は、先頭 i を除いても LIS の長さが変わらなくなる最初の末尾位置。
    // 該当なしなら n。区間 [l, r) の最小削除数は #{i >= l : to[i] < r}。
    template<class T>
    static vector<int> build(const vector<T>& a) {
        int n = a.size();
        vector<int> to(n, n);
        if (sweep(a, to)) return to;
        fill(to.begin(), to.end(), n);
        // 昇順列 2 本なら、逆転する互いに素なペアの最大数 k が最小削除数。
        // 境界をまたぐ区間では k と左右の区間長の最小値になる。
        int cut = 1;
        while (cut < n && a[cut - 1] < a[cut]) ++cut;
        int end = cut + 1;
        while (end < n && a[end - 1] < a[end]) ++end;
        if (end == n) {
            int j = cut;
            for (int i = 0; i < cut && j < n; ++i) {
                if (a[i] < a[j]) continue;
                to[cut - 1 - (j - cut)] = j;
                ++j;
            }
            return to;
        }
        // 同値の要素には後ろから順位を付け、同じ値を 2 回選べないようにする。
        vector<int> order(n);
        iota(order.rbegin(), order.rend(), 0);
        stable_sort(order.begin(), order.end(), [&](int i, int j) { return a[i] < a[j]; });

        vector<int> from(n, -1), row(n), col(n), tmp(n);
        vector<char> available(n + 1);

        // 部分順列で表した削除数の min-plus 積。中間位置 k ごとに row[k] -> k -> col[k]。
        // 戻りがけに行と列をそれぞれ昇順に並べる。欠けた行は -1、列は n。
        auto product = [&](auto&& self, int l, int r) -> void {
            if (r - l == 1) {
                if (row[l] >= 0) to[row[l]] = col[l];
                return;
            }
            int m = (l + r) / 2;
            self(self, l, m);
            self(self, m, r);
            for (int i = l; i < r; ++i) available[col[i]] = i >= m;
            merge(col.begin() + l, col.begin() + m, col.begin() + m, col.begin() + r, tmp.begin());
            copy_n(tmp.begin(), r - l, col.begin() + l);

            // 右半分の列を候補にして行を降順に処理する。左の行は自分の列を
            // 加えて最小列を取り、右の行は自分の列が既に使われた場合だけ最小列を取る。
            // 最小候補は単調に進むので、各列を高々 1 回走査すればよい。
            int i = m, j = r, p = l;
            for (int t = r - l - 1; t >= 0; --t) {
                bool left = j == m || (i > l && row[i - 1] > row[j - 1]);
                int x = left ? row[--i] : row[--j];
                tmp[t] = x;
                if (x < 0) continue;
                while (p < r && !available[col[p]]) ++p;
                int first = p == r ? n : col[p];
                int& y = to[x];
                if (left) {
                    available[y] = true;
                    y = min(y, first);
                } else {
                    y = max(y, first);
                }
                available[y] = false;
            }
            copy_n(tmp.begin(), r - l, row.begin() + l);
        };

        // 値域を二分すると、削除数は min_k (左の削除数(l, k) + 右の削除数(k, r))。
        // 各側で対象外の位置は必ず削除するので、対応 i -> i を補う。
        auto divide = [&](auto&& self, int l, int r) -> void {
            if (r - l <= 1) return;
            int m = (l + r) / 2;
            self(self, l, m);
            self(self, m, r);
            if (order[m - 1] < order[m]) return; // 左右の LIS をそのまま連結できる。
            // 左側の対応を逆引きし、中間位置を元の添字順に並べる。
            for (int i = l; i < m; ++i) {
                int x = order[i];
                if (to[x] < n) from[to[x]] = x;
            }
            int i = l, j = m;
            for (int k = l; k < r; ++k) {
                bool left = j == r || (i < m && order[i] < order[j]);
                int x = left ? order[i++] : order[j++];
                tmp[k] = x;
                row[k] = left ? exchange(from[x], -1) : x;
                col[k] = left ? x : to[x];
            }
            copy(tmp.begin() + l, tmp.begin() + r, order.begin() + l);
            product(product, l, r);
        };
        divide(divide, 0, n);
        return to;
    }

public:
    template<class T>
    explicit StaticRangeLISQuery(const vector<T>& a) : wm(build(a)) {}

    /// 0 <= l <= r <= N。[l, r) の狭義最長増加部分列の長さを返す。空区間は 0。
    int query(int l, int r) const {
        assert(0 <= l && l <= r && r <= wm.n);
        return r - l - wm.range_freq(l, r, r);
    }

    /// 各 [l, r) の狭義 LIS 長を入力順に返す。0 <= l <= r <= N。空区間は 0。
    /// 時間 O(N log^2 N + Q log N)、空間 O(N + Q)。
    template<class T>
    static vector<int> query_batch(const vector<T>& a, const vector<pair<int, int>>& queries) {
        if (queries.empty()) return {};
        int n = a.size(), q = queries.size();
        auto to = build(a);
        vector<int> head(n, -1), ans(q);
        for (int i = 0; i < q; ++i) {
            auto [l, r] = queries[i];
            assert(0 <= l && l <= r && r <= n);
            if (l < r) ans[i] = exchange(head[l], i);
        }
        // to の有限値は相異なるので、左端を下げながら右端未満の個数を数える。
        FenwickTree_01 ends(n);
        for (int l = n - 1; l >= 0; --l) {
            if (to[l] < n) ends.add(to[l]);
            for (int i = head[l]; i >= 0; ) {
                int r = queries[i].second;
                i = exchange(ans[i], r - l - ends.prod(r - 1));
            }
        }
        return ans;
    }
};
