#pragma once

/// 重複を許す両端優先度付きキュー。Compare は狭義弱順序で、既定では昇順。
/// 最小・最大の参照は O(1)、追加・削除は O(log N)（vector の拡張は償却）。
template<class T, class Compare = less<T>>
class IntervalHeap {
    vector<T> a;
    [[no_unique_address]] Compare cmp;

    // 偶数位置が区間の下端、次の位置が上端。末尾が単独なら両端を兼ねる。
    bool order_pair(size_t i) {
        if (i + 1 == a.size() || !cmp(a[i + 1], a[i])) return false;
        swap(a[i], a[i + 1]);
        return true;
    }

    template<bool high>
    void down(size_t i) {
        const size_t n = a.size();
        size_t j = 2 * i + 2;
        if (j >= n) return;
        auto better = [&](const T& x, const T& y) {
            return high ? cmp(y, x) : cmp(x, y);
        };
        T v = static_cast<T&&>(a[i + high]);
        while (j + 3 < n) {
            size_t k = j + high;
            if (better(a[k + 2], a[k])) k += 2;
            if (!better(a[k], v)) break;
            a[i + high] = static_cast<T&&>(a[k]);
            if (better(a[k ^ 1], v)) swap(v, a[k ^ 1]);
            i = k - high;
            j = 2 * i + 2;
        }
        a[i + high] = static_cast<T&&>(v);
        // 末尾の子が 1 区間だけ、または右の子が単独のとき。
        if (j < n && j + 3 >= n) {
            size_t k = j + (high && j + 1 < n);
            if (j + 2 < n && better(a[j + 2], a[k])) k = j + 2;
            if (better(a[k], a[i + high])) {
                swap(a[k], a[i + high]);
                order_pair(k & ~size_t(1));
            }
        }
    }

    template<bool high>
    T pop() {
        assert(!empty());
        size_t i = high && a.size() > 1;
        T x = static_cast<T&&>(a[i]);
        if (i + 1 < a.size()) a[i] = static_cast<T&&>(a.back());
        a.pop_back();
        down<high>(0);
        return x;
    }

public:
    explicit IntervalHeap(Compare comp = Compare()) : cmp(comp) {}
    /// 未ソートの列から重複を残して O(N) で構築する。
    explicit IntervalHeap(vector<T> v, Compare comp = Compare()) : cmp(comp) {
        build(static_cast<vector<T>&&>(v));
    }
    /// 現在の要素を破棄し、未ソートの列から O(N) で再構築する。
    void build(vector<T> v) {
        a.swap(v);
        for (size_t k = a.size() / 2; k > 0; --k) {
            size_t i = 2 * (k - 1);
            order_pair(i);
            down<false>(i);
            down<true>(i);
        }
    }

    size_t size() const { return a.size(); }
    bool empty() const { return a.empty(); }
    void reserve(size_t n) { a.reserve(n); }
    void clear() { a.clear(); }

    /// x を 1 個追加する。同値の要素も追加できる。
    void push(T x) {
        size_t i = a.size();
        a.push_back(static_cast<T&&>(x));
        if ((i & 1) && order_pair(i - 1)) --i;
        while (i >= 2) {
            size_t p = (i - 2) / 4 * 2;
            if (cmp(a[p + 1], a[i])) ++p;
            else if (!cmp(a[i], a[p])) break;
            swap(a[i], a[p]);
            i = p;
        }
    }

    /// Compare 順の最小値を参照する。空でないこと。
    typename vector<T>::const_reference min() const {
        assert(!empty());
        return a[0];
    }
    /// Compare 順の最大値を参照する。空でないこと。
    typename vector<T>::const_reference max() const {
        assert(!empty());
        return a[a.size() > 1];
    }
    /// 最小値を 1 個削除してその値を返す。空でないこと。
    T pop_min() { return pop<false>(); }
    /// 最大値を 1 個削除してその値を返す。空でないこと。
    T pop_max() { return pop<true>(); }
};
