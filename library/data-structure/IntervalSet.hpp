#pragma once

/// 整数の集合を互いに離れた極大な半開区間 [l, r) で管理する。隣接区間も併合する。
/// T は bool 以外の整数型。l <= r とし、T の最大値は右端に使えるが集合には入らない。
/// 区間数を N、操作で触れる区間数を K として検索 O(log N)、更新は償却 O(log N + K)。
template<class T = long long>
class IntervalSet {
    using Interval = pair<T, T>;
    // 左端と右端の順序は一致する。右端で探せば直前の区間を調べずに済む。
    struct ByRight {
        bool operator()(const Interval& a, const Interval& b) const {
            return a.second < b.second;
        }
    };
    set<Interval, ByRight> ranges;

public:
    using const_iterator = typename set<Interval, ByRight>::const_iterator;
    using length_type = make_unsigned_t<T>;

private:
    length_type total = 0;
    static length_type length(T l, T r) {
        return length_type(r) - length_type(l);
    }
    void replace(const_iterator it, const_iterator hint, T l, T r) {
        auto node = ranges.extract(it);
        node.value() = {l, r};
        ranges.insert(hint, static_cast<decltype(node)&&>(node));
    }
    void swap_with(IntervalSet& other) noexcept {
        ranges.swap(other.ranges);
        swap(total, other.total);
    }

public:
    IntervalSet() = default;
    IntervalSet(const IntervalSet&) = default;
    IntervalSet& operator=(const IntervalSet&) = default;
    IntervalSet(IntervalSet&& other) noexcept { swap_with(other); }
    IntervalSet& operator=(IntervalSet&& other) noexcept {
        swap_with(other);
        return *this;
    }

    /// size は区間数、total_length は含まれる整数の個数。ともに O(1)。
    size_t size() const { return ranges.size(); }
    length_type total_length() const { return total; }
    bool empty() const { return ranges.empty(); }
    void clear() {
        ranges.clear();
        total = 0;
    }
    /// 区間を左端の昇順に列挙する。更新で変更・削除した区間のイテレータは無効になる。
    const_iterator begin() const { return ranges.begin(); }
    const_iterator end() const { return ranges.end(); }

    /// x を含むか、その右にある最初の区間。なければ end()。
    const_iterator lower_bound(T x) const { return ranges.upper_bound({0, x}); }
    /// x を含む区間。なければ end()。
    const_iterator find(T x) const {
        auto it = lower_bound(x);
        return it != end() && it->first <= x ? it : end();
    }
    bool contains(T x) const { return find(x) != end(); }
    /// [l, r) 全体を含むか。空区間は常に true。
    bool contains(T l, T r) const {
        assert(l <= r);
        if (l == r) return true;
        auto it = find(l);
        return it != end() && r <= it->second;
    }
    /// [l, r) と共通部分があるか。空区間は常に false。
    bool intersects(T l, T r) const {
        assert(l <= r);
        if (l == r) return false;
        auto it = lower_bound(l);
        return it != end() && it->first < r;
    }
    /// x 以上で集合に含まれない最小の整数。
    T mex(T x = 0) const {
        auto it = find(x);
        return it == end() ? x : it->second;
    }

    /// [l, r) を追加し、新たに加わった整数の個数を返す。
    length_type insert(T l, T r) {
        assert(l <= r);
        if (l == r) return 0;
        auto it = empty() || ranges.rbegin()->second < l ? end() : ranges.lower_bound({0, l});
        length_type added = length(l, r);
        if (it == end() || r < it->first) {
            ranges.emplace_hint(it, l, r);
        } else {
            if (it->first <= l && r <= it->second) return 0;
            auto first = it++;
            l = min(l, first->first);
            r = max(r, first->second);
            length_type old = length(first->first, first->second);
            while (it != end() && it->first <= r) {
                old += length(it->first, it->second);
                r = max(r, it->second);
                it = ranges.erase(it);
            }
            replace(first, it, l, r);
            added = length(l, r) - old;
        }
        total += added;
        return added;
    }
    /// [l, r) を削除し、実際に取り除いた整数の個数を返す。
    length_type erase(T l, T r) {
        assert(l <= r);
        if (l == r) return 0;
        auto it = lower_bound(l);
        length_type removed = 0;
        while (it != end() && it->first < r) {
            auto [a, b] = *it;
            removed += length(max(a, l), min(b, r));
            auto cur = it++;
            if (a < l) {
                replace(cur, it, a, l);
                if (r < b) ranges.emplace_hint(it, r, b);
            } else if (r < b) {
                replace(cur, it, r, b);
            } else {
                ranges.erase(cur);
            }
            if (r <= b) break;
        }
        total -= removed;
        return removed;
    }
    /// it の指す区間全体を償却 O(1) で削除し、次の区間を返す。末尾なら end()。
    /// it はこの集合の有効なイテレータで、end() でないこと。
    const_iterator erase(const_iterator it) {
        assert(it != end());
        total -= length(it->first, it->second);
        return ranges.erase(it);
    }
    /// 一点の追加・削除。集合が変化したときだけ true。追加は x < T の最大値に限る。
    bool insert(T x) {
        assert(x < numeric_limits<T>::max());
        return insert(x, x + 1) != 0;
    }
    bool erase(T x) {
        return x < numeric_limits<T>::max() && erase(x, x + 1) != 0;
    }
};
