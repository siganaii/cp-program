#pragma once

/// op は結合則を満たし、identity は両側単位元。可換性は不要。
/// op と T のコピーが O(1) なら、両端の追加・削除は償却 O(1)、query は O(1)。
template<class T, class F>
class SWAG {
    struct Node { T value, fold; };
    vector<Node> left, right;
    F op;
    T id;

    template<bool Front>
    T extend(const T& x, const T& acc) const {
        return Front ? op(x, acc) : op(acc, x);
    }

    template<bool Front>
    void push_one(vector<Node>& s, const T& x) {
        s.push_back({x, s.empty() ? x : extend<Front>(x, s.back().fold)});
    }

    template<bool Front>
    void pop_one(vector<Node>& s, vector<Node>& other) {
        if (!s.empty()) {
            s.pop_back();
            return;
        }
        assert(!other.empty());
        // other[0] を削除し、[1, mid) を逆順で移す。残りは元の向きで集約し直す。
        const size_t mid = (other.size() + 1) / 2;
        for (size_t i = mid; i > 1; --i) push_one<Front>(s, other[i - 1].value);
        other.erase(other.begin(), other.begin() + mid);
        if (other.empty()) return;
        other[0].fold = other[0].value;
        for (size_t i = 1; i < other.size(); ++i)
            other[i].fold = extend<!Front>(other[i].value, other[i - 1].fold);
    }

public:
    SWAG(F f, const T& identity) : op(f), id(identity) {}
    /// 左右のスタックにそれぞれ n 要素分を確保する。
    void reserve(size_t n) { left.reserve(n); right.reserve(n); }
    size_t size() const { return left.size() + right.size(); }
    bool empty() const { return left.empty() && right.empty(); }

    void push_front(const T& x) { push_one<true>(left, x); }
    void push_back(const T& x) { push_one<false>(right, x); }
    /// 削除は空でないときのみ可能。
    void pop_front() { pop_one<true>(left, right); }
    void pop_back() { pop_one<false>(right, left); }

    /// 先頭から末尾の順に集約する。空なら単位元を返す。
    T query() const {
        if (left.empty()) return right.empty() ? id : right.back().fold;
        if (right.empty()) return left.back().fold;
        return op(left.back().fold, right.back().fold);
    }

    void push(const T& x) { push_back(x); }
    void pop() { pop_front(); }
};
