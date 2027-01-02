#pragma once

// INF >= 0。分子・分母がともに INF 以下の非負の既約分数を対象とする。
// f は (分子, 分母) を受け取り、分数の昇順で false から true に単調に変化する。
// f が false となる最大の分数と true となる最小の分数をこの順に返す。
// - INF = 0 の場合は f を呼ばず (0/1, 1/0) を返す。
// - f(0/1) = true の場合は (0/1, 0/1) を返す。
// - すべて false の場合は (INF/1, 1/0) を返す。
// f の呼び出し回数は O(log(INF + 1))、補助空間は O(1)。
template <typename I, typename F>
pair<pair<I, I>, pair<I, I>> binary_search_on_stern_brocot_tree(
    F f, const I &INF) {
    assert(0 <= INF);
    pair<I, I> l{0, 1}, r{1, 0};
    if (INF == 0) return {l, r};
    if (f(l)) return {l, l};

    bool go_left = f(pair<I, I>{1, 1});
    while (true) {
        auto &a = go_left ? r : l;
        const auto &b = go_left ? l : r;

        // 同じ方向に k 段進むと端点 a が a + k * b になる。加算前に上限を求める。
        I limit = INF;
        if (b.first) limit = (INF - a.first) / b.first;
        if (b.second) limit = min<I>(limit, (INF - a.second) / b.second);
        auto next = [&](I k) -> pair<I, I> {
            return {a.first + k * b.first, a.second + k * b.second};
        };

        // k = 1 の判定は既知。向きが変わらない最大の k を探す。
        I lo = 1, hi = 1;
        while (hi < limit) {
            hi += min<I>(hi, limit - hi);
            if (bool(f(next(hi))) != go_left) break;
            lo = hi;
        }
        while (hi - lo > 1) {
            I mid = lo + (hi - lo) / 2;
            if (bool(f(next(mid))) == go_left) lo = mid;
            else hi = mid;
        }

        a = next(lo);
        if (lo == limit) return {l, r};
        // 次の中間分数は判定が反転した a + b。
        go_left = !go_left;
    }
}
