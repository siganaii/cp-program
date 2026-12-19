#pragma once

/// op は結合則と冪等性 (op(x, x) == x) を満たすこと。可換性は不要。min, max, gcd など。加算は不可。
/// 配列 v、集約関数 f、空区間の戻り値 empty を指定する。empty は単位元でなくてもよい。
/// ブロック幅 B = 64。query は op を最大 3 回呼ぶ。
/// op が O(1) なら固定幅 B で構築・空間 O(N + (N/B) log N)、query O(1)。
template<class T, class Op = T (*)(T, T)>
struct SparseTable {
    static constexpr int K = 6, B = 1 << K;
    int N;
    vector<vector<T>> table;
    Op op;
    T empty_value;

    SparseTable(const vector<T>& v, Op f, T empty)
        : N(v.size()), op(f), empty_value(empty) {
        auto build = [&](int n, int max_width) {
            for (int half = 1; half <= max_width / 2; half *= 2) {
                int count = n - 2 * half + 1;
                auto& row = table.emplace_back();
                const auto& prev = table[table.size() - 2];
                if constexpr (is_trivially_default_constructible_v<T> && is_trivially_copy_assignable_v<T>) {
                    row.resize(count);
                    for (int j = 0; j < count; ++j) row[j] = op(prev[j], prev[j + half]);
                } else {
                    row.reserve(count);
                    for (int j = 0; j < count; ++j) row.push_back(op(prev[j], prev[j + half]));
                }
            }
        };
        table.push_back(v);
        build(N, min(B, N));
        if (N < 2 * B) return;
        auto& blocks = table.emplace_back();
        blocks.reserve(N / B);
        const auto& full = table[K];
        for (int i = 0; i < N / B; ++i) blocks.push_back(full[i * B]);
        build(N / B, N / B);
    }

    /// 0 <= l <= r <= N。半開区間 [l, r) の集約値を返す。l == r なら empty_value を返す。
    T query(int l, int r) const {
        assert(0 <= l && l <= r && r <= N);
        if (l == r) return empty_value;
        auto fold = [&](int base, unsigned first, unsigned last) -> T {
            int k = 31 - __builtin_clz(last - first);
            const auto& row = table[base + k];
            return op(row[first], row[last - (1u << k)]);
        };
        if (r - l < 2 * B) return fold(0, l, r);
        unsigned L = (unsigned(l) + B - 1) / B, R = unsigned(r) / B;
        return op(op(table[K][l], fold(K + 1, L, R)), table[K][r - B]);
    }
};
