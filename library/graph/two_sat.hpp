#pragma once
#include "library/graph/SCC.hpp"

// 変数は 0-indexed。変数 n 個、節 m 個に対し O(n + m) で判定する。
class two_sat {
    int variables;
    vector<pair<int, int>> clauses;
    vector<bool> assignment;

public:
    explicit two_sat(int n = 0) : variables(n) {
        assert(0 <= n && n <= numeric_limits<int>::max() / 2);
    }

    // (x[i] == f) || (x[j] == g) を追加する。
    void add_clause(int i, bool f, int j, bool g) {
        assert(0 <= i && i < variables && 0 <= j && j < variables);
        clauses.emplace_back(2 * i + f, 2 * j + g);
        assignment.clear();
    }

    bool satisfiable() {
        int vertices = 2 * variables;
        vector<size_t> start(vertices + 1);
        for (auto [a, b] : clauses) {
            ++start[a ^ 1];
            ++start[b ^ 1];
        }
        for (int v = 1; v < vertices; ++v) start[v] += start[v - 1];
        vector<int> edges(2 * clauses.size());
        start[vertices] = edges.size();
        // 累積した終端から逆順に詰めると、start は各頂点の開始位置になる。
        for (auto it = clauses.rbegin(); it != clauses.rend(); ++it) {
            auto [a, b] = *it;
            edges[--start[a ^ 1]] = b;
            edges[--start[b ^ 1]] = a;
        }

        vector<int> component;
        scc_detail::reverse_components(start, edges, component);
        vector<bool> result(variables);
        for (int i = 0; i < variables; ++i) {
            int false_component = component[2 * i], true_component = component[2 * i + 1];
            if (false_component == true_component) {
                assignment.clear();
                return false;
            }
            // 成分番号は逆トポロジカル順なので、小さい方を真にする。
            result[i] = true_component < false_component;
        }
        assignment.swap(result);
        return true;
    }

    // satisfiable() が true を返したときの割り当て。節を追加すると空になる。
    const vector<bool>& answer() const { return assignment; }
};
