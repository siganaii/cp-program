#pragma once
#include "library/inner/inner-mapping.hpp"
#include "library/data-structure/reversible-block-sequence.hpp"

namespace inner {
template <class T, class F, auto mapping, auto composition, auto id>
struct BlockAction {
    F f = id();
    bool pending = false;

    static constexpr auto map = mapping_with_length<mapping, F, T>;
#if defined(__GNUC__) && !defined(__clang__) && !defined(LOCAL)
    __attribute__((optimize("O3")))
#endif
    static void apply(vector<T>& v, int l, int r, F g) {
        for (int p = l; p < r; ++p) v[p] = map(g, v[p], 1);
    }
    void reflect(T& x, int len) const { if (pending) x = map(f, x, len); }
    void append(const F& g) { f = composition(g, f); pending = true; }
    void reset() { f = id(); pending = false; }
    // 未反映の作用と合成して、各要素またはブロックへの適用を1回にまとめる。
    void distribute(int start, int end, int l, int r, const F& g, auto update) {
        if (!pending) return update(l, r, g);
        update(start, l, f);
        if (l < r) update(l, r, composition(g, f));
        update(r, end, f);
        reset();
    }
    void apply_part(vector<T>& v, int start, int end, int l, int r, const F& g) {
        distribute(start, end, l, r, g, [&](int a, int b, const F& h) { apply(v, a, b, h); });
    }
};

#if defined(__GNUC__) && !defined(__clang__) && !defined(LOCAL)
#pragma GCC push_options
#pragma GCC optimize("O3")
#endif

template <class T, auto op, auto e, class F, auto mapping, auto composition, auto id,
          bool Commutative, auto inv>
struct BlockSequenceLazy {
    using Base = BlockSequenceBase<T, op, e, Commutative, inv, BlockSequenceLazy>;
    using Action = BlockAction<T, F, mapping, composition, id>;
    static constexpr bool has_inv = !is_same_v<decltype(inv), nullptr_t>;
    static constexpr int G = has_inv ? 12 : 16, C = 64, max_chunks = 8;
    // blocks は pool と同じ添字。グループ k は論理位置 [cuts[k], cuts[k+1]) のブロックを覆う。
    // pending の間、prod はグループ全体への作用を適用する前の積。
    struct Group : Action { T prod = e(); };
    vector<Action> blocks;
    vector<Group> groups;
    vector<int> cuts;
    // chunks[k] が空でなければ、pool[k] を物理順に分割し、各区間の右端と作用を保持する。
    // 適用順は chunks → blocks → groups。
    struct Chunk : Action { int end; };
    vector<vector<Chunk>> chunks;
    int updates = 0;

    void add_block() { if (!blocks.empty()) blocks.emplace_back(); }
    void remove_block(int k) { if (!blocks.empty()) blocks[k].reset(); }
    bool grouped() const { return !groups.empty(); }
    void clear_groups() {
        groups.clear();
        cuts.clear();
    }
    void apply_blocks(Base& s, int l, int r, const F& f) {
        for (int k = l; k < r; ++k) {
            int len = s.pos[k + 1] - s.pos[k];
            s.front_prod[k] = Action::map(f, s.front_prod[k], len);
            if constexpr (!Commutative)
                s.back_prod[k] = Action::map(f, s.back_prod[k], len);
            blocks[s.index(k)].append(f);
        }
    }
    int group(int i) const {
        int k = i / G;
        if (k < (int)groups.size() && cuts[k] <= i && i < cuts[k + 1]) return k;
        return Base::locate(cuts, i).first;
    }
    void push_group(Base& s, int k) {
        auto& g = groups[k];
        if (!g.pending) return;
        apply_blocks(s, cuts[k], cuts[k + 1], g.f);
        g.reset();
    }
    void expose(Base& s, int i) {
        if (!groups.empty()) push_group(s, group(i));
    }
    // 境界を動かしたグループの作用は展開済み。小さければ隣と結合し、大きければ二分する。
    void balance_group(Base& s, int k) {
        if (cuts[k + 1] - cuts[k] < G / 2 && groups.size() > 1) {
            if (k) --k;
            push_group(s, k);
            push_group(s, k + 1);
            cuts.erase(cuts.begin() + k + 1);
            groups.erase(groups.begin() + k + 1);
        }
        if (cuts[k + 1] - cuts[k] > 2 * G) {
            cuts.insert(cuts.begin() + k + 1, (cuts[k] + cuts[k + 1]) / 2);
            groups.emplace(groups.begin() + k + 1);
        }
    }
    void resize_group(Base& s, int i, int delta) {
        if (!delta || groups.empty()) return;
        // 分割なら元のブロック、結合なら消したブロックの所属を調べる。
        int k = group(delta > 0 ? i : i + 1);
        for (int j = k + 1; j < (int)cuts.size(); ++j) cuts[j] += delta;
        balance_group(s, k);
    }
    // 可換なら内側のグループは積も遅延作用も保ったまま移動できる。
    void reverse_blocks(Base& s, int i, int j, unsigned sum, bool aligned) {
        updates = 0;
        if (groups.empty()) return s.reverse_blocks(i, j, sum, aligned);
        int l = group(i), r = group(j);
        if constexpr (Commutative) {
            push_group(s, l);
            if (l == r) return s.reverse_blocks(i, j, sum, aligned);
            push_group(s, r);
            Base::mirror(cuts.data() + l + 1, r - l, unsigned(i) + j + 1);
            Base::invert(groups.begin() + l + 1, groups.begin() + r);
            s.reverse_blocks(i, j, sum, aligned);
            balance_group(s, r);
            balance_group(s, l);
        } else {
            for (int k = l; k <= r; ++k) push_group(s, k);
            s.reverse_blocks(i, j, sum, aligned);
        }
    }

    void reflect(int k, T& x, int len) const {
        if (!blocks.empty()) blocks[k].reflect(x, len);
    }
    void reflect_point(int i, int k, int p, T& x) const {
        if (chunked(k)) chunk_at(chunks[k], p)->reflect(x, 1);
        reflect(k, x, 1);
        if (grouped()) groups[group(i)].reflect(x, 1);
    }
    bool chunked(int k) const {
        if constexpr (has_inv)
            return k < (int)chunks.size() && !chunks[k].empty();
        return false;
    }
    static auto chunk_at(auto& parts, int p) {
        auto it = parts.begin();
        while (it->end <= p) ++it;
        return it;
    }
    // 物理位置 p に境界を作り、右側の区間を返す。末尾なら end()。
    static auto split_at(auto& parts, int p) {
        if (!p) return parts.begin();
        auto it = chunk_at(parts, p - 1);
        if (it->end > p) {
            it = parts.insert(it, *it);
            it->end = p;
        }
        return it + 1;
    }
    void push(Base& s, int i) {
        if (blocks.empty()) return;
        int k = s.index(i);
        auto& block = blocks[k];
        auto& v = s.pool[k];
        if (chunked(k)) {
            int l = 0;
            for (auto& c : chunks[k]) {
                if (block.pending) c.append(block.f);
                if (c.pending) Action::apply(v, l, c.end, c.f);
                l = c.end;
            }
            chunks[k].clear();
        } else if (block.pending) Action::apply(v, 0, (int)v.size(), block.f);
        else return;
        block.reset();
    }
    void before_reverse(Base& s, int i) {
        updates = 0;
        if constexpr (!Commutative) expose(s, i);
        if (!Commutative || chunked(s.index(i))) push(s, i);
    }

    // 挿入前の作用は新しい要素には適用しない。
    void before_insert(Base& s, int i, int p) {
        updates = 0;
        expose(s, i);
        if constexpr (!has_inv) return push(s, i);
        if (blocks.empty()) return;
        int k = s.index(i);
        auto& block = blocks[k];
        if (!chunked(k) && !block.pending) return;
        if (k >= (int)chunks.size()) chunks.resize(s.pool.size());
        auto& parts = chunks[k];
        if ((int)parts.size() >= max_chunks) return push(s, i);
        if (parts.empty()) parts.push_back({block, (int)s.pool[k].size()});
        else if (block.pending) for (auto& c : parts) c.append(block.f);
        block.reset();
        auto it = parts.insert(split_at(parts, p), {Action{}, p + 1});
        while (++it != parts.end()) ++it->end;
    }
    void before_erase(Base& s, int i, int k) {
        updates = 0;
        expose(s, i);
        if constexpr (has_inv) {
            int block = s.index(i);
            T x = s.pool[block][k];
            if (chunked(block)) {
                auto& parts = chunks[block];
                auto it = chunk_at(parts, k);
                it->reflect(x, 1);
                for (auto h = it; h != parts.end(); ++h) --h->end;
                if (it->end == (it == parts.begin() ? 0 : (it - 1)->end)) parts.erase(it);
            }
            reflect(block, x, 1);
            s.front_prod[i] = op(s.front_prod[i], inv(x));
        } else push(s, i);
    }

    T part(const vector<T>& v, int k, int l, int r) const {
        T res = e();
        if (!chunked(k)) res = Base::fold(v, l, r);
        else {
            int p = l;
            for (const auto& c : chunks[k]) {
                if (c.end <= p) continue;
                int end = min(r, c.end);
                T x = Base::fold(v, p, end);
                c.reflect(x, end - p);
                res = op(res, x);
                p = end;
                if (p == r) break;
            }
        }
        reflect(k, res, r - l);
        return res;
    }
    T prod(const Base& s, int i, int j, int l, int r) const {
        if (!grouped()) return s.prod_blocks(i, j, l, r);
        T res = e();
        for (int k = group(i); i <= j; ++k) {
            int end = cuts[k + 1];
            int hi = min(r, s.pos[end]);
            const auto& g = groups[k];
            T x = g.pending && l == s.pos[cuts[k]] && hi == s.pos[end] ? g.prod :
                  l == s.pos[i] && hi == s.pos[end] ? Base::fold(s.front_prod, i, end) :
                  s.prod_blocks(i, min(j, end - 1), l, hi);
            g.reflect(x, hi - l);
            res = op(res, x);
            i = end;
            l = hi;
        }
        return res;
    }

    void apply_chunks(Base& s, int k, int l, int r, const F& f) {
        auto& v = s.pool[k];
        int n = (int)v.size();
        if (k >= (int)chunks.size()) chunks.resize(s.pool.size());
        auto& parts = chunks[k];
        // 更新が続くときは等間隔に区切り、挿入・削除・反転が混ざるときは更新端で区切る。
        if (updates < 32 && (int)parts.size() < max_chunks) {
            if (parts.empty()) parts.push_back({Action{}, n});
            split_at(parts, l);
            split_at(parts, r);
        } else if (parts.empty()) {
            for (int p = 0; p < n; p += C) parts.push_back({Action{}, min(p + C, n)});
        }
        auto& block = blocks[k];
        F combined = block.pending ? composition(f, block.f) : f;
        int p = 0;
        for (auto& c : parts) {
            int end = c.end;
            if (l <= p && end <= r) {
                c.append(combined);
            } else {
                if (block.pending) c.append(block.f);
                if (p < r && l < end) c.apply_part(v, p, end, max(p, l), min(end, r), f);
            }
            p = end;
        }
        block.reset();
    }

    void apply_part(Base& s, int i, int l, int r, const F& f) {
        if constexpr (has_inv) {
            T x = s.part(i, l, r);
            s.front_prod[i] = op(op(s.front_prod[i], inv(x)), Action::map(f, x, r - l));
        }
        int k = s.index(i);
        auto& v = s.pool[k];
        if (s.tag[i] < 0) s.reflect_range(l, r, (int)v.size());
        if constexpr (has_inv)
            if (chunked(k) || (int)v.size() > C) return apply_chunks(s, k, l, r, f);
        blocks[k].apply_part(v, 0, (int)v.size(), l, r, f);
        if constexpr (!has_inv) s.pull(i);
    }
    // [x, y) は丸ごと更新するブロック。両端のグループでは古い作用と f を一度に降ろす。
    void apply_groups(Base& s, int i, int j, int x, int y, const F& f) {
        int n = (int)s.tag.size();
        if (groups.empty()) {
            if (n < 4 * G || y - x < G) return apply_blocks(s, x, y, f);
            groups.resize((n + G - 1) / G);
            cuts.resize(groups.size() + 1);
            for (int k = 0; k < (int)groups.size(); ++k) cuts[k] = k * G;
            cuts.back() = n;
        }
        for (int k = group(i); cuts[k] <= j; ++k) {
            int start = cuts[k], end = cuts[k + 1];
            auto& g = groups[k];
            if (x <= start && end <= y) {
                if (!g.pending) g.prod = s.fold(s.front_prod, start, end);
                g.append(f);
            } else {
                g.distribute(start, end, max(x, start), min(y, end), f,
                    [&](int l, int r, const F& h) { apply_blocks(s, l, r, h); });
            }
        }
    }
    void apply(Base& s, int l, int r, const F& f) {
        if (blocks.empty()) blocks.resize(s.pool.size());
        if constexpr (has_inv) if (updates < 32) ++updates;
        auto [i, j] = s.locate(s.pos, l, r - 1);
        if (i == j && (l != s.pos[i] || r != s.pos[i + 1])) {
            expose(s, i);
            return apply_part(s, i, l - s.pos[i], r - s.pos[i], f);
        }
        int x = i + (l != s.pos[i]), y = j + (r == s.pos[j + 1]);
        apply_groups(s, i, j, x, y, f);
        if (i != x) apply_part(s, i, l - s.pos[i], s.pos[i + 1] - s.pos[i], f);
        if (j == y) apply_part(s, j, 0, r - s.pos[j], f);
    }
};
}

#if defined(__GNUC__) && !defined(__clang__) && !defined(LOCAL)
#pragma GCC pop_options
#endif

// ReversibleBlockSequence と同じ条件で区間作用にも対応する数列。
// mapping(f, x) または mapping(f, x, len) は len 要素の積 x に各要素への作用 f を反映する。
// 両方呼べる場合は3引数を優先する。単一要素の len は1。
// composition(f, g) は g の後に f を適用する合成、id() は恒等作用。
// op が可換なら Commutative = true、可換群ならさらに逆元関数 inv を指定できる。
template <class T, auto op, auto e, class F, auto mapping, auto composition, auto id,
          bool Commutative = false, auto inv = nullptr>
struct LazyReversibleBlockSequence :
        inner::BlockSequenceLazy<T, op, e, F, mapping, composition, id, Commutative, inv>::Base {
private:
    using Base = typename inner::BlockSequenceLazy<T, op, e, F, mapping, composition, id, Commutative, inv>::Base;
public:
    using Base::Base;
    // 0 <= p < size()。位置 p に f を適用する。
    void apply(int p, F f) {
        assert(0 <= p && p < this->size());
        apply(p, p + 1, f);
    }
    // 0 <= l <= r <= size()。[l, r) の各要素に f を適用する。
    void apply(int l, int r, F f) {
        assert(0 <= l && l <= r && r <= this->size());
        if (l == r) return;
        this->lazy.apply(*this, l, r, f);
    }
};
