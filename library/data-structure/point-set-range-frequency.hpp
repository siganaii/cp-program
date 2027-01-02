#pragma once
#include "library/data-structure/FenwickTree01.hpp"
#include "library/data-structure/hashmap.hpp"

/// 一点代入と区間内の出現回数。T は HashMap のキーに使える型、N は int に収まること。
/// B は max(512, N / 512) を切り上げた 2 冪。N <= 200000 では B = 512。
/// 値の操作を O(1) として構築は期待 O(N log(N + 2))。再利用用の領域を含め空間 O(N log B)。
template<class T>
class PointSetRangeFrequency {
    // size が 1 なら pos は位置そのもの、2 以上なら位置の配列の先頭、dense ならビット列の番号。
    static constexpr int dense = -1;
    int limit, levels;
    struct Entry { unsigned pos = 0; int size = 0; };
    vector<T> a;
    vector<int> offset; // 配列で管理している位置 i の格納先は pos + offset[i]。
    HashMap<T, Entry> index;
    vector<FenwickTree_01> bits;
    vector<unsigned> unused;

    // pool[h] は長さ 2^h の配列を再利用する。
    struct Pool {
        vector<int> data;
        vector<unsigned> unused;
        unsigned alloc(int len) {
            if (!unused.empty()) {
                unsigned p = unused.back();
                unused.pop_back();
                return p;
            }
            unsigned p = data.size();
            data.resize(data.size() + len);
            return p;
        }
        void release(unsigned p) { unused.push_back(p); }
    };
    vector<Pool> pool;

    void insert(int i) {
        auto& [p, s] = index[a[i]];
        if (s == 0) {
            p = i;
            s = 1;
        } else if (s == dense) {
            bits[p].add(i);
        } else if (s == limit) {
            unsigned q = new_bits();
            for (int j = 0; j < limit; ++j) bits[q].add(pool[levels].data[p + j]);
            bits[q].add(i);
            pool[levels].release(p);
            p = q;
            s = dense;
        } else {
            int h = bit_width(unsigned(s));
            if (has_single_bit(unsigned(s))) {
                unsigned q = pool[h].alloc(2 * s);
                if (s == 1) {
                    pool[h].data[q] = p;
                    offset[p] = 0;
                } else {
                    copy_n(pool[h - 1].data.data() + p, s, pool[h].data.data() + q);
                    pool[h - 1].release(p);
                }
                p = q;
            }
            offset[i] = s;
            pool[h].data[p + s++] = i;
        }
    }

    unsigned new_bits() {
        if (unused.empty()) {
            bits.emplace_back(a.size());
            return bits.size() - 1;
        }
        unsigned p = unused.back();
        unused.pop_back();
        bits[p].set_all_zero();
        return p;
    }

    void erase(int i) {
        auto it = index.find(a[i]);
        auto& [p, s] = it->second;
        if (s == 1) {
            index.erase(it, false);
        } else if (s == dense) {
            auto& f = bits[p];
            f.remove(i);
            // 境界付近での変換の繰り返しを避け、半分まで減ったら配列に戻す。
            if (f.all_prod() > limit / 2) return;
            unused.push_back(p);
            p = pool[levels - 1].alloc(limit / 2);
            int* v = pool[levels - 1].data.data() + p;
            s = 0;
            for (int k = 0; k < f.n; ++k) {
                for (auto x = f.dat[k]; x; x &= x - 1) {
                    int j = 64 * k + countr_zero(x);
                    offset[j] = s;
                    v[s++] = j;
                }
            }
        } else {
            int h = bit_width(unsigned(s - 1));
            int* v = pool[h].data.data() + p;
            int k = offset[i];
            v[k] = v[--s];
            offset[v[k]] = k;
            if (has_single_bit(unsigned(s))) {
                unsigned q = v[0];
                if (s > 1) {
                    q = pool[h - 1].alloc(s);
                    copy_n(v, s, pool[h - 1].data.data() + q);
                }
                pool[h].release(p);
                p = q;
            }
        }
    }

public:
    explicit PointSetRangeFrequency(vector<T> v)
        : limit(bit_ceil(max(512u, unsigned(v.size() / 512)))), levels(countr_zero(unsigned(limit))),
          offset(v.size()), pool(levels + 1) {
        a.swap(v);
        index.reserve(a.size());
        for (int i = 0; i < (int)a.size(); ++i) insert(i);
    }

    /// 0 <= i < N。a[i] を x に変更する。償却期待 O(B + log(N + 2))。
    void set(int i, const T& x) {
        assert(0 <= i && i < (int)a.size());
        if (a[i] == x) return;
        erase(i);
        a[i] = x;
        insert(i);
    }

    /// 0 <= l <= r <= N。[l, r) 内の x の個数を返す。空区間は 0。
    /// 出現数 f の値を配列で管理中は期待 O(1 + f) (f <= B)、ビット列では期待 O(log(N + 2))。
    int count(int l, int r, const T& x) const {
        assert(0 <= l && l <= r && r <= (int)a.size());
        if (l == r) return 0;
        auto it = index.find(x);
        if (it == index.end()) return 0;
        auto [p, s] = it->second;
        if (s == 1) return unsigned(l) <= p && p < unsigned(r);
        if (s == dense) return bits[p].prod(l, r);
        const int* v = pool[bit_width(unsigned(s - 1))].data.data() + p;
        int ans = 0;
        for (int i = 0; i < s; ++i) ans += unsigned(v[i] - l) < unsigned(r - l);
        return ans;
    }
};
