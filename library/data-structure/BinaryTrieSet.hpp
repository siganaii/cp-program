#pragma once
#include "library/data-structure/Fast01.hpp"

// 0 <= x < 2^LOG の集合。重複・順位検索が必要な場合は BinaryTrie を使う。
// 上位ビットは Fast01、下位 LOW ビットは少数なら直接保持し、多ければビットマップにする。
// 参考 https://judge.yosupo.jp/submission/403013
template<int LOG = 30, int LOW = 12>
struct BinaryTrieSet {
    static_assert(0 <= LOG && LOG <= 30 && 6 <= LOW && LOW <= 12);
private:
    using u64 = unsigned long long;
    static constexpr int limit = 1 << LOG, mask = (1 << LOW) - 1;
    static constexpr int blocks = (limit + mask) >> LOW;
    static constexpr int capacity = 62 / LOW;
    struct Leaf {
        u64 used = 0, words[1 << (LOW - 6)] = {};
        bool insert(int x) {
            int i = x >> 6;
            u64 bit = 1ULL << (x & 63);
            if (words[i] & bit) return false;
            words[i] |= bit;
            used |= 1ULL << i;
            return true;
        }
    };
    Fast01 index;
    // 0 は空、正なら葉番号。負なら絶対値が先頭の 1 に続けて下位 LOW ビットを並べたもの。
    vector<long long> entries;
    vector<Leaf> pool;
    int free_head = 0, n = 0, all_xor = 0;

    static bool packed_contains(long long data, int y) {
        for (; data > 1; data >>= LOW) if ((data & mask) == y) return true;
        return false;
    }

    int alloc() {
        if (free_head) {
            int id = free_head;
            free_head = int(pool[id].words[0]);
            pool[id].words[0] = 0;
            return id;
        }
        pool.emplace_back();
        return int(pool.size()) - 1;
    }

public:
    // 初期化は O(ceil(2^LOG / 2^LOW))。予定挿入回数に応じて葉を予約する。超過時は自動拡張。
    explicit BinaryTrieSet(int insertions = 0) : index(blocks), entries(blocks) {
        assert(insertions >= 0);
        pool.reserve(1 + min(insertions / (capacity + 1), blocks));
        pool.emplace_back();
    }
    int size() const { return n; }
    bool empty() const { return n == 0; }
    void clear() {
        index.set_all_zero();
        fill(entries.begin(), entries.end(), 0);
        pool.resize(1);
        free_head = n = all_xor = 0;
    }
    bool contains(int x) const {
        if (x < 0 || x >= limit) return false;
        long long id = entries[x >> LOW];
        int y = x & mask;
        if (id <= 0) return packed_contains(-id, y);
        return pool[id].words[y >> 6] >> (y & 63) & 1;
    }

    // 未登録なら追加して true。
    bool insert(int x) {
        assert(0 <= x && x < limit);
        int p = x >> LOW, y = x & mask;
        long long& id = entries[p];
        if (!id) {
            id = -((1 << LOW) | y);
            index.set1(p);
        } else if (id < 0) {
            long long data = -id;
            if (packed_contains(data, y)) return false;
            if (data < (1LL << (capacity * LOW))) id = -((data << LOW) | y);
            else {
                id = alloc();
                for (long long v = data; v > 1; v >>= LOW) pool[id].insert(v & mask);
                pool[id].insert(y);
            }
        } else if (!pool[id].insert(y)) return false;
        ++n;
        all_xor ^= x;
        return true;
    }

    // 存在すれば削除して true。
    bool erase(int x) {
        if (x < 0 || x >= limit) return false;
        int p = x >> LOW, y = x & mask;
        long long& id = entries[p];
        if (!id) return false;
        if (id < 0) {
            long long rest = 1;
            bool found = false;
            for (long long v = -id; v > 1; v >>= LOW) {
                if ((v & mask) == y) found = true;
                else rest = (rest << LOW) | (v & mask);
            }
            if (!found) return false;
            id = rest == 1 ? 0 : -rest;
        } else {
            Leaf& leaf = pool[id];
            int i = y >> 6;
            u64 bit = 1ULL << (y & 63);
            if (!(leaf.words[i] & bit)) return false;
            leaf.words[i] ^= bit;
            if (!leaf.words[i]) leaf.used ^= 1ULL << i;
            if (!leaf.used) {
                leaf.words[0] = free_head;
                free_head = id;
                id = 0;
            }
        }
        if (!id) index.set0(p);
        --n;
        all_xor ^= x;
        return true;
    }

    // 空でないこと。各要素を xor_add と XOR した後の最小値、最大値。
    int min_element(int xor_add = 0) const {
        assert(n && 0 <= xor_add && xor_add < limit);
        if (n == 1) return all_xor ^ xor_add;
        int p = index.argmin_xor(xor_add >> LOW);
        long long id = entries[p];
        int y = xor_add & mask;
        int high = (p ^ (xor_add >> LOW)) << LOW;
        if (id < 0) {
            int best = mask;
            for (long long v = -id; v > 1; v >>= LOW) best = min(best, int(v & mask) ^ y);
            return high | best;
        }
        const Leaf& leaf = pool[id];
        int i = Fast01::argmin_xor_word(leaf.used, y >> 6);
        int j = Fast01::argmin_xor_word(leaf.words[i], y & 63);
        return high | (((i << 6) | j) ^ y);
    }
    int max_element(int xor_add = 0) const {
        return min_element(xor_add ^ (limit - 1)) ^ (limit - 1);
    }
};
