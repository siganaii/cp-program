#pragma once

// キーは整数、pair、整数列（string, vector, array など）。Key と Val はデフォルト構築可能とする。
// 最大負荷率は 7/8。再配置で全 iterator・参照が無効になる。格納中のキーと r は変更しない。
template <class Key, class Val>
struct HashMap {
    using u32 = uint32_t;
    using u64 = uint64_t;
    using Data = pair<Key, Val>;
    using value_type = Data;
    using key_type = Key;
    using mapped_type = Val;
    static inline u64 r = chrono::steady_clock::now().time_since_epoch().count();
    static constexpr size_t HASHMAP_DEFAULT_SIZE = 16;
    size_t cap = HASHMAP_DEFAULT_SIZE;

private:
    static constexpr uint8_t EMPTY = 0, DELETED = 1;
    vector<Data> data;
    vector<uint8_t> ctrl;
    mutable vector<uint8_t> overflow;
    size_t s = 0, occupied = 0;
    int shift = countl_zero(u64(cap - 1));

    static constexpr u64 MULTIPLIER = 0xd6e8feb86659fd93ULL;
    static u64 mix(u64 h) {
        h = (h ^ (h >> 32)) * MULTIPLIER;
        return h ^ (h >> 32);
    }
    template <class T>
    static u64 hash_key(const T& key) {
        if constexpr (numeric_limits<T>::is_integer) {
            if constexpr (sizeof(T) <= 8) {
                __uint128_t x = __uint128_t(u64(key) ^ r) * MULTIPLIER;
                return u64(x) ^ u64(x >> 64);
            } else return mix(u64(key) + mix(u64(key >> 64) + r));
        } else {
            static_assert(is_integral_v<typename T::value_type>);
            u64 h = r ^ 0x9e3779b97f4a7c15ULL;
            for (auto x : key) h = (h ^ (h >> 32) ^ u64(x)) * 0x9e3779b97f4a7c15ULL;
            return mix(h);
        }
    }
    template <class A, class B>
    static u64 hash_key(const pair<A, B>& key) {
        return mix(hash_key(key.first) + 0x9e3779b97f4a7c15ULL * hash_key(key.second));
    }

    static constexpr u64 ONES = 0x0101010101010101ULL, HIGH = ONES << 7;
    size_t home(u64 h) const { return (h >> shift) & ~size_t(7); }
    static uint8_t tag(u64 h) { return uint8_t(h | 128); }
    static uint8_t overflow_bit(u64 h) { return 1 << ((h >> 7) & 7); }
    u64 group(size_t pos) const {
        u64 word;
        memcpy(&word, ctrl.data() + pos, 8);
        return word;
    }
    static u64 candidates(u64 x) { return (x - ONES) & ~x & HIGH; }
    static size_t first(u64 mask) {
        size_t i = countr_zero(mask) / 8;
        return endian::native == endian::little ? i : 7 - i;
    }

    template <bool Insert>
    size_t probe(const Key& key, u64 h) const {
        uint8_t bit = overflow_bit(h);
        u64 pattern = tag(h) * ONES;
        size_t pos = home(h), vacant = cap;
        for (size_t step = 8;; step += 8) {
            auto word = group(pos);
            for (u64 mask = candidates(word ^ pattern); mask; mask &= mask - 1) {
                size_t i = pos + first(mask);
                if (data[i].first == key) return i;
            }
            if constexpr (Insert) {
                u64 available = ~word & HIGH;
                if (available && vacant == cap) vacant = pos + first(available);
                if (vacant == cap) overflow[pos / 8] |= bit;
            }
            if (!(overflow[pos / 8] & bit)) return vacant;
            pos = (pos + step) & (cap - 1);
        }
    }
    size_t free_slot(u64 h) const {
        size_t pos = home(h);
        for (size_t step = 8;; step += 8) {
            if (u64 mask = ~group(pos) & HIGH) return pos + first(mask);
            overflow[pos / 8] |= overflow_bit(h);
            pos = (pos + step) & (cap - 1);
        }
    }
    void rehash(size_t ncap) {
        vector<Data> old_data(ncap);
        vector<uint8_t> old_ctrl(ncap + 1, EMPTY);
        old_ctrl.back() = 128;
        overflow.assign(ncap / 8, 0);
        data.swap(old_data);
        ctrl.swap(old_ctrl);
        cap = ncap;
        shift = countl_zero(u64(cap - 1));
        for (size_t i = 0; i < old_data.size(); ++i) if (old_ctrl[i] > DELETED) {
            u64 h = hash_key(old_data[i].first);
            size_t j = free_slot(h);
            data[j] = move(old_data[i]);
            ctrl[j] = tag(h);
        }
        occupied = s;
    }
    template <class... Args>
    size_t get_or_insert(const Key& key, Args&&... args) {
        u64 h = hash_key(key);
        size_t i = probe<true>(key, h);
        if (ctrl[i] > DELETED) return i;
        Data entry(key, Val(forward<Args>(args)...));
        if (ctrl[i] == EMPTY && occupied >= cap - cap / 8) {
            rehash(s < cap / 2 ? cap : cap * 2);
            i = free_slot(h);
        }
        data[i] = move(entry);
        occupied += ctrl[i] == EMPTY;
        ctrl[i] = tag(h);
        ++s;
        return i;
    }
    size_t start() const {
        size_t i = 0;
        while (ctrl[i] <= DELETED) ++i;
        return i;
    }

public:
    template <bool Const> struct Iterator {
        using owner = conditional_t<Const, const HashMap, HashMap>;
        using value_type = Data;
        using difference_type = ptrdiff_t;
        using pointer = conditional_t<Const, const Data*, Data*>;
        using reference = conditional_t<Const, const Data&, Data&>;
        using iterator_category = bidirectional_iterator_tag;
        using ptr = pointer;
        using ref = reference;
        size_t i = 0;
        owner* p = nullptr;
        Iterator() = default;
        Iterator(size_t index, owner* map) : i(index), p(map) {}
        template <bool C, enable_if_t<Const && !C, int> = 0>
        Iterator(const Iterator<C>& it) : i(it.i), p(it.p) {}
        reference operator*() const { return p->data[i]; }
        pointer operator->() const { return &p->data[i]; }
        Iterator& operator++() {
            assert(i < p->cap);
            do { ++i; } while (p->ctrl[i] <= DELETED);
            return *this;
        }
        Iterator operator++(int) { auto old = *this; ++*this; return old; }
        Iterator& operator--() {
            do { assert(i > 0); --i; } while (p->ctrl[i] <= DELETED);
            return *this;
        }
        Iterator operator--(int) { auto old = *this; --*this; return old; }
        template <bool C> bool operator==(const Iterator<C>& other) const { return p == other.p && i == other.i; }
        template <bool C> bool operator!=(const Iterator<C>& other) const { return !(*this == other); }
    };
    using iterator = Iterator<false>;
    using const_iterator = Iterator<true>;
    using itr = iterator;
    HashMap() : data(cap), ctrl(cap + 1, EMPTY), overflow(cap / 8) { ctrl.back() = 128; }
    size_t size() const { return s; }
    bool empty() const { return s == 0; }
    iterator begin() { return {start(), this}; }
    const_iterator begin() const { return {start(), this}; }
    iterator end() { return {cap, this}; }
    const_iterator end() const { return {cap, this}; }
    const_iterator cbegin() const { return begin(); }
    const_iterator cend() const { return end(); }
    iterator find(const Key& key) { return {probe<false>(key, hash_key(key)), this}; }
    const_iterator find(const Key& key) const { return {probe<false>(key, hash_key(key)), this}; }
    bool contain(const Key& key) const { return find(key) != end(); }
    bool contains(const Key& key) const { return contain(key); }
    int count(const Key& key) const { return contain(key); }

    // insert, emplace は既存の値を上書きせず、その要素の iterator を返す。
    template <class V = Val>
    iterator emplace(const Key& key, V&& value) {
        return {get_or_insert(key, forward<V>(value)), this};
    }
    iterator insert(const Data& value) { return emplace(value.first, value.second); }
    iterator insert(Data&& value) { return emplace(value.first, move(value.second)); }
    Val& operator[](const Key& key) { return data[get_or_insert(key)].second; }

    // 次の iterator を返す。空になるまでは縮小しない。
    // false 指定時は次の探索を省いて end() を返し、必要なら縮小する。
    template <bool C>
    iterator erase(Iterator<C> it, bool get_next = true) {
        assert(it.p == this);
        if (it.i == cap) return end();
        size_t i = it.i;
        if (!overflow[i / 8]) {
            ctrl[i] = EMPTY;
            --occupied;
        } else ctrl[i] = DELETED;
        if constexpr (!is_trivially_destructible_v<Data>) data[i] = Data();
        --s;
        if (cap > HASHMAP_DEFAULT_SIZE && (!s || (!get_next && s <= cap / 10))) {
            rehash(s ? cap / 2 : HASHMAP_DEFAULT_SIZE);
            return end();
        }
        if (!get_next) return end();
        iterator next{i, this};
        return ++next;
    }
    iterator erase(const Key& key, bool get_next = true) { return erase(find(key), get_next); }
    void clear() {
        if constexpr (!is_trivially_destructible_v<Data>) {
            for (auto& x : *this) x = Data();
        }
        fill(ctrl.begin(), ctrl.end() - 1, EMPTY);
        fill(overflow.begin(), overflow.end(), 0);
        s = occupied = 0;
    }
    void reserve(int n) {
        if (n <= 0) return;
        size_t target = cap;
        while (size_t(n) > target - target / 8) target *= 2;
        if (target != cap || (size_t(n) > s && size_t(n) + occupied - s > cap - cap / 8))
            rehash(target);
    }
};
