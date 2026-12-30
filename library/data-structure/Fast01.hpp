#pragma once
struct Fast01 {
    using u64 = unsigned long long;

    int N, B, SB;
    vector<u64> dat; // 実データ
    vector<u64> sup; // dat の各 block が非空か
    vector<vector<u64>> upper; // sup より上の階層。最上位は 1 word。

private:
    vector<u64>& level(int h) {
        return h == 0 ? dat : (h == 1 ? sup : upper[h - 2]);
    }
    const vector<u64>& level(int h) const {
        return h == 0 ? dat : (h == 1 ? sup : upper[h - 2]);
    }
    int height() const { return 2 + (int)upper.size(); }

    // 各バイトの下位 1 bit を先頭の文字から順に bit 0..7 に集める。
    static u64 pack8(const char* p) {
        u64 x;
        __builtin_memcpy(&x, p, 8);
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
        x = __builtin_bswap64(x);
#endif
        return ((x & 0x0101010101010101ULL) * 0x0102040810204080ULL) >> 56;
    }

    // 更新でブロックの空・非空が変わったときだけ上位へ伝える。
    static bool update(u64& x, int k, bool value) {
        u64 old = x, mask = 1ULL << (k & 63);
        x = (x & ~mask) | (u64(value) << (k & 63));
        return (old == 0) != (x == 0);
    }

    static int offset(u64 x, bool rev) {
        return rev ? 63 - __builtin_clzll(x) : __builtin_ctzll(x);
    }

    // h 段目で k 自身を除いて探す。int の添字は 6 bit ずつ最大 6 段。
    template<int h>
    int find_block(int k, bool rev) const {
        const auto& v = level(h);
        int b = k >> 6;
        u64 mask = rev ? (1ULL << (k & 63)) - 1 : ~1ULL << (k & 63);
        u64 x = v[b] & mask;
        if (!x) {
            if constexpr (h == 5) return -1;
            else {
                if (h + 1 >= height()) return -1;
                b = find_block<h + 1>(b, rev);
                if (b < 0) return -1;
                x = v[b];
            }
        }
        return (b << 6) + offset(x, rev);
    }

    template<int h>
    int xor_block(int k) const {
        const auto& v = level(h);
        int b = k >> 6;
        if (!v[b]) {
            if constexpr (h == 5) return -1;
            else {
                if (h + 1 >= height()) return -1;
                b = xor_block<h + 1>(b);
                if (b < 0) return -1;
            }
        }
        return (b << 6) + argmin_xor_word(v[b], k & 63);
    }

public:
    Fast01() : N(0), B(0), SB(0) {}
    Fast01(int n) { build(n); }
    explicit Fast01(string_view s) { build(s); }

    void build(int n) {
        N = n;
        B = (N >> 6) + ((N & 63) != 0);
        SB = (B + 63) >> 6;
        dat.assign(B, 0ULL);
        sup.assign(SB, 0ULL);
        upper.clear();
        for (int sz = SB; sz > 1;) {
            sz = (sz + 63) >> 6;
            upper.emplace_back(sz, 0ULL);
        }
    }

    // 長さが int に収まる 01 文字列。s[i] が位置 i に対応する。
    void build(string_view s) {
        build((int)s.size());
        for (int b = 0; b < (N >> 6); b++) {
            const char* p = s.data() + (b << 6);
            u64 x = 0;
            for (int j = 0; j < 64; j += 8) x |= pack8(p + j) << j;
            dat[b] = x;
        }
        for (int i = N & ~63; i < N; i++)
            dat.back() |= u64(s[i] == '1') << (i & 63);
        rebuild_sup();
    }

    void rebuild_sup() {
        for (int h = 1; h < height(); h++) {
            const auto& lower = level(h - 1);
            auto& higher = level(h);
            for (int b = 0; b < (int)higher.size(); b++) {
                int start = b << 6, len = min(64, (int)lower.size() - start);
                u64 x = 0;
                for (int j = 0; j < len; j++) x |= u64(lower[start + j] != 0) << j;
                higher[b] = x;
            }
        }
    }

    void set_all_zero() {
        for (int h = 0; h < height(); h++) {
            auto& v = level(h);
            fill(v.begin(), v.end(), 0ULL);
        }
    }

    void set_all_one() {
        fill(dat.begin(), dat.end(), ~0ULL);
        if (N & 63) dat.back() = (1ULL << (N & 63)) - 1;
        rebuild_sup();
    }

    // get, set, set1, set0, add は 0 <= k < N が前提。
    int get(int k) const {
        return (dat[k >> 6] >> (k & 63)) & 1;
    }

    void set(int k, bool value) {
        if (!update(dat[k >> 6], k, value)) return;
        for (int h = 1; h < height(); h++) {
            k >>= 6;
            if (!update(level(h)[k >> 6], k, value)) break;
        }
    }

    void set1(int k) { set(k, true); }
    void set0(int k) { set(k, false); }

    void add(int k, int x) {
        if (x == 1) set1(k);
        else if (x == -1) set0(k);
    }

    // x != 0, 0 <= k < 64。立っているビットのうち i ^ k が最小の位置 i。
    static int argmin_xor_word(u64 x, int k) {
        if (!(x & (x - 1))) return __builtin_ctzll(x);
        if (x >> k & 1) return k;
        // ビット位置 i を i ^ k に並べ替える。
        auto permute = [&](int s) {
            u64 mask = ~0ULL / ((1ULL << s) + 1);
            int d = k & s;
            x = ((x & mask) << d) | ((x & ~mask) >> d);
        };
        permute(32); permute(16); permute(8);
        permute(4); permute(2); permute(1);
        return __builtin_ctzll(x) ^ k;
    }

    // 0 <= k < N。i ^ k が最小の 1 の位置 i。存在しないなら -1。
    int argmin_xor(int k) const {
        return xor_block<0>(k);
    }

    // 0 <= k < N。rev が false なら k 以上で最小、true なら k 以下で最大の 1 の位置。
    // どちらも存在しないなら -1。
    int find(int k, bool rev) const {
        u64 x = dat[k >> 6];
        u64 left = x << (63 - (k & 63)), right = x >> (k & 63);
        if (rev ? left : right)
            return rev ? k - __builtin_clzll(left) : k + __builtin_ctzll(right);
        int b = find_block<1>(k >> 6, rev);
        return b < 0 ? -1 : (b << 6) + offset(dat[b], rev);
    }

    // k 以上で最小の 1 の位置。存在しないなら N。
    // 更新・next・prev は O(log_64(max(N, 2)))。
    int next(int k) const {
        if (k < 0) k = 0;
        if (k >= N) return N;
        int i = find(k, false);
        return i < 0 ? N : i;
    }

    // k 以下で最大の 1 の位置。存在しないなら -1。
    int prev(int k) const {
        if (k < 0 || N == 0) return -1;
        if (k >= N) k = N - 1;
        return find(k, true);
    }
};
