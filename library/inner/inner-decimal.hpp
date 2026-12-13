#pragma once

namespace inner {

// p から8バイト読み取れること。先頭の文字を下位バイトに置く。
inline uint64_t load_eight(const char* p) {
    uint64_t digits;
    memcpy(&digits, p, sizeof(digits));
#if defined(__BYTE_ORDER__) && defined(__ORDER_BIG_ENDIAN__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
    digits = __builtin_bswap64(digits);
#endif
    return digits;
}

// 下位 8k ビットが 0 なら先頭 k バイトはすべて数字（k = 1..8）。
inline uint64_t non_digit_mask(uint64_t digits) {
    // '9' に 0x46 を足すと 0x7f になり、'0' は 0x30。
    return ((digits + 0x4646464646464646ULL) | (digits - 0x3030303030303030ULL))
           & 0x8080808080808080ULL;
}

inline bool eight_digits(uint64_t digits) {
    return non_digit_mask(digits) == 0;
}

inline uint32_t parse_four(uint32_t digits) {
    digits ^= 0x30303030U;
    digits = (digits * 10 + (digits >> 8)) & 0x00ff00ffU;
    return (digits * 100 + (digits >> 16)) & 0xffffU;
}

inline uint32_t parse_eight(uint64_t digits) {
    // 2 桁ずつ a, b, c, d にまとめ、偶数番目と奇数番目を並行に計算する。
    digits ^= 0x3030303030303030ULL;
    digits = (digits * 10 + (digits >> 8)) & 0x00ff00ff00ff00ffULL;
    // 上位 32 ビットに a * 10^6 + c * 10^2 と b * 10^4 + d を作る。
    constexpr uint64_t mask = 0x000000ff000000ffULL;
    uint64_t even = (digits & mask) * ((1000000ULL << 32) + 100);
    uint64_t odd = ((digits >> 16) & mask) * ((10000ULL << 32) + 1);
    return static_cast<uint32_t>((even + odd) >> 32);
}

struct DecimalTable {
    char digits[40000]{};

    constexpr DecimalTable() {
        for (int i = 0; i < 10000; ++i) {
            for (int j = 3, v = i; j >= 0; --j, v /= 10) digits[i * 4 + j] = '0' + v % 10;
        }
    }
};

inline constexpr DecimalTable decimal;

inline char* write_four(char* p, uint32_t value) {
    memcpy(p, decimal.digits + value * 4, 4);
    return p + 4;
}

inline char* write_eight(char* p, uint32_t value) {
    return write_four(write_four(p, value / 10000), value % 10000);
}

// bigint の下位ブロックを先頭の 0 も含めて9桁書く。
inline char* write_nine(char* p, uint32_t value) {
    *p++ = '0' + value / 100000000;
    return write_eight(p, value % 100000000);
}

}  // namespace inner
