#pragma once

namespace fastio {
namespace detail {

inline constexpr size_t buffer_size = 1 << 16;

struct InputBuffer {
    char data[buffer_size];
    size_t pos = 0, end = 0;
    bool finished = false;

    int peek() {
        if (pos == end) {
            if (finished) return EOF;
            end = fread(data, 1, buffer_size, stdin);
            pos = 0;
            if (end == 0) {
                finished = true;
                return EOF;
            }
        }
        return static_cast<unsigned char>(data[pos]);
    }

    int skip_space() {
        int c = peek();
        while (c != EOF && c <= ' ') {
            ++pos;
            c = peek();
        }
        return c;
    }

    void skip_token() {
        while (peek() > ' ') ++pos;
    }
};

struct OutputBuffer {
    char data[buffer_size];
    size_t size = 0;

    void drain() {
        if (size == 0) return;
        fwrite(data, 1, size, stdout);
        size = 0;
    }

    ~OutputBuffer() { drain(); }
};

inline InputBuffer input;
inline OutputBuffer output;

inline bool is_digit(int c) { return '0' <= c && c <= '9'; }

template <typename T>
using magnitude_type = conditional_t<(sizeof(T) > sizeof(unsigned long long)),
                                     __uint128_t, unsigned long long>;

template <typename T>
void assign_integer(T& value, magnitude_type<T> magnitude, bool negative) {
    using Limits = numeric_limits<T>;
    using U = magnitude_type<T>;
    if constexpr (Limits::is_signed) {
        if (negative) {
            value = magnitude == static_cast<U>(Limits::max()) + 1
                ? Limits::min() : -static_cast<T>(magnitude);
            return;
        }
    }
    value = static_cast<T>(magnitude);
}

inline uint64_t load_eight(const char* p) {
    uint64_t digits;
    memcpy(&digits, p, sizeof(digits));
#if defined(__BYTE_ORDER__) && defined(__ORDER_BIG_ENDIAN__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
    digits = __builtin_bswap64(digits);
#endif
    return digits;
}

inline bool eight_digits(uint64_t digits) {
    // 8 バイトそれぞれが ASCII の '0' から '9' に入るか判定する。
    // '9' に 0x46 を足すと 0x7f になり、'0' は 0x30。
    return (((digits + 0x4646464646464646ULL) | (digits - 0x3030303030303030ULL))
            & 0x8080808080808080ULL) == 0;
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

// 符号、19 桁、区切りが現在のバッファに収まるときにまとめて読む。
// それ以外は、値と読み取り位置を保持したまま通常の読み取りへ進む。
template <typename T>
bool read_buffered_integer(T& value) {
    const char* p = input.data + input.pos;
    bool negative = *p == '-';
    if (negative && !numeric_limits<T>::is_signed) return false;
    p += negative || *p == '+';
    if (!is_digit(*p)) return false;

    const char* last = p + 19;
    uint64_t magnitude = 0;
    uint64_t digits = load_eight(p);
    if (eight_digits(digits)) {
        magnitude = parse_eight(digits);
        p += 8;
        digits = load_eight(p);
        if (eight_digits(digits)) {
            magnitude = magnitude * 100000000 + parse_eight(digits);
            p += 8;
        }
    }
    while (p != last && is_digit(*p)) {
        magnitude = magnitude * 10 + (*p++ - '0');
    }
    if (static_cast<unsigned char>(*p) > ' ') return false;
    if (magnitude > static_cast<uint64_t>(numeric_limits<T>::max()) + negative) return false;
    input.pos = p - input.data + 1;
    assign_integer(value, magnitude, negative);
    return true;
}

template <typename T, enable_if_t<numeric_limits<T>::is_integer, int> = 0>
bool read(T& value) {
    if constexpr (sizeof(T) <= sizeof(uint64_t)) {
        if (input.end - input.pos >= 21 && read_buffered_integer(value)) return true;
    }
    using Limits = numeric_limits<T>;
    using U = magnitude_type<T>;
    int c = input.skip_space();
    bool negative = c == '-';
    if (negative || c == '+') {
        ++input.pos;
        c = input.peek();
    }
    if (!is_digit(c) || (negative && !Limits::is_signed)) {
        input.skip_token();
        return false;
    }

    U limit = static_cast<U>(Limits::max()) + negative;
    U before_last = limit / 10;
    unsigned last_digit = limit % 10;
    U magnitude = 0;
    do {
        unsigned digit = c - '0';
        if (magnitude > before_last || (magnitude == before_last && digit > last_digit)) {
            input.skip_token();
            return false;
        }
        magnitude = magnitude * 10 + digit;
        ++input.pos;
        c = input.peek();
    } while (is_digit(c));
    if (c > ' ') {
        input.skip_token();
        return false;
    }

    if (c != EOF) ++input.pos;
    assign_integer(value, magnitude, negative);
    return true;
}

inline bool read(char& value) {
    int c = input.skip_space();
    if (c == EOF) return false;
    value = input.data[input.pos++];
    return true;
}

inline bool read(string& value) {
    if (input.skip_space() == EOF) return false;
    value.clear();
    do {
        size_t begin = input.pos;
        while (input.pos < input.end && static_cast<unsigned char>(input.data[input.pos]) > ' ') {
            ++input.pos;
        }
        value.append(input.data + begin, input.pos - begin);
    } while (input.peek() > ' ');
    return true;
}

template <typename T, enable_if_t<is_floating_point_v<T>, int> = 0>
bool read(T& value) {
    string token;
    if (!read(token)) return false;
    char* end;
    errno = 0;
    T parsed;
    if constexpr (is_same_v<T, float>) parsed = strtof(token.c_str(), &end);
    else if constexpr (is_same_v<T, double>) parsed = strtod(token.c_str(), &end);
    else parsed = strtold(token.c_str(), &end);
    if (end != token.c_str() + token.size() || (errno == ERANGE && isinf(parsed))) return false;
    value = parsed;
    return true;
}

inline void write(char value) {
    if (output.size == buffer_size) output.drain();
    output.data[output.size++] = value;
}

inline void write(string_view value) {
    if (value.empty()) return;
    if (value.size() > buffer_size - output.size) output.drain();
    if (value.size() >= buffer_size) {
        fwrite(value.data(), 1, value.size(), stdout);
        return;
    }
    memcpy(output.data + output.size, value.data(), value.size());
    output.size += value.size();
}

struct DecimalTable {
    char digits[40000]{};

    constexpr DecimalTable() {
        for (int i = 0; i < 10000; ++i) {
            int value = i;
            for (int j = 3; j >= 0; --j) {
                digits[i * 4 + j] = '0' + value % 10;
                value /= 10;
            }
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

inline char* write_leading_four(char* p, uint32_t value) {
    int length = 1 + (value >= 10) + (value >= 100) + (value >= 1000);
    memcpy(p, decimal.digits + value * 4 + 4 - length, 4);
    return p + length;
}

inline char* write_leading(char* p, uint32_t value) {
    if (value < 10000) return write_leading_four(p, value);
    return write_four(write_leading_four(p, value / 10000), value % 10000);
}

inline char* write_uint64(char* p, uint64_t value) {
    if (value < 100000000) return write_leading(p, value);
    uint64_t high = value / 100000000;
    if (high >= 100000000) {
        p = write_leading(p, high / 100000000);
        p = write_eight(p, high % 100000000);
    } else {
        p = write_leading(p, high);
    }
    return write_eight(p, value % 100000000);
}

template <bool Newline = false, typename T>
void write_integer(T value) {
    using U = magnitude_type<T>;
    U magnitude = static_cast<U>(value);
    bool negative = false;
    if constexpr (numeric_limits<T>::is_signed) {
        negative = value < 0;
        if (negative) magnitude = U(0) - magnitude;
    }
    if constexpr (sizeof(T) <= sizeof(uint64_t)) {
        // 先頭ブロックの固定長ストアのために 3 バイト余分に確保する。
        if (buffer_size - output.size < numeric_limits<T>::digits10 + 6 + Newline) output.drain();
        char* p = output.data + output.size;
        if (negative) *p++ = '-';
        p = write_uint64(p, magnitude);
        if constexpr (Newline) *p++ = '\n';
        output.size = p - output.data;
    } else {
        char digits[numeric_limits<T>::digits10 + 3];
        char* end = digits + sizeof(digits);
        char* begin = end;
        do {
            *--begin = '0' + magnitude % 10;
            magnitude /= 10;
        } while (magnitude != 0);
        if (negative) *--begin = '-';
        write(string_view(begin, end - begin));
        if constexpr (Newline) write('\n');
    }
}

template <typename T, enable_if_t<numeric_limits<T>::is_integer, int> = 0>
void write(T value) { write_integer(value); }

template <typename T, enable_if_t<is_floating_point_v<T>, int> = 0>
void write(T value) {
    char digits[128];
    int size = snprintf(digits, sizeof(digits), "%.*Lg",
                             numeric_limits<T>::max_digits10, static_cast<long double>(value));
    if (size > 0 && static_cast<size_t>(size) < sizeof(digits)) {
        write(string_view(digits, size));
    }
}

}  // namespace detail

// EOF や不正な値では false を返す。失敗した引数は元の値を保持する。
template <typename... Ts>
bool rd(Ts&... values) {
    return (detail::read(values) && ...);
}

// 引数を順に出力する。空白などの区切りは引数で指定する。
template <typename... Ts>
void wt(const Ts&... values) {
    (detail::write(values), ...);
}

template <typename... Ts>
void wtn(const Ts&... values) {
    wt(values..., '\n');
}

template <typename T, enable_if_t<is_integral_v<T> && !is_same_v<T, char> &&
                                 sizeof(decay_t<T>) <= sizeof(uint64_t), int> = 0>
void wtn(const T& value) { detail::write_integer<true>(value); }

inline void flush() {
    detail::output.drain();
    fflush(stdout);
}

}  // namespace fastio
