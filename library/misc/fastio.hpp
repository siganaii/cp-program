#pragma once
#include "library/inner/inner-decimal.hpp"

struct MultiPrecisionInteger;

namespace fastio {

template <typename... Ts>
bool rd(Ts&... values);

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
        int c;
        while ((c = peek()) != EOF && c <= ' ') ++pos;
        return c;
    }

    void skip_token() {
        while (peek() > ' ') ++pos;
    }

    // 現在のバッファ内で区切りまで進める。返した範囲は次の補充まで有効。
    string_view token_part() {
        size_t begin = pos;
        while (end - pos >= 8) {
            uint64_t x = inner::load_eight(data + pos);
            // 0x21 未満のバイトがあれば、残りを1文字ずつ確認する。
            if ((x - 0x2121212121212121ULL) & ~x & 0x8080808080808080ULL) break;
            pos += 8;
        }
        while (pos < end && static_cast<unsigned char>(data[pos]) > ' ') ++pos;
        return string_view(data + begin, pos - begin);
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
bool read_integer_slow(T& value) {
    using U = magnitude_type<T>;
    using Limits = numeric_limits<T>;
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

    U magnitude = 0;
    constexpr int digits = numeric_limits<U>::digits10;
    // 64 bit は19桁、128 bit は38桁までオーバーフローしない。
    if (input.end - input.pos > digits) {
        const char* p = input.data + input.pos;
        const char* last = p + digits;
        for (int i = 0; i < digits / 8; ++i) {
            uint64_t block = inner::load_eight(p);
            uint64_t mask = inner::non_digit_mask(block);
            if (mask) {
                if (uint32_t(mask) == 0) {
                    magnitude = magnitude * 10000 + inner::parse_four(uint32_t(block));
                    p += 4;
                }
                break;
            }
            magnitude = magnitude * 100000000 + inner::parse_eight(block);
            p += 8;
        }
        while (p < last && is_digit(*p)) magnitude = magnitude * 10 + (*p++ - '0');
        input.pos = p - input.data;
        c = static_cast<unsigned char>(*p);
    }

    // 端数の桁とバッファ境界では範囲を確認しながら続きから読む。
    U limit = static_cast<U>(Limits::max()) + negative;
    while (is_digit(c)) {
        unsigned digit = c - '0';
        if (magnitude > limit / 10 || (magnitude == limit / 10 && digit > limit % 10)) break;
        magnitude = magnitude * 10 + digit;
        ++input.pos;
        c = input.peek();
    }
    if (c > ' ' || magnitude > limit) {
        input.skip_token();
        return false;
    }
    if (c != EOF) ++input.pos;
    value = static_cast<T>(negative ? U(0) - magnitude : magnitude);
    return true;
}

// p から digits10 + 1 バイト読めること。T に必ず収まる桁数まで符号なし部分を読む。
// 区切りまで確認できなければ入力位置と value を変えずに false を返す。
template<class T>
[[gnu::always_inline]] inline bool read_decimal(const char* p, T& value) {
    uint64_t block = inner::load_eight(p);
    uint64_t mask = inner::non_digit_mask(block);
    if (mask) {
        unsigned n = __builtin_ctzll(mask) / 8;
        if (!n || static_cast<unsigned char>(p[n]) > ' ') return false;
        // 先頭 n 桁を右詰めし、空いた桁を '0' で埋める。
        constexpr uint64_t zero = 0x3030303030303030ULL;
        value = inner::parse_eight(((block ^ zero) << (64 - 8 * n)) ^ zero);
        input.pos = p - input.data + n + 1;
        return true;
    } else if (is_digit(p[8]) && static_cast<unsigned char>(p[9]) <= ' ') {
        value = inner::parse_eight(block) * 10 + (p[8] - '0');
        input.pos = p - input.data + 10;
        return true;
    } else if (static_cast<unsigned char>(p[8]) <= ' ') {
        value = inner::parse_eight(block);
        input.pos = p - input.data + 9;
        return true;
    } else if constexpr (sizeof(T) == 8) {
        uint64_t x = inner::parse_eight(block);
        const char* last = p + numeric_limits<T>::digits10;
        p += 8;
        uint64_t next = inner::load_eight(p);
        if (inner::eight_digits(next)) {
            x = x * 100000000 + inner::parse_eight(next);
            p += 8;
        }
        while (p < last && is_digit(*p)) x = x * 10 + (*p++ - '0');
        if (static_cast<unsigned char>(*p) > ' ') return false;
        value = static_cast<T>(x);
        input.pos = p - input.data + 1;
        return true;
    }
    return false;
}

template <typename T, enable_if_t<numeric_limits<T>::is_integer, int> = 0>
[[gnu::always_inline]] inline bool read(T& value) {
    using Limits = numeric_limits<T>;
    if constexpr (Limits::digits10 >= 9 && sizeof(T) <= 8) {
        if (input.end - input.pos >= Limits::digits10 + 2) {
            const char* p = input.data + input.pos;
            if (Limits::is_signed && *p == '-') {
                if (read_decimal(p + 1, value)) {
                    value = -value;
                    return true;
                }
            } else if (read_decimal(p, value)) return true;
        }
    }
    return read_integer_slow(value);
}

inline bool read(char& value) {
    int c = input.skip_space();
    if (c == EOF) return false;
    value = input.data[input.pos++];
    if (input.pos < input.end && static_cast<unsigned char>(input.data[input.pos]) <= ' ') ++input.pos;
    return true;
}

inline void read_token_tail(string& token) {
    while (input.peek() > ' ') token.append(input.token_part());
}

inline bool read(string& value) {
    if (input.skip_space() == EOF) return false;
    value.assign(input.token_part());
    read_token_tail(value);
    return true;
}

template <typename T, enable_if_t<is_same_v<T, MultiPrecisionInteger>, int> = 0>
bool read(T& value) {
    if (input.skip_space() == EOF) return false;
    string_view part = input.token_part();
    if (input.pos < input.end) return value.assign(part);
    // バッファをまたぐときだけ文字列に退避する。
    string token(part);
    read_token_tail(token);
    return value.assign(token);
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

template <class T>
auto read(T& value) -> decltype(T::get_mod(), value.get(), bool()) {
    if (input.end - input.pos >= 10) {
        const char* p = input.data + input.pos;
        uint64_t digits = inner::load_eight(p);
        if (static_cast<unsigned char>(p[9]) <= ' ' && is_digit(p[8]) && inner::eight_digits(digits)) {
            value = T(inner::parse_eight(digits) * 10 + (p[8] - '0'));
            input.pos += 10;
            return true;
        }
        if (static_cast<unsigned char>(p[1]) <= ' ' && is_digit(p[0])) {
            value = T(p[0] - '0');
            input.pos += 2;
            return true;
        }
    }
    long long x;
    if (!read(x)) return false;
    value = T(x);
    return true;
}

template <class T, class U>
bool read(pair<T, U>& value) {
    return fastio::rd(value.first, value.second);
}

template <class... Ts>
bool read(tuple<Ts...>& values) {
    return apply([](auto&... xs) { return fastio::rd(xs...); }, values);
}

template <class V>
auto read(V& values) -> decltype(values.begin(), values.end(), bool()) {
    for (auto&& x : values) {
        if constexpr (is_same_v<typename V::value_type, bool>) {
            bool b;
            if (!read(b)) return false;
            x = b;
        } else if (!read(x)) return false;
    }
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

inline char* write_leading_four(char* p, uint32_t value) {
    int length = 1 + (value >= 10) + (value >= 100) + (value >= 1000);
    memcpy(p, inner::decimal.digits + value * 4 + 4 - length, 4);
    return p + length;
}

inline char* write_leading(char* p, uint32_t value) {
    if (value < 10000) return write_leading_four(p, value);
    return inner::write_four(write_leading_four(p, value / 10000), value % 10000);
}

inline char* write_uint64(char* p, uint64_t value) {
    if (value < 100000000) return write_leading(p, value);
    uint64_t high = value / 100000000;
    if (high >= 100000000) {
        p = write_leading(p, high / 100000000);
        p = inner::write_eight(p, high % 100000000);
    } else {
        p = write_leading(p, high);
    }
    return inner::write_eight(p, value % 100000000);
}

inline char* write_sixteen(char* p, uint64_t value) {
    return inner::write_eight(inner::write_eight(p, value / 100000000), value % 100000000);
}

// 64 bit ずつに分けて乗算し、256 bit の積の上位128 bit を返す。
inline __uint128_t multiply_high(__uint128_t x, __uint128_t y) {
    using U = __uint128_t;
    uint64_t xh = x >> 64, xl = uint64_t(x);
    uint64_t yh = y >> 64, yl = uint64_t(y);
    U mid = U(xh) * yl + ((U(xl) * yl) >> 64);
    return U(xh) * yh + (mid >> 64) + ((U(xl) * yh + uint64_t(mid)) >> 64);
}

inline char* write_uint128(char* p, __uint128_t value) {
    constexpr uint64_t base = 10000000000000000ULL;
    if (value <= numeric_limits<uint64_t>::max()) return write_uint64(p, value);

    // floor(2^128 / base) との積の上位128 bit は、正しい商かそれより1小さい値。
    // 仮の余りは 2*base 未満なので、64 bit で高々1回補正すればよい。
    constexpr __uint128_t inv = numeric_limits<__uint128_t>::max() / base;
    __uint128_t high = multiply_high(value, inv);
    uint64_t low = uint64_t(value - high * base);
    if (low >= base) {
        ++high;
        low -= base;
    }
    if (high <= numeric_limits<uint64_t>::max()) {
        p = write_uint64(p, high);
    } else {
        // high は最大75 bit。base の因子 2^16 で先に割ると64 bit 除算で済む。
        uint64_t top = uint64_t(high >> 16) / (base >> 16);
        p = write_leading(p, top);
        p = write_sixteen(p, uint64_t(high - __uint128_t(top) * base));
    }
    return write_sixteen(p, low);
}

template <bool Newline = false, typename T>
void write_integer(T value) {
    using U = magnitude_type<T>;
    U magnitude = static_cast<U>(value);
    bool negative = false;
    if constexpr (numeric_limits<T>::is_signed) negative = value < 0;
    if (negative) magnitude = U(0) - magnitude;
    // 先頭ブロックの固定長ストアのために 3 バイト余分に確保する。
    if (buffer_size - output.size < numeric_limits<T>::digits10 + 6 + Newline) output.drain();
    char* p = output.data + output.size;
    if (negative) *p++ = '-';
    if constexpr (sizeof(T) <= sizeof(uint64_t)) p = write_uint64(p, magnitude);
    else p = write_uint128(p, magnitude);
    if constexpr (Newline) *p++ = '\n';
    output.size = p - output.data;
}

template <typename T, enable_if_t<numeric_limits<T>::is_integer, int> = 0>
void write(T value) { write_integer(value); }

template <typename T, enable_if_t<is_same_v<T, MultiPrecisionInteger>, int> = 0>
void write(const T& value) {
    static_assert(T::logD == 9);
    if (value.is_zero()) return write('0');
    if (value.neg) write('-');
    size_t i = value.dat.size();
    if (value.dat.back() < 100000000) {
        if (buffer_size - output.size < 8) output.drain();
        output.size = write_leading(output.data + output.size, value.dat[--i]) - output.data;
    }
    while (i > 0) {
        if (buffer_size - output.size < 9) output.drain();
        inner::write_nine(output.data + output.size, value.dat[--i]);
        output.size += 9;
    }
}

template <typename T, enable_if_t<is_floating_point_v<T>, int> = 0>
void write(T value) {
    char digits[128];
    int size = snprintf(digits, sizeof(digits), "%.*Lg",
        numeric_limits<T>::max_digits10, static_cast<long double>(value));
    if (size > 0 && static_cast<size_t>(size) < sizeof(digits)) {
        write(string_view(digits, size));
    }
}

template <class T>
auto write(const T& value) -> decltype(T::get_mod(), value.get(), void()) {
    write(value.get());
}

template <class V, class S = char, enable_if_t<!is_convertible_v<const V&, string_view>, int> = 0>
auto write(const V& values, const S& delimiter = ' ') -> decltype(values.begin(), values.end(), void()) {
    bool first = true;
    for (const typename V::value_type& x : values) {
        if (!first) write(delimiter);
        write(x);
        first = false;
    }
}

template <class S>
struct Separator { S value; };

struct SeparatorKey {
    template <class S>
    constexpr Separator<S> operator=(S value) const { return {value}; }
};

}  // namespace detail

inline constexpr detail::SeparatorKey sep{};

// pair・tuple は先頭から順に、vector は現在の要素数だけ読み込む。modint は long long の範囲。
// EOF や不正な値では false を返す。失敗した要素以降は変更しない。
template <typename... Ts>
bool rd(Ts&... values) {
    return (detail::read(values) && ...);
}

// 引数を順に連結する。vector の要素間は空白区切りで、末尾に区切りは付けない。
template <typename... Ts>
void wt(const Ts&... values) {
    (detail::write(values), ...);
}

// wt(v, sep = ',') や wtn(v, sep = ", ") で区切りを指定できる。
template <class V, class S>
void wt(const V& values, const detail::Separator<S>& delimiter) {
    detail::write(values, delimiter.value);
}

template <typename... Ts>
void wtn(const Ts&... values) {
    wt(values...);
    detail::write('\n');
}

template <typename T, enable_if_t<numeric_limits<decay_t<T>>::is_integer && !is_same_v<T, char>, int> = 0>
void wtn(const T& value) { detail::write_integer<true>(value); }

inline void flush() {
    detail::output.drain();
    fflush(stdout);
}

}  // namespace fastio
