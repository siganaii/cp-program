#pragma once

/// 整数キーの昇順に安定ソートする。同じキーの要素は元の順序を保つ。
/// radix_sort(a) は要素の値、radix_sort(a, key) は key で指定した値を使う。
/// キーは bool 以外の 64 bit 以下の整数。vector<bool> は対象外。
/// T はデフォルト構築、ムーブ構築、ムーブ代入、swap が可能であること。
/// 固定長の整数キーに対し時間・追加領域ともに O(N)。
template<class T, class Key = identity>
void radix_sort(vector<T>& a, Key key = {}) {
    using K = remove_cvref_t<invoke_result_t<Key&, const T&>>;
    static_assert(is_integral_v<K> && !is_same_v<K, bool> && sizeof(K) <= 8);
    using U = make_unsigned_t<K>;
    constexpr int bits = numeric_limits<U>::digits;
    constexpr U sign = is_signed_v<K> ? U(1) << (bits - 1) : 0;
    auto code = [&](const T& x) -> U { return U(invoke(key, x)) ^ sign; };

    const size_t n = a.size();
    if (n < 128) {
        stable_sort(a.begin(), a.end(), [&](const T& x, const T& y) { return code(x) < code(y); });
        return;
    }
    constexpr int width = 11, base = 1 << width, passes = (bits + width - 1) / width;
    size_t cnt[passes][base] = {};
    for (const T& x : a) {
        U k = code(x);
        for (int p = 0; p < passes; ++p) ++cnt[p][(k >> (p * width)) & (base - 1)];
    }

    vector<T> tmp(n);
    T *src = a.data(), *dst = tmp.data();
    for (int p = 0; p < passes; ++p) {
        auto digit = [&](const T& x) { return (code(x) >> (p * width)) & (base - 1); };
        if (cnt[p][digit(src[0])] == n) continue;
        size_t pos = 0;
        for (auto& count : cnt[p]) pos += exchange(count, pos);
        for (size_t i = 0; i < n; ++i) {
            size_t j = cnt[p][digit(src[i])]++;
            dst[j] = static_cast<T&&>(src[i]);
        }
        swap(src, dst);
    }
    if (src != a.data()) move(src, src + n, a.begin());
}
