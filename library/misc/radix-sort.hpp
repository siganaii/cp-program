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
    auto code = [&](const T& x, int digits) -> U {
        U bias = is_signed_v<K> ? U(1) << (digits - 1) : 0;
        return U(invoke(key, x)) + bias;
    };

    const size_t n = a.size();
    if (n < 128) {
        stable_sort(a.begin(), a.end(), [&](const T& x, const T& y) {
            return invoke(key, x) < invoke(key, y);
        });
        return;
    }
    auto run = [&]<int width, int digits, class Count = size_t>() {
        constexpr int base = 1 << width, passes = (digits + width - 1) / width;
        Count cnt[passes][base] = {};
        for (const T& x : a) {
            U k = code(x, digits);
            for (int p = 0; p < passes; ++p) ++cnt[p][(k >> (p * width)) & (base - 1)];
        }

        vector<T> tmp(n);
        T *src = a.data(), *dst = tmp.data();
        #pragma GCC unroll 8
        for (int p = 0; p < passes; ++p) {
            auto digit = [&](const T& x) { return (code(x, digits) >> (p * width)) & (base - 1); };
            if (cnt[p][digit(src[0])] == n) continue;
            Count pos = 0;
            int limit = 1 << min(width, digits - p * width);
            for (int j = 0; j < limit; ++j) pos += exchange(cnt[p][j], pos);
            #pragma GCC unroll 4
            for (size_t i = 0; i < n; ++i) {
                size_t j = cnt[p][digit(src[i])]++;
                dst[j] = static_cast<T&&>(src[i]);
            }
            swap(src, dst);
        }
        if (src != a.data()) move(src, src + n, a.begin());
    };
    // 小さい配列では度数表の初期化と累積和を軽くする。16 bit 以下なら桁数も増えない。
    if constexpr (bits <= 16) run.template operator()<8, bits>();
    else if (n < 4096) run.template operator()<8, bits, unsigned>();
    else {
        // 正負が混在しても、全キーが収まるなら符号拡張された上位桁を処理しない。
        if constexpr (bits == 64 || is_signed_v<K>) {
            constexpr int narrow = bits == 64 ? 33 : 22;
            U first = code(a.front(), narrow);
            if (((first | code(a[n / 2], narrow) | code(a.back(), narrow)) >> narrow) == 0) {
                U diff = 0;
                for (const T& x : a) diff |= code(x, narrow) ^ first;
                if (!diff) return;
                if (!(diff >> narrow)) return run.template operator()<11, narrow>();
            }
        }
        run.template operator()<11, bits>();
    }
}
