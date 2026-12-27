#pragma once

namespace inner {
// 長さを受け取れる場合は3引数を優先する。A, B の順序は各データ構造の従来の仕様に従う。
template <auto mapping, class A, class B, class Len = int>
inline constexpr auto mapping_with_length = [](const A& a, const B& b, Len len) {
    if constexpr (requires { mapping(a, b, len); }) return mapping(a, b, len);
    else return mapping(a, b);
};
}
