#pragma once
#include "library/matrix/matrix.hpp"
#include "library/matrix/strassen.hpp"

namespace matrix_internal {
// 大きな密行列で Strassen 法を使う場合、入力と出力の総要素数に比例する作業領域を使う。
template<uint32_t mod>
struct LargeProduct<Matrix<LazyMontgomeryModInt<mod>>> {
    using T = LazyMontgomeryModInt<mod>;
    static bool run(const Matrix<T>& a, const Matrix<T>& b, Matrix<T>& c) {
        int n = a.H(), p = a.W(), m = b.W(), side = min({n, p, m});
        if (side < 256 || side < max({n, p, m}) / 4) return false;
        int depth = side >= 1024 ? 3 : side >= 512 ? 2 : 1;
        Strassen<T>::run(a.A, b.A, c.A, depth);
        return true;
    }
};
}
