#pragma once

/// 群の積 op(a,b)、単位元 e()、逆元 inv(a) を指定する。積は非可換でもよい。
/// 頂点は 0 以上 N 未満。群演算と比較が O(1) なら merge, find, diff は償却 O(α(N))。
template<class T, auto op, auto e, auto inv>
struct PotentialUnionFindGroup {
    vector<int> dat;
    vector<T> pot; // A[parent[x]]^{-1} * A[x]。根では単位元。
    int _N;
    PotentialUnionFindGroup(int N): dat(N,-1),pot(N,e()),_N(N) {}
    int find(int x) {
        int y = dat[x];
        if(y < 0) return x;
        if(dat[y] < 0) return y;
        int r = find(y);
        pot[x] = op(pot[y],pot[x]);
        return dat[x] = r;
    }
    /// A[find(x)]^{-1} * A[x] を返す。
    T potential(int x) {
        find(x);
        return pot[x];
    }
    bool same(int x,int y) {return find(x) == find(y);}
    /// A[y]^{-1} * A[x] を返す。x と y は連結であること。
    T diff(int x,int y) {
        find(x);
        find(y);
        return op(inv(pot[y]),pot[x]);
    }
    /// 連結なら d に A[y]^{-1} * A[x] を代入して true を返す。未連結なら d を変えずに false を返す。
    bool try_diff(int x,int y,T& d) {
        if(!same(x,y)) return false;
        d = op(inv(pot[y]),pot[x]);
        return true;
    }
    /// A[x] = A[y] * p を追加する。既存の制約と矛盾するなら追加せず false を返す。
    bool merge(int x,int y,T p) {
        int rx = find(x), ry = find(y);
        if(rx == ry) return op(pot[y],p) == pot[x];
        if(y != ry) p = op(pot[y],p);
        if(x != rx) p = op(p,inv(pot[x]));
        if(dat[rx] < dat[ry]) swap(rx,ry),p = inv(p);
        dat[ry] += dat[rx];
        dat[rx] = ry;
        pot[rx] = p;
        return true;
    }
    int size(int x) {return -dat[find(x)];}
    vector<vector<int>> groups() {
        vector<int> leader_buf(_N), group_size(_N);
        for (int i = 0; i < _N; i++) {
            leader_buf[i] = find(i);
            group_size[leader_buf[i]]++;
        }
        vector<vector<int>> result(_N);
        for (int i = 0; i < _N; i++) {
            result[i].reserve(group_size[i]);
        }
        for (int i = 0; i < _N; i++) {
            result[leader_buf[i]].push_back(i);
        }
        result.erase(
            remove_if(result.begin(), result.end(),
                           [&](const vector<int>& v) { return v.empty(); }),
            result.end());
        return result;
    }
};

namespace potential_uf_detail {
    template<class T> T zero() {return T();}
    // 最小値の反転などで中間値が符号付き整数の範囲を超える場合も扱う。
    template<class T> T add(T a,const T& b) {
        if constexpr(is_integral_v<T> && is_signed_v<T>) return T(make_unsigned_t<T>(a) + make_unsigned_t<T>(b));
        a += b;
        return a;
    }
    template<class T> T neg(const T& a) {
        if constexpr(is_integral_v<T> && is_signed_v<T>) return T(-make_unsigned_t<T>(a));
        return -a;
    }
    template<class T> T xor_op(const T& a,const T& b) {return a ^ b;}
    template<class T> T id(const T& a) {return a;}
}

/// 加算群。diff(x,y) は A[x] - A[y]。整数型の演算結果は型のビット幅に丸める。
template<class T>
using PotentialUnionFind = PotentialUnionFindGroup<T, potential_uf_detail::add<T>,
    potential_uf_detail::zero<T>, potential_uf_detail::neg<T>>;

/// XOR 群。diff(x,y) は A[x] ^ A[y]。
template<class T>
using PotentialUnionFindXOR = PotentialUnionFindGroup<T, potential_uf_detail::xor_op<T>,
    potential_uf_detail::zero<T>, potential_uf_detail::id<T>>;
