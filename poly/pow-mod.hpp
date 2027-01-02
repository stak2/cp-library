#pragma once
#include "polynomial.hpp"
using namespace std;

template <typename mint>
Polynomial<mint> poly_pow_mod(const Polynomial<mint> &f, long long k, const Polynomial<mint> &g) {
    if (k == 0) return Polynomial<mint>{1};
    if (k == 1) return f % g;
    Polynomial<mint> res = poly_pow_mod(f, k / 2, g);
    res *= res;
    res %= g;
    if (k & 1) {
        res *= f;
        res %= g;
    }
    return res;
}

