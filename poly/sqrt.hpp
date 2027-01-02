#pragma once
#include "polynomial.hpp"
using namespace std;

#include <optional>
// Odd NTT prime. Empty means no square root modulo x^deg (deg > 0).
// Choose the smaller residue for the first nonzero coefficient.
template <typename mint>
Polynomial<mint> sqrt(Polynomial<mint> f, int deg = -1) {
    using poly = Polynomial<mint>;
    if (deg == -1) deg = (int)f.size();
    assert(deg >= 0);
    int len = std::min(deg, (int)f.size()), l = 0;
    while (l < len && f[l] == 0) ++l;
    if (l == len) return poly(deg);
    if (l & 1) return {};
    auto root = scalar_sqrt(f[l]);
    if (!root) return {};
    int n = deg - l;
    auto shift_l = [&](int i) { return i < len-l ? f[l+i] : mint(0); };
    constexpr int cutoff = 128;
    int start = std::min(n, cutoff);
    poly g(start);
    g[0] = *root;
    mint scale = (g[0] * 2).inv();
    for (int i = 1; i < start; ++i) {
        mint sum = 0;
        for (int j = 1; 2*j < i; ++j) sum += g[j] * g[i-j];
        sum += sum;
        if (!(i & 1)) sum += g[i/2] * g[i/2];
        g[i] = (shift_l(i) - sum) * scale;
    }
    // Only the upper half of (f-g^2)/(2g) is needed.
    for (int d = start; d < n; d *= 2) {
        poly h = g.inv(d);
        h.resize(2*d);
        h.ntt();
        poly err = g.pre(2*d);
        err.ntt();
        for (auto &v : err) v *= v;
        err.intt();
        for (int i = 0; i < d; ++i) err[i] = shift_l(d+i) - err[d+i];
        std::fill(err.begin()+d, err.end(), mint(0));
        err.ntt();
        for (int i = 0; i < 2*d; ++i) err[i] *= h[i];
        err.intt();
        mint half = mint::raw(mint::mod()/2 + 1);
        for (int i = 0; i < std::min(d,n-d); ++i) g.emplace_back(err[i]*half);
    }
    g <<= l/2;
    g.resize(deg);
    return g;
}

template <typename mint>
std::optional<mint> scalar_sqrt(mint a) {
    if (a == 1) return mint(1);
    int p = mint::mod(), q = p-1, s = 0;
    assert(p > 2 && (p & 1));
    if (a.pow(q/2) != 1) return std::nullopt;
    while (!(q & 1)) q >>= 1, ++s;
    mint z = 2;
    while (z.pow((p-1)/2) == 1) ++z;
    mint c = z.pow(q), t = a.pow(q), r = a.pow((q+1)/2);
    while (t != 1) {
        int i = 0;
        for (mint u = t; u != 1; u *= u) ++i;
        assert(i < s);
        mint b = c.pow(1LL << (s-i-1));
        r *= b;
        c = b*b;
        t *= c;
        s = i;
    }
    return r.val() < (-r).val() ? r : -r;
}

