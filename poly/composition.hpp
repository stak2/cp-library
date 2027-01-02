#pragma once
#include "polynomial.hpp"
#include <vector>
#include <cassert>
#include <bit>
using namespace std;

template <typename mint>
Polynomial<mint> power_projection_ntt(Polynomial<mint> f, Polynomial<mint> g = {1}, int m = -1) {
    using poly = Polynomial<mint>;
    if (f.empty()) return poly(m+1,0);
    if (f[0] != 0) {
        mint c = f[0];
        f[0] = 0;
        poly a = power_projection_ntt(f, g, m);
        for (int i = 0; i <= m; i++) a[i] *= bc.finv(i);
        poly b(m+1);
        mint pc = 1;
        for (int i = 0; i <= m; i++) b[i] = bc.finv(i) * pc, pc *= c;
        a *= b; a.resize(m+1);
        for (int i = 0; i <= m; i++) a[i] *= bc.fact(i);
        return a;
    }

    int fn = f.size();
    if(m == -1) m = fn - 1;
    g.resize(fn);
    int n = 1;
    while (n < fn) n *= 2;
    f.resize(n);
    reverse(g.begin(), g.end());
    g.resize(n);
    reverse(g.begin(), g.end());

    vector<int> br(2 * n);
    const int log = 31 - countl_zero(static_cast<unsigned>(2 * n));
    for (int i = 0; i < 2 * n; i++) br[i] = (br[i >> 1] >> 1) + ((i & 1) << (log - 1));
    constexpr auto &info = ntt_impl::get_info<mint>();
    // r^{-1}.pow(2^trz / (4*n))
    const mint w = info.iroot[countr_zero(static_cast<unsigned>(n)) + 2];
    vector<mint> wp(n * 2);
    mint wi = 1;
    for (int i : br) wp[i] = wi, wi *= w;
    const int inv2 = mint::raw(2).inv();

    int k = 1;
    poly p(n * 2), q(n * 2);
    for (int i = 0; i < n; i++) p[i] = g[i], q[i] = -f[i];

    while (n > 1) {
        p.resize(4 * n * k);
        q.resize(4 * n * k);
        q[2 * n * k] = 1;
        p.ntt(); q.ntt();
        for (int i = 0; i < 2 * n * k; i++) {
            p[i] = wp[i] * inv2 * (p[2*i] * q[2*i+1] - p[2*i+1] * q[2*i]);
            q[i] = q[2*i] * q[2*i+1];
        }
        p.resize(2 * n * k);
        q.resize(2 * n * k);
        p.intt(); q.intt();
        for (int i = 0; i < 2 * k; i++) {
            for (int j = n / 2; j < n; j++) {
                p[n * i + j] = q[n * i + j] = 0;
            }
        }
        q[0] = 0;
        n /= 2; k *= 2;
    }
    poly pk(k),qk(k+1);
    for (int i = 0; i < k; i++) pk[i] = p[2 * i];
    for (int i = 0; i < k; i++) qk[i] = q[2 * i];
    qk[k] = 1;
    reverse(pk.begin(), pk.end());
    reverse(qk.begin(), qk.end());
    return (pk * qk.inv(m+1)).pre(m+1);
}

// g(f(x))
template <typename mint>
Polynomial<mint> composition_ntt(Polynomial<mint> f, Polynomial<mint> g, int deg = -1) {
    using poly = Polynomial<mint>;

    if (deg == -1) deg = max(f.size(), g.size());
    int n = 1;
    while (n < deg) n *= 2;
    f.resize(n); g.resize(n);

    vector<int> br(2 * n);
    const int log = countr_zero(static_cast<unsigned>(2 * n));
    for (int i = 0; i < 2 * n; i++) br[i] = (br[i >> 1] >> 1) + ((i & 1) << (log - 1));
    constexpr auto &info = ntt_impl::get_info<mint>();
    // r^{-1}.pow(2^trz / (4*n))
    const mint w = info.iroot[countr_zero(static_cast<unsigned>(n)) + 2];
    vector<mint> wp(2 * n);
    mint wi = 1;
    for (int i : br) wp[i] = wi, wi *= w;
    const mint inv2 = mint::raw(2).inv();

    auto transposed_ntt = [&] (poly &p) -> void {
        int sz = p.size();
        p.intt();
        reverse(p.begin() + 1, p.end());
        for (mint &x : p) x *= sz;
    };

    auto transposed_intt = [&] (poly &p) -> void {
        mint sz_inv = mint::raw(p.size()).inv();
        reverse(p.begin() + 1, p.end());
        p.ntt();
        for (mint &x : p) x *= sz_inv;
    };

    auto rec = [&] (this auto self, int n, int k, poly q) -> poly {
        if (n == 1) {
            reverse(g.begin(), g.end());
            poly p(2 * k);
            for (int i = 0; i < k; i++) p[2 * i] = g[i];
            return p;
        }
        q.resize(4 * n * k);
        q[2 * n * k] = 1;
        q.ntt();
        poly nq(2 * n * k);
        for (int i = 0; i < 2 * n * k; i++) nq[i] = q[2*i] * q[2*i+1];
        nq.intt();
        for (int i = 0; i < 2 * k; i++) {
            for (int j = n / 2; j < n; j++) {
                nq[i * n + j] = 0;
            }
        }
        nq[0] = 0;
        poly p = self(n / 2, k * 2, nq);
        for (int i = 0; i < 2 * k; i++) {
            for (int j = n / 2; j < n; j++) {
                p[i * n + j] = 0;
            }
        }
        transposed_intt(p);
        p.resize(4 * n * k);
        for (int i = 2 * n * k - 1; i >= 0; i--) {
            p[2 * i + 1] = wp[i] * -inv2 * q[2 * i] * p[i];
            p[2 * i] = wp[i] * inv2 * q[2 * i + 1] * p[i];
        }
        transposed_ntt(p);
        p.resize(2 * n * k);
        return p;
    };

    poly q(n * 2);
    for (int i = 0; i < n; i++) q[i] = -f[i];
    poly p = rec(n, 1, q);
    return p.pre(n).rev().pre(deg);
}

// f^<-1>, [x^0] f = 0, [x^1] f != 0
template <typename mint>
Polynomial<mint> compositional_inverse(Polynomial<mint> f) {
    using poly = Polynomial<mint>;
    const int n = (int)f.size() - 1;
    if (n == -1) return {};
    assert(f[0] == mint(0));
    if (n == 0) return f;
    assert(f[1] != mint(0));
    mint c = f[1];
    mint ic = c.inv();
    for (auto &x : f) x *= ic;
    poly a = power_projection_ntt(f);
    poly g(n);
    for (int i = 1; i <= n; i++) g[n - i] = a[i] * n * bc.inv(i);
    g = g.pow(-bc.inv(n));
    g.insert(g.begin(), mint(0));
    mint pw = 1;
    for (auto &x : g) x *= pw, pw *= ic;
    return g;
}
