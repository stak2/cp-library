#pragma once
#include "polynomial.hpp"
#include <random>
using namespace std;

namespace poly_gcd_impl {
    template <typename mint> using poly = Polynomial<mint>;
    template <typename mint> using vec = array<Polynomial<mint>, 2>;
    template <typename mint> using mat = array<Polynomial<mint>, 4>;

    template <typename mint>
    mat<mint> operator*(const mat<mint> &a, const mat<mint> &b) {
        poly p0 = a[0]*b[0]+a[1]*b[2];
        poly p1 = a[0]*b[1]+a[1]*b[3];
        poly p2 = a[2]*b[0]+a[3]*b[2];
        poly p3 = a[2]*b[1]+a[3]*b[3];
        p0.shrink(); p1.shrink(); p2.shrink(); p3.shrink();
        return {p0, p1, p2, p3};
    }

    template <typename mint>
    mat<mint> step(const poly<mint> &q) {
        mat<mint> res;
        res[1] = {1}; res[2] = {1}; res[3] = -q;
        return res;
    }

    template <typename mint>
    vec<mint> operator*(const mat<mint> &a, const vec<mint> &b) {
        poly p0 = a[0]*b[0]+a[1]*b[1];
        poly p1 = a[2]*b[0]+a[3]*b[1];
        p0.shrink(); p1.shrink();
        return {p0, p1};
    }

    template <typename mint>
    mat<mint> half_gcd(vec<mint> a) {
        assert(a[0].size() > a[1].size() and !a[1].empty());
        int m = (int)a[0].size() / 2;
        if ((int)a[1].size() <= m) {
            mat<mint> res;
            res[0] = {1}; res[3] = {1};
            return res;
        }
        mat<mint> f1 = half_gcd<mint>(vec<mint>{poly<mint>(a[0].begin() + m, a[0].end()), poly<mint>(a[1].begin() + m, a[1].end())});
        a = f1 * a;
        if ((int)a[1].size() <= m) return f1;
        mat<mint> g = step(a[0] / a[1]);
        f1 = g * f1; a = g * a;
        if ((int)a[1].size() <= m) return f1;
        int k = 2 * m + 1 - (int)a[0].size();
        mat<mint> f2 = half_gcd<mint>(vec<mint>{poly<mint>(a[0].begin() + k, a[0].end()), poly<mint>(a[1].begin() + k, a[1].end())});
        return f2 * f1;
    }

    template <typename mint>
    mat<mint> aux_gcd(vec<mint> a) {
        assert(a[0].size() > a[1].size() and !a[1].empty());
        mat<mint> h = half_gcd<mint>(a);
        a = h * a;
        if (a[1].empty()) return h;
        mat<mint> s = step<mint>(a[0] / a[1]);
        h = s * h; a = s * a;
        if (a[1].empty()) return h;
        return aux_gcd<mint>(a) * h;
    }

    template <typename mint>
    tuple<poly<mint>, poly<mint>, poly<mint>> poly_extgcd(const poly<mint> &f, const poly<mint> &g) {
        mat<mint> s = step<mint>(f / g);
        mat<mint> m = s;
        vec<mint> sa = s * vec<mint>{f, g};
        if (!sa[1].empty()) m = aux_gcd<mint>(sa) * m;
        poly res = f*m[0] + g*m[1];
        res.shrink();
        return {res, m[0], m[1]};
    }

    template <typename mint>
    poly<mint> poly_gcd(poly<mint> f, poly<mint> g) {
        f.shrink();
        g.shrink();
        if (f.empty()) return g;
        if (g.empty()) return f;
        poly<mint> res = get<0>(poly_extgcd<mint>(f, g));
        mint h_inv = res.back().inv();
        for (auto &c : res) c *= h_inv;
        return res;
    }

    template <typename mint>
    pair<bool, poly<mint>> poly_inv_mod(poly<mint> f, poly<mint> g) {
        auto [r, x, y] = poly_extgcd(f, g);
        if (r.size() > 1) return {false, poly<mint>{}};
        mint r_inv = r[0].inv();
        for (auto &c : x) c *= r_inv;
        return {true, x};
    }
};
using poly_gcd_impl::poly_gcd;
using poly_gcd_impl::poly_extgcd;
using poly_gcd_impl::poly_inv_mod;

template <typename mint>
vector<mint> find_poly_roots(Polynomial<mint> f) {
    using poly = Polynomial<mint>;
    f.shrink();
    assert(!f.empty());
    const int p = mint::mod();
    assert(p % 2 == 1);
    poly g = poly_pow_mod<mint>(poly{0, 1}, p, f);
    if (g.size() <= 2u) g.resize(2);
    g[1] -= 1;
    f = poly_gcd<mint>(f, g);

    random_device seed_gen;
    unsigned seed = seed_gen();
    uniform_int_distribution<int> dist(0, p - 1);
    default_random_engine engine(seed);

    vector<mint> res;
    auto rec = [&] (this auto self, poly cur) -> void {
        if (cur.size() <= 1u) return;
        if (cur.size() == 2u) {
            res.emplace_back(-cur[0] / cur[1]);
            return;
        }
        poly h = poly_pow_mod<mint>(poly{mint::raw(dist(engine)), mint::raw(1)}, (p - 1) / 2, cur);
        if (h.empty()) {
            self(cur);
            return;
        }
        h[0] -= 1;
        poly f1 = poly_gcd<mint>(cur, h);
        poly f2 = cur / f1;
        self(f1); self(f2);
    };

    rec(f);
    return res;
}

