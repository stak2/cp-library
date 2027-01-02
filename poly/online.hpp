#pragma once
#include "polynomial.hpp"
using namespace std;

template <class mint>
struct OnlineConvolution {
    using poly = Polynomial<mint>;
    poly f, g, h, p0, p1;
    vector<poly> fm, gm;
    int n;

    OnlineConvolution(): n(0) {}

    mint query(int i, mint fi, mint gi){
        assert(i == n);
        f.emplace_back(fi);
        g.emplace_back(gi);
        int z = countr_zero(static_cast<uint32_t>(n + 2)), w = 1 << z, s;
        if (n + 2 == w) {
            p0 = f; p0.resize(2 * w);
            p0.ntt();
            fm.emplace_back(p0.begin(), p0.begin() + w);
            p1 = g; p1.resize(2 * w);
            p1.ntt();
            gm.emplace_back(p1.begin(), p1.begin() + w);
            for (int j = 0; j < 2 * w; j++) p0[j] *= p1[j];
            s = w - 2;
            h.resize(2 * s + 2);
        }
        else {
            p0.assign(f.end() - w, f.end()); p0.resize(2 * w);
            p0.ntt();
            for (int j = 0; j < 2 * w; j++) p0[j] *= gm[z][j];
            p1.assign(g.end() - w, g.end()); p1.resize(2 * w);
            p1.ntt();
            for (int j = 0; j < 2 * w; j++) p0[j] += p1[j] * fm[z][j];
            s = w - 1;
        }
        p0.intt();
        for (int j = 0; j <= s; j++) h[n + j] += p0[s + j];
        return h[n++];
    }
};

template <typename mint>
struct OnlineExp {
    vector<mint> f;
    OnlineConvolution<mint> c;
    mint query(int i, mint fi) {
        assert(i == SZ(f));
        if(i == 0) {
            assert(fi == mint(0));
            f.emplace_back(mint(1));
            return mint(1);
        }
        mint x = c.query(i - 1, f[i - 1], fi * i) / i;
        f.emplace_back(x);
        return x;
    }
};

// f/g
template <typename mint>
struct OnlineDiv {
    vector<mint> f, g, h;
    OnlineConvolution<mint> c;
    mint query(int i, mint fi, mint gi) {
        assert(i == SZ(f));
        f.emplace_back(fi);
        g.emplace_back(gi);
        if(i == 0) {
            assert(gi == mint(1));
            h.emplace_back(fi);
            return h[0];
        }
        mint x = c.query(i - 1, f[i - 1], g[i]);
        h.emplace_back(f[i] - x);
        return h[i];
    }
};

// f^{-1}
template <typename mint>
struct OnlineInv {
    OnlineDiv<mint> c;
    mint query(int i, mint fi) {
        mint gi = (i == 0 ? 1 : 0);
        return c.query(i, gi, fi);
    }
};

template <typename mint>
struct OnlineLog {
    vector<mint> f;
    OnlineDiv<mint> c;
    mint query(int i, mint fi) {
        f.emplace_back(fi);
        if (i == 0) {
            assert(fi == mint(1));
            return mint(0);
        }
        return c.query(i - 1, fi * i, f[i - 1]) / i;
    }
};

template <typename mint>
struct OnlinePow {
    vector<mint> f, g, h;
    const mint k;
    OnlineDiv<mint> cd;
    OnlineConvolution<mint> cc;
    OnlinePow(mint k_): k(k_) {}

    mint query(int i, mint fi) {
        assert(i == (int)f.size());
        f.emplace_back(fi);
        if (i == 0) {
            assert(fi == mint(1));
            h.emplace_back(fi);
            return h[0];
        }
        g.emplace_back(cd.query(i - 1, f[i] * i, f[i - 1]));
        h.emplace_back(cc.query(i - 1, g[i - 1], h[i - 1]) * k / i);
        return h[i];
    }
};
