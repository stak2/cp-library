#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <istream>
#include <ostream>
#include <utility>
#include <vector>

using u32 = std::uint32_t;
using u64 = std::uint64_t;

namespace modint_impl {
// floor(2^64 / m), or one less for powers of two.
// For 0 <= z < 2^64 the estimated quotient is at most one too small.
struct barrett {
    u32 m;
    u64 im;
    constexpr barrett(u32 mod) : m(mod), im(~u64(0) / m) {}
    constexpr u32 encode(u32 x) const { return x; }
    constexpr u32 decode(u32 x) const { return x; }
    constexpr u32 mul(u32 x, u32 y) const {
        u64 z = u64(x) * y;
        u64 q = (__uint128_t(z) * im) >> 64;
        return u32(z - q * m);
    }
};

template<u32 M>
struct montgomery {
    static constexpr u32 m = M;
    static constexpr u32 neg_inv = [] {
        u32 x = 1;
        for (int i = 0; i < 5; ++i) x *= 2 - m * x;
        return -x;
    }();
    static constexpr u32 r2 = -u64(m) % m;

    // z < 4m^2 < 2^32 m, so the sum fits in 64 bits and REDC(z) < 2m.
    static constexpr u32 reduce(u64 z) {
        u32 q = u32(z) * neg_inv;
        return u32((z + u64(q) * m) >> 32);
    }
    static constexpr u32 mul(u32 x, u32 y) { return reduce(u64(x) * y); }
    static constexpr u32 encode(u32 x) { return mul(x, r2); }
    static constexpr u32 decode(u32 x) { return reduce(x); }
};

template<u32 M>
struct fixed_barrett {
    static constexpr bool is_dynamic = false;
    static constexpr barrett op{M};
};
template<u32 M>
struct fixed_montgomery {
    static constexpr bool is_dynamic = false;
    static constexpr montgomery<M> op{};
};
template<int Id>
struct runtime_barrett {
    static constexpr bool is_dynamic = true;
    static inline barrett op{998244353};
    static void set_mod(int m) {
        assert(1 <= m && m < (1 << 30));
        op = barrett(m);
    }
};
} // namespace detail

// 1 <= m < 2^30. Montgomery also requires odd m.
// After set_mod(), discard all values constructed under the old modulus.
template<class Policy>
class basic_modint : private Policy {
    using mint = basic_modint;
    using Policy::op;
    u32 x = 0; // [0, 2m), possibly in Montgomery form

    constexpr u32 normalized() const {
        return x >= op.m ? x - op.m : x;
    }

public:
    using Policy::is_dynamic;
    static constexpr int mod() { return int(op.m); }
    static void set_mod(int m) { Policy::set_mod(m); }
    constexpr basic_modint() = default;
    template<class T>
    constexpr basic_modint(T v) {
        auto r = v % static_cast<long long>(mod());
        if (r < 0) r += mod();
        x = op.encode(u32(r));
    }
    // Precondition: 0 <= v < mod(). v is in ordinary representation.
    static constexpr mint raw(int v) {
        mint a;
        a.x = op.encode(v);
        return a;
    }
    constexpr int val() const {
        u32 v = op.decode(x);
        return int(v >= op.m ? v - op.m : v);
    }
    constexpr mint& operator+=(mint b) {
        x += b.x;
        if (x >= 2 * op.m) x -= 2 * op.m;
        return *this;
    }
    constexpr mint& operator-=(mint b) {
        x -= b.x;
        if (x >= 2 * op.m) x += 2 * op.m;
        return *this;
    }
    constexpr mint& operator*=(mint b) { x = op.mul(x, b.x); return *this; }
    constexpr mint& operator/=(mint b) { return *this *= b.inv(); }
    constexpr mint operator+() const { return *this; }
    constexpr mint operator-() const { return mint{} - *this; }
    constexpr mint& operator++() { return *this += 1; }
    constexpr mint& operator--() { return *this -= 1; }
    constexpr mint operator++(int) { auto a = *this; ++*this; return a; }
    constexpr mint operator--(int) { auto a = *this; --*this; return a; }
    friend constexpr mint operator+(mint a, mint b) { return a += b; }
    friend constexpr mint operator-(mint a, mint b) { return a -= b; }
    friend constexpr mint operator*(mint a, mint b) { return a *= b; }
    friend constexpr mint operator/(mint a, mint b) { return a /= b; }
    friend constexpr bool operator==(mint a, mint b) {
        return a.normalized() == b.normalized();
    }
    friend std::ostream& operator<<(std::ostream& os, const mint& a) {
        return os << a.val();
    }
    friend std::istream& operator>>(std::istream& is, mint& a) {
        long long v;
        if (is >> v) a = v;
        return is;
    }
    constexpr mint pow(long long n) const {
        assert(n >= 0);
        mint a = *this, r = 1;
        for (; n; n >>= 1, a *= a)
            if (n & 1) r *= a;
        return r;
    }
    constexpr mint inv() const {
        long long a = val(), b = mod(), x0 = 1, x1 = 0;
        while (b) {
            long long q = a / b;
            a = std::exchange(b, a - q * b);
            x0 = std::exchange(x1, x0 - q * x1);
        }
        assert(a == 1);
        return x0;
    }
};

template<int M> using static_modint = basic_modint<modint_impl::fixed_barrett<M>>;
template<int M> using montgomery_modint = basic_modint<modint_impl::fixed_montgomery<M>>;
template<int Id = -1> using dynamic_modint = basic_modint<modint_impl::runtime_barrett<Id>>;
using modint = dynamic_modint<>;
using modint998244353 = static_modint<998244353>;
using modint1000000007 = static_modint<1000000007>;


namespace ntt_impl {
template<class Mint>
struct ntt_info {
    int m = Mint::mod();
    std::array<Mint, 30> root{}, iroot{}, rate2{}, irate2{}, rate3{}, irate3{};

    constexpr ntt_info() {
        // Small, naive convolutions can instantiate this even for composite m.
        if (m <= 2 || m % 2 == 0) return;
        for (int d = 3; d * d <= m; d += 2)
            if (m % d == 0) return;
        int h = std::countr_zero(unsigned(m - 1));
        // For a prime m, a quadratic nonresidue generates the full 2-part.
        Mint g = 2;
        while (g.pow((m - 1) / 2) != -1) {
            ++g;
            assert(g != 0);
        }
        root[h] = g.pow((m - 1) >> h);
        iroot[h] = root[h].inv();
        for (int i = h; i > 0; --i) {
            root[i - 1] = root[i] * root[i];
            iroot[i - 1] = iroot[i] * iroot[i];
        }
        auto init = [&](int k, auto& rate, auto& irate) {
            Mint p = 1, q = 1;
            for (int i = k; i <= h; ++i) {
                rate[i - k] = root[i] * p;
                irate[i - k] = iroot[i] * q;
                p *= iroot[i];
                q *= root[i];
            }
        };
        init(2, rate2, irate2);
        init(3, rate3, irate3);
    }
};

template<class Mint>
constexpr const ntt_info<Mint>& get_info() {
    if constexpr (Mint::is_dynamic) {
        static thread_local ntt_info<Mint> info;
        if (info.m != Mint::mod()) info = ntt_info<Mint>{};
        return info;
    } else {
        static constexpr ntt_info<Mint> info{};
        return info;
    }
}

// ACL-style butterflies. The inverse traverses the same stages backwards.
template<bool Inverse, class Mint>
[[gnu::optimize("O3")]]
void transform(std::vector<Mint>& a) {
    int n = int(a.size());
    if (n <= 1) return;
    assert(std::has_single_bit(unsigned(n)) && (Mint::mod() - 1) % n == 0 && Mint::mod() > 2);
    const auto& info = get_info<Mint>();
    assert(info.root[0] == 1);
    int h = std::countr_zero(unsigned(n));
    int len = Inverse ? h : 0;
    while (Inverse ? len > 0 : len < h) {
        int step = Inverse ? 2 - (len & 1) : std::min(2, h - len);
        if constexpr (Inverse) len -= step;
        int blocks = 1 << len, p = n >> (len + step);
        Mint w = 1;
        if (step == 1) {
            for (int s = 0; s < blocks; ++s) {
                auto b = a.data() + 2 * p * s;
                for (int i = 0; i < p; ++i) {
                    Mint x = b[i], y = b[i + p];
                    if constexpr (!Inverse) y *= w;
                    b[i] = x + y;
                    b[i + p] = Inverse ? (x - y) * w : x - y;
                }
                if (s + 1 < blocks)
                    w *= (Inverse ? info.irate2 : info.rate2)[std::countr_one(unsigned(s))];
            }
        } else {
            Mint imag = Inverse ? info.iroot[2] : info.root[2];
            for (int s = 0; s < blocks; ++s) {
                auto b = a.data() + 4 * p * s;
                Mint w2 = w * w, w3 = w2 * w;
                for (int i = 0; i < p; ++i) {
                    Mint x = b[i], y = b[i+p], z = b[i+2*p], t = b[i+3*p];
                    if constexpr (Inverse) {
                        Mint u = x + y, v = x - y, r = z + t, d = (z - t) * imag;
                        b[i] = u + r;
                        b[i+p] = (v + d) * w;
                        b[i+2*p] = (u - r) * w2;
                        b[i+3*p] = (v - d) * w3;
                    } else {
                        y *= w;
                        z *= w2;
                        t *= w3;
                        Mint u = x + z, v = x - z, r = y + t, d = (y - t) * imag;
                        b[i] = u + r;
                        b[i+p] = u - r;
                        b[i+2*p] = v + d;
                        b[i+3*p] = v - d;
                    }
                }
                if (s + 1 < blocks)
                    w *= (Inverse ? info.irate3 : info.rate3)[std::countr_one(unsigned(s))];
            }
        }
        if constexpr (!Inverse) len += step;
    }
}

// Prime modulus, power-of-two length dividing mod()-1. Bit-reversed output.
template<class Mint>
[[gnu::optimize("O3")]]
void ntt(std::vector<Mint>& a) { ntt_impl::transform<false>(a); }

template<class Mint>
[[gnu::optimize("O3")]]
void intt(std::vector<Mint>& a) {
    if (a.empty()) return;
    ntt_impl::transform<true>(a);
    Mint scale = Mint(a.size()).inv();
    for (auto& x : a) x *= scale;
}
} // namespace ntt_impl

template<class P>
[[gnu::optimize("O3")]]
auto convolution(std::vector<basic_modint<P>> a, std::vector<basic_modint<P>> b) {
    using Mint = basic_modint<P>;
    if (a.empty() || b.empty()) return std::vector<Mint>{};
    int n = int(a.size()), m = int(b.size()), size = n + m - 1;
    if (std::min(n, m) <= 60) {
        std::vector<Mint> c(size);
        if (n < m) a.swap(b);
        for (int j = 0; j < int(b.size()); ++j)
            for (int i = 0; i < int(a.size()); ++i) c[i+j] += a[i] * b[j];
        return c;
    }
    auto z = std::bit_ceil(unsigned(size));
    assert(Mint::mod() > 2 && (Mint::mod() - 1) % z == 0);
    a.resize(z);
    b.resize(z);
    ntt_impl::transform<false>(a);
    ntt_impl::transform<false>(b);
    for (unsigned i = 0; i < z; ++i) a[i] *= b[i];
    ntt_impl::transform<true>(a);
    a.resize(size);
    Mint scale = Mint(z).inv();
    for (auto& x : a) x *= scale;
    return a;
}

namespace ntt_impl {
template<class Mint, class T>
std::vector<T> convolution_integral(const std::vector<T>& a, const std::vector<T>& b) {
    if (a.empty() || b.empty()) return {};
    using V = std::vector<Mint>;
    auto c = convolution(V(a.begin(), a.end()), V(b.begin(), b.end()));
    std::vector<T> out(c.size());
    for (std::size_t i = 0; i < c.size(); ++i) out[i] = c[i].val();
    return out;
}
} // namespace ntt_impl

template<int M = 998244353, class T>
std::vector<T> convolution(const std::vector<T>& a, const std::vector<T>& b) {
    return ntt_impl::convolution_integral<static_modint<M>>(a, b);
}

// Output length <= 2^24. Every exact coefficient must fit in long long.
inline std::vector<long long> convolution_ll(const std::vector<long long>& a,
                                             const std::vector<long long>& b) {
    if (a.empty() || b.empty()) return {};
    assert(a.size() + b.size() - 1 <= (1u << 24));
    constexpr int p = 754974721, q = 167772161, r = 469762049;
    constexpr u64 qr = u64(q) * r, pr = u64(p) * r, pq = u64(p) * q;
    constexpr u64 ip = montgomery_modint<p>(qr).inv().val();
    constexpr u64 iq = montgomery_modint<q>(pr).inv().val();
    constexpr u64 ir = montgomery_modint<r>(pq).inv().val();
    constexpr u64 mod = pq * r; // low 64 bits, deliberately wrapping
    static constexpr u64 offset[] = {0, 0, mod, 2 * mod, 3 * mod};

    auto x = ntt_impl::convolution_integral<montgomery_modint<p>>(a, b);
    auto y = ntt_impl::convolution_integral<montgomery_modint<q>>(a, b);
    auto z = ntt_impl::convolution_integral<montgomery_modint<r>>(a, b);
    for (std::size_t i = 0; i < x.size(); ++i) {
        // The full CRT sum is the signed answer plus k*p*q*r (0 <= k <= 3).
        u64 t = x[i] * ip % p * qr + y[i] * iq % q * pr + z[i] * ir % r * pq;
        // For these primes, the discrepancy mod p, then mod 5, is 0,2,3,4.
        long long v = static_cast<long long>(t) % p;
        if (v < 0) v += p;
        long long diff = x[i] - v;
        if (diff < 0) diff += p;
        x[i] = static_cast<long long>(t - offset[diff % 5]);
    }
    return x;
}

template <typename mint>
struct Polynomial : std::vector<mint> {
    using std::vector<mint>::vector;
    using poly = Polynomial<mint>;

    void shrink() {
        while(!this->empty() and this->back() == mint(0)) this->pop_back();
    }

    poly rev() const {
        poly res(*this);
        std::reverse(res.begin(), res.end());
        return res;
    }

    poly pre(int sz) const {
        poly res(this->begin(), this->begin() + std::min(this->size(), (std::size_t)sz));
        if (res.size() < (std::size_t)sz) res.resize(sz);
        return res;
    }

    poly &operator>>=(int sz) {
        if (this->size() <= (std::size_t)sz) {
            this->clear();
            return *this;
        }
        this->erase(this->begin(), this->begin() + (std::size_t)sz);
        return *this;
    }

    poly &operator<<=(int sz) {
        this->insert(this->begin(), sz, mint::raw(0));
        return *this;
    }

    poly &operator+=(const mint &s) {
        if (this->empty()) this->resize(1);
        (*this)[0] += s;
        return *this;
    }

    poly &operator+=(const poly &p) {
        if (this->size() < p.size()) this->resize(p.size());
        for (std::size_t i = 0; i < p.size(); i++) (*this)[i] += p[i];
        return *this;
    }

    poly &operator-=(const mint &s) {
        if (this->empty()) this->resize(1);
        (*this)[0] -= s;
        return *this;
    }

    poly &operator-=(const poly &p) {
        if (this->size() < p.size()) this->resize(p.size());
        for (std::size_t i = 0; i < p.size(); i++) (*this)[i] -= p[i];
        return *this;
    }

    poly &operator*=(const mint &s) {
        for (std::size_t i = 0; i < this->size(); i++) (*this)[i] *= s;
        return *this;
    }

    poly &operator*=(const poly &p) {
        if (this->empty() or p.empty()) {
            this->clear();
            return *this;
        }
        std::vector<mint> prod = convolution(*this, p);
        this->swap(prod);
        return *this;
    }

    poly &operator/=(const mint &s) {
        mint s_inv = s.inv();
        for (std::size_t i = 0; i < this->size(); i++) (*this)[i] *= s_inv;
        return *this;
    }

    poly &operator/=(const poly &p) {
        poly d(p);
        d.shrink();
        assert(!d.empty());
        shrink();
        if (this->size() < d.size()) {
            this->clear();
            return *this;
        }
        std::size_t q_sz = this->size() - d.size() + 1;
        return *this = (this->rev().pre(q_sz) * d.rev().inv(q_sz)).pre(q_sz).rev();
    }

    poly &operator%=(const poly &p) {
        poly d(p);
        d.shrink();
        assert(!d.empty());
        *this -= (*this / d) * d;
        shrink();
        assert(this->size() < p.size());
        assert(this->size() < d.size());
        return *this;
    }

    poly operator+(const mint &s) const { return poly(*this) += s; }
    poly operator+(const poly &p) const { return poly(*this) += p; }
    poly operator-(const mint &s) const { return poly(*this) -= s; }
    poly operator-(const poly &p) const { return poly(*this) -= p; }
    poly operator*(const mint &s) const { return poly(*this) *= s; }
    poly operator*(const poly &p) const { return poly(*this) *= p; }
    poly operator/(const mint &s) const { return poly(*this) /= s; }
    poly operator/(const poly &p) const { return poly(*this) /= p; }
    poly operator%(const poly &p) const { return poly(*this) %= p; }
    poly operator>>(int s) const { return poly(*this) >>= s; }
    poly operator<<(int s) const { return poly(*this) <<= s; }
    poly operator-() const {
        poly res(this->size());
        for (std::size_t i = 0; i < this->size(); i++) res[i] = -(*this)[i];
        return res;
    }

    poly dot(const poly &p) const {
        poly res(std::min(this->size(), p.size()));
        for (std::size_t i = 0; i < res.size(); i++) res[i] = (*this)[i] * p[i];
        return res;
    }

    mint eval(mint x) const {
        mint res = 0, pw = 1;
        for (auto &c : *this) res += c * pw, pw *= x;
        return res;
    }

    void ntt() {
        ntt_impl::ntt(*this);
    }

    void intt() {
        ntt_impl::intt(*this);
    }

    poly inv(int deg = -1) const {
        assert(!this->empty() and (*this)[0] != 0);
        if (deg == -1) deg = (int)this->size();
        assert (deg >= 0);
        if (deg == 0) return {};
        poly res(deg);
        res[0] = (*this)[0].inv();
        const int start = std::min(32, deg);
        for (int i = 1; i < start; ++i) {
            mint sum = 0;
            for (int j = 1; j <= i && j < (int)this->size(); ++j)
                sum += (*this)[j] * res[i-j];
            res[i] = -sum * res[0];
        }
        for (int d = start; d < deg; d <<= 1) {
            poly f(2 * d), g(2 * d);
            for (int j = 0; j < std::min((int)this->size(), 2 * d); j++) f[j] = (*this)[j];
            for (int j = 0; j < d; j++) g[j] = res[j];
            f.ntt();
            g.ntt();
            for (int j = 0; j < 2 * d; j++) f[j] *= g[j];
            f.intt();
            for (int j = 0; j < d; j++) f[j] = 0;
            f.ntt();
            for (int j = 0; j < 2 * d; j++) f[j] *= g[j];
            f.intt();
            for (int j = d; j < std::min(2 * d, deg); j++) res[j] = -f[j];
        }
        return res;
    }

    poly differentiate() const {
        const std::size_t n = this->size();
        poly res(n == 0 ? 0 : n - 1);
        mint coef = 1;
        for (std::size_t i = 1; i < n; i++) {
            res[i - 1] = (*this)[i] * coef;
            coef += 1;
        }
        return res;
    }

    poly integrate() const {
        const std::size_t n = this->size();
        poly res(n + 1);
        res[0] = mint::raw(0);
        if (n > 0) res[1] = mint(1);
        int mod = mint::mod();
        for (std::size_t i = 2; i <= n; i++) res[i] = (-res[mod % i]) * (mod / i);
        for (std::size_t i = 0; i < n; i++) res[i + 1] *= (*this)[i];
        return res;
    }

    poly log(int deg = -1) const {
        assert(!this->empty() and (*this)[0] == 1);
        if (deg == -1) deg = (int)this->size();
        assert (deg >= 0);
        if (deg == 0) return {};
        return (this->differentiate() * this->inv(deg)).pre(deg - 1).integrate();
    }

    poly exp(int deg = -1) const {
        assert(this->empty() or (*this)[0] == mint(0));
        if (deg == -1) deg = (int)this->size();
        assert (deg >= 0);
        if (deg == 0) return {};

        constexpr int cutoff = 32;
        int start = std::min(deg, cutoff);
        int mod = mint::mod();
        assert(deg <= mod);
        std::vector<mint> inv{0, 1};
        inv.reserve(deg);
        for (int i = 2; i < start; ++i)
            inv.emplace_back(-inv[mod % i] * (mod / i));

        // b' = f' b. Skip absent coefficients of f.
        poly b(start), df(std::min(start, (int)this->size()));
        b[0] = 1;
        for (int i = 1; i < (int)df.size(); ++i) df[i] = (*this)[i] * i;
        for (int i = 1; i < start; ++i) {
            mint sum = 0;
            for (int j = 1; j <= i && j < (int)df.size(); ++j)
                sum += df[j] * b[i-j];
            b[i] = sum * inv[i];
        }
        if (deg == start) return b;

        // At entry to each doubling, c = 1/b mod x^(d/2).
        poly c = b.inv(start / 2), z1, z2 = c.pre(start);
        z2.ntt();
        for (int d = start; d < deg; d <<= 1) {
            poly y = b;
            y.resize(2 * d);
            y.ntt();
            z1 = std::move(z2);
            poly z(d);
            for (int i = 0; i < d; i++) z[i] = y[i] * z1[i];
            z.intt();
            std::fill(z.begin(), z.begin() + z.size() / 2, mint::raw(0));
            z.ntt();
            for (int i = 0; i < d; i++) z[i] *= -z1[i];
            z.intt();
            c.insert(c.end(), z.begin() + d / 2, z.end());
            z2 = c;
            z2.resize(2 * d);
            z2.ntt();
            poly x(this->begin(), this->begin() + std::min<int>(this->size(), d));
            x.resize(d);
            {
                x.erase(x.begin());
                mint coef = 1;
                for (int i = 0; i < d-1; i++) x[i] *= coef, coef += 1;
            }
            x.emplace_back(mint::raw(0));
            x.ntt();
            for (int i = 0; i < d; i++) x[i] *= y[i];
            x.intt();
            x -= b.differentiate();
            x.resize(2 * d);
            for (int i = 0; i < d - 1; i++) x[d + i] = x[i], x[i] = mint::raw(0);
            x.ntt();
            for (int i = 0; i < 2 * d; i++) x[i] *= z2[i];
            x.intt();
            x.pop_back();
            {
                int sz;
                while((sz = (int)inv.size()) <= (int)x.size()) {
                    inv.emplace_back((-inv[mod % sz]) * (mod / sz));
                }
                x.insert(x.begin(), mint::raw(0));
                for (std::size_t i = 1; i < x.size(); i++) x[i] *= inv[i];
            }
            for (int i = d; i < std::min((int)this->size(), 2 * d); i++) x[i] += (*this)[i];
            std::fill(x.begin(), x.begin() + d, mint::raw(0));
            x.ntt();
            for (int i = 0; i < 2 * d; i++) x[i] *= y[i];
            x.intt();
            b.insert(b.end(), x.begin() + d, x.end());
        }
        b.resize(deg);
        return b;
    }

    poly pow(long long k, int deg = -1) const {
        const int n = (int)this->size();
        if (deg == -1) deg = n;
        assert(deg >= 0 and k >= 0);
        if (k == 0) {
            poly res(deg);
            if (deg > 0) res[0] = 1;
            return res;
        }
        int l = 0;
        while (l < n and (*this)[l] == 0){
            l++;
            if (l >= 1 + (deg - 1) / k) return poly(deg, mint::raw(0));
        }
        if (l == n) return poly(deg, mint::raw(0));
        const int shift = k * l;
        mint rev = (*this)[l].inv();
        poly res = (((*this * rev) >> l).log(deg - shift) * k).exp(deg - shift);
        res *= (*this)[l].pow(k);
        res = (res << shift).pre(deg);
        if ((int)res.size() < deg) res.resize(deg, mint::raw(0));
        return res;
    }
};

using mint = modint998244353;
using poly = Polynomial<mint>;
