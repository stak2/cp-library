#pragma once
#include <bit>
#include <cassert>
#include <cstdint>
#include <utility>
#include <vector>

namespace binom_detail {
using i64 = long long;
inline i64 mul(i64 x, i64 y, i64 m) {
    return static_cast<i64>(static_cast<__int128>(x) * y % m);
}
inline i64 inverse(i64 x, i64 m) {
    i64 a = m, b = x, u = 0, v = 1;
    while (b) {
        i64 q = a / b;
        a -= q * b;
        u -= q * v;
        std::swap(a, b);
        std::swap(u, v);
    }
    assert(a == 1);
    return u < 0 ? u + m : u;
}
}

// 1 <= M <= INT_MAX. O(M) storage, no upper bound table for n.
class ArbitraryModBinomialSmallMod {
    using i64 = long long;
    struct PrimePower {
        int p, q, a, crt;
        std::vector<int> g, ig, power;

        PrimePower(int m, int prime, int modulus, int exponent)
            : p(prime), q(modulus), a(exponent),
              crt(int((m / q) * binom_detail::inverse((m / q) % q, q))),
              g(q, 1), ig(q, 1), power(a, 1) {
            for (int i = 1; i < a; ++i) power[i] = power[i - 1] * p;
            // g[q-1] is the product of one complete block, hence self-inverse.
            for (int i = 1; i < q; ++i)
                g[i] = i % p ? int(i64(g[i - 1]) * i % q) : g[i - 1];
            ig.back() = g.back();
            for (int i = q - 1; i > 0; --i)
                ig[i - 1] = i % p ? int(i64(ig[i]) * i % q) : ig[i];
        }

        int choose(i64 n, i64 k) const {
            i64 r = n - k, unit = 1;
            int e = 0, level = 0;
            bool odd = false;
            while (n) {
                unit = unit * g[n % q] % q;
                unit = unit * ig[k % q] % q;
                unit = unit * ig[r % q] % q;
                n /= p;
                k /= p;
                r /= p;
                // Each carry contributes to v_p. From level a onward
                // it also contributes one complete block to the quotient.
                int carry = int(n - k - r);
                e += carry;
                if (e >= a) return 0;
                if (++level >= a && carry) odd = !odd;
            }
            if (odd) unit = unit * g.back() % q;
            return int(unit * power[e] % q);
        }
    };
    int m;
    std::vector<PrimePower> parts;

public:
    explicit ArbitraryModBinomialSmallMod(int mod) : m(mod) {
        assert(m > 0);
        int x = m;
        for (int p = 2; p <= x / p; ++p) {
            if (x % p) continue;
            int q = 1, a = 0;
            do {
                x /= p;
                q *= p;
                ++a;
            } while (x % p == 0);
            parts.emplace_back(m, p, q, a);
        }
        if (x > 1) parts.emplace_back(m, x, x, 1);
    }

    int binom(i64 n, i64 k) const {
        if (k < 0 || k > n || m == 1) return 0;
        i64 ans = 0;
        for (const auto& part : parts)
            ans = (ans + i64(part.crt) * part.choose(n, k)) % m;
        return int(ans);
    }
};

// 1 <= M <= LLONG_MAX, 0 <= n <= N < INT_MAX. O(N) storage.
class ArbitraryModBinomialSmallN {
    using i64 = long long;
    struct Factor {
        int p;
        std::vector<int> power{1};

        Factor(int prime, int limit) : p(prime) {
            while (power.back() <= limit / p)
                power.emplace_back(power.back() * p);
        }

        int exponent(int n, int k) const {
            int r = n - k;
            if (p == 2)
                return std::popcount(unsigned(k)) + std::popcount(unsigned(r))
                     - std::popcount(unsigned(n));
            int e = 0;
            while (n >= p) {
                n /= p;
                k /= p;
                r /= p;
                e += n - k - r;
            }
            return e;
        }
    };
    i64 m;
    std::vector<i64> fac, ifac;
    std::vector<Factor> factors;

public:
    ArbitraryModBinomialSmallN(i64 mod, int N) : m(mod) {
        assert(m > 0 && N >= 0 && N < 2147483647);
        fac.resize(N + 1);
        ifac.resize(N + 1);
        if (m == 1) return;
        std::vector<int> spf(N + 1), primes, unit(N + 1, 1);
        std::vector<bool> bad(N + 1);
        fac[0] = 1;
        for (int i = 1; i <= N; ++i) {
            if (i > 1) {
                if (!spf[i]) {
                    spf[i] = i;
                    primes.emplace_back(i);
                    if (m % i == 0) {
                        bad[i] = true;
                        factors.emplace_back(i, N);
                    }
                }
                int p = spf[i];
                unit[i] = unit[i / p] * (bad[p] ? 1 : p);
                for (int s : primes) {
                    if (s > p || i64(i) * s > N) break;
                    spf[i * s] = s;
                }
            }
            fac[i] = binom_detail::mul(fac[i - 1], unit[i], m);
        }
        ifac[N] = binom_detail::inverse(fac[N], m);
        for (int i = N; i > 0; --i)
            ifac[i - 1] = binom_detail::mul(ifac[i], unit[i], m);
    }

    i64 binom(int n, int k) const {
        if (k < 0 || k > n || m == 1) return 0;
        assert(unsigned(n) < fac.size());
        i64 ans = binom_detail::mul(fac[n], ifac[k], m);
        ans = binom_detail::mul(ans, ifac[n - k], m);
        for (const auto& f : factors) {
            if (f.p > n) break;
            int e = f.exponent(n, k);
            if (e) ans = binom_detail::mul(ans, f.power[e], m);
        }
        return ans;
    }
};

