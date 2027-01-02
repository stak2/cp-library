#pragma once
#include <stdexcept>
#include <random>
#include <algorithm>

namespace prime64 {
using u64 = uint64_t;

namespace pollard_rho_impl {
using u128 = unsigned __int128;
inline constexpr u64 small[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};

struct Montgomery {
    u64 n, inverse, one, r2;
    explicit Montgomery(u64 modulus) : n(modulus), inverse(modulus) {
        for (int i = 0; i < 5; ++i) inverse *= 2 - n * inverse;
        one = (-n) % n; // 2^64 mod n
        r2 = u128(one) * one % n;
    }
    u64 mul(u64 a, u64 b) const {
        const u128 t = u128(a) * b;
        const u64 q = u64(t) * inverse;
        // t and q*n have equal low halves. Subtract the high halves
        // directly so that reduction also works for n >= 2^63.
        const u64 hi = t >> 64, correction = (u128(q) * n) >> 64;
        return hi - correction + (hi < correction ? n : 0);
    }
    u64 normalize(u64 a) const { return a; }
    u64 add(u64 a, u64 b) const {
        return a >= n - b ? a - (n - b) : a + b;
    }
};

inline constexpr u64 lazy_limit = u64{1} << 62;

// For odd n < 2^62, products of two residues below 2*n are below n*2^64.
// The addition in REDC thus fits in 128 bits; the result is below 2*n.
struct LazyMontgomery : Montgomery {
    using Montgomery::Montgomery;
    u64 mul(u64 a, u64 b) const {
        const u128 t = u128(a) * b;
        return (t + u128(u64(t) * (-inverse)) * n) >> 64;
    }
    u64 normalize(u64 a) const { return a >= n ? a - n : a; }
    u64 add(u64 a, u64 b) const {
        const u64 sum = a + b;
        return sum >= 2*n ? sum - 2*n : sum;
    }
};

// Precondition: n is odd and greater than 1.
template<class Mod>
inline bool miller_rabin(const Mod& m) {
    const int s = __builtin_ctzll(m.n - 1);
    const u64 d = (m.n - 1) >> s;
    const u64 minus_one = m.n - m.one;
    auto passes = [&](u64 base) {
        // base*r2 < n*2^64 even when base >= n.
        const u64 a = m.normalize(m.mul(base, m.r2));
        if (!a) return true;
        u64 x = a;
        for (int bit = 62 - __builtin_clzll(d); bit >= 0; --bit) {
            x = m.mul(x, x);
            if ((d >> bit) & 1) x = m.mul(x, a);
        }
        x = m.normalize(x);
        if (x == m.one || x == minus_one) return true;
        for (int i = 1; i < s; ++i) {
            x = m.mul(x, x);
            if (m.normalize(x) == minus_one) return true;
        }
        return false;
    };
    if (m.n < 4759123141ULL) return passes(2) && passes(7) && passes(61);
    if (m.n < 1122004669633ULL)
        return passes(2) && passes(13) && passes(23) && passes(1662803);
    constexpr u64 bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (u64 base : bases) if (!passes(base)) return false;
    return true;
}

inline u64 distance(u64 a, u64 b) { return a > b ? a - b : b - a; }

template<class Mod>
inline u64 rho(const Mod& m) {
    thread_local std::mt19937_64 rng(std::random_device{}());
    for (;;) {
        // Random residues can be used directly in Montgomery form.
        const u64 c = 1 + rng() % (m.n - 1);
        u64 y = rng() % m.n;
        auto step = [&](u64 x) { return m.add(m.mul(x, x), c); };
        bool restart = false;
        for (unsigned span = 1; span <= (1u << 19) && !restart; span *= 2) {
            const u64 x = y;
            for (unsigned i = 0; i < span; ++i) y = step(y);
            for (unsigned k = 0; k < span; k += 128) {
                u64 saved = y, product = m.one;
                const unsigned count = std::min(128u, span - k);
                for (unsigned i = 0; i < count; ++i) {
                    y = step(y);
                    product = m.mul(product, distance(x, y));
                }
                // The Montgomery scale is coprime to n.
                u64 g = std::gcd(product, m.n);
                if (g == 1) continue;
                if (g < m.n) return g;
                for (unsigned i = 0; i < count; ++i) {
                    saved = step(saved);
                    g = std::gcd(distance(x, saved), m.n);
                    if (g > 1 && g < m.n) return g;
                }
                restart = true;
                break;
            }
        }
    }
}

template<bool lazy_only>
inline void split(u64 n, std::vector<u64>& factors) {
    if (n == 1) return;
    auto visit = [&](const auto& m) {
        if (miller_rabin(m)) {
            factors.push_back(n);
            return;
        }
        const u64 divisor = rho(m);
        split<lazy_only>(divisor, factors);
        split<lazy_only>(n / divisor, factors);
    };
    if constexpr (lazy_only) visit(LazyMontgomery(n));
    else if (n < lazy_limit) visit(LazyMontgomery(n));
    else visit(Montgomery(n));
}

template<bool lazy_only>
inline bool test_prime(u64 n) {
    if (n < 2) return false;
    for (u64 p : small)
        if (n % p == 0) return n == p;
    if constexpr (lazy_only) return miller_rabin(LazyMontgomery(n));
    return n < lazy_limit ? miller_rabin(LazyMontgomery(n)) : miller_rabin(Montgomery(n));
}

template<bool lazy_only>
inline std::vector<u64> factor_list(u64 n) {
    if (!n) throw std::invalid_argument("factorize(0) is undefined");
    std::vector<u64> factors;
    for (u64 p : small) {
        while (n % p == 0) {
            factors.push_back(p);
            n /= p;
        }
    }
    split<lazy_only>(n, factors);
    std::sort(factors.begin(), factors.end());
    return factors;
}

inline std::vector<std::pair<u64, int>> count_factors(const std::vector<u64>& factors) {
    std::vector<std::pair<u64, int>> counts;
    for (u64 prime : factors) {
        if (counts.empty() || counts.back().first != prime)
            counts.emplace_back(prime, 1);
        else
            ++counts.back().second;
    }
    return counts;
}
} // namespace pollard_rho_impl

inline bool is_prime(u64 n) { return pollard_rho_impl::test_prime<false>(n); }
inline std::vector<u64> factorize_list(u64 n) { return pollard_rho_impl::factor_list<false>(n); }
inline std::vector<std::pair<u64, int>> factorize(u64 n) {
    return pollard_rho_impl::count_factors(factorize_list(n));
}

// counts must be a prime factorization as returned by factorize_counts.
inline std::vector<u64> divisors(const std::vector<std::pair<u64, int>>& counts) {
    std::size_t total = 1;
    for (const auto& factor : counts) total *= factor.second + 1;
    std::vector<u64> result;
    result.reserve(total);
    result.push_back(1);
    for (const auto& [prime, exponent] : counts) {
        const auto block = result.size();
        // Each new block multiplies the preceding block by prime.
        for (int e = 0; e < exponent; ++e) {
            const auto start = result.size() - block;
            for (std::size_t i = 0; i < block; ++i)
                result.push_back(result[start + i] * prime);
        }
    }
    std::sort(result.begin(), result.end());
    return result;
}

inline std::vector<u64> divisors(u64 n) {
    return divisors(factorize(n));
}
} // namespace prime64
using namespace prime64;
