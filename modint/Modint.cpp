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

