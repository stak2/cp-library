#pragma once
#include <vector>
#include <optional>
#include <cassert>
#include <numeric>
#include <tuple>
using namespace std;

template <class T = long long>
struct SternBrocotTree {
    using Frac = pair<T, T>;
    using Path = vector<pair<char, T>>;

    // 分子・分母ごとの加算 x + k * y
    static Frac add(Frac x, Frac y, T k = 1) {
        return {
            x.first  + k * y.first,
            x.second + k * y.second
        };
    }

    // 根から x までの連長圧縮されたパス
    static Path encode_path(Frac x) {
        auto [a, b] = x;
        assert(a > 0 && b > 0 && gcd(a, b) == 1);

        Path path;
        while (a != b) {
            if (a > b) {
                T k = (a - 1) / b;
                path.emplace_back('R', k);
                a -= k * b;
            } else {
                T k = (b - 1) / a;
                path.emplace_back('L', k);
                b -= k * a;
            }
        }
        return path;
    }

    // パスに対応する部分木の開区間
    static pair<Frac, Frac> path_range(const Path& path) {
        Frac l{0, 1}, r{1, 0};
        for (auto [c, k] : path) {
            if (c == 'L') r = add(r, l, k);
            else          l = add(l, r, k);
        }
        return {l, r};
    }

    // パスから有理数を復元
    static Frac decode_path(const Path& path) {
        auto [l, r] = path_range(path);
        return add(l, r);
    }

    // x を根とする部分木の開区間
    static pair<Frac, Frac> range(Frac x) {
        return path_range(encode_path(x));
    }

    // 根からの深さ
    static T depth(Frac x) {
        T d = 0;
        for (auto [c, k] : encode_path(x)) {
            d += k;
        }
        return d;
    }

    // 最近共通祖先
    static Frac lca(Frac x, Frac y) {
        Path p = encode_path(x);
        Path q = encode_path(y);
        Path s;

        for (size_t i = 0; i < min(p.size(), q.size()); ++i) {
            if (p[i].first != q[i].first) break;

            s.emplace_back(
                p[i].first,
                min(p[i].second, q[i].second)
            );

            if (p[i].second != q[i].second) break;
        }
        return decode_path(s);
    }

    // 深さ k の祖先（根の深さは 0）
    static optional<Frac> ancestor(Frac x, T k) {
        if (k < 0) return nullopt;

        Path s;
        for (auto [c, n] : encode_path(x)) {
            if (k == 0) break;

            T t = min(k, n);
            s.emplace_back(c, t);
            k -= t;
        }

        if (k != 0) return nullopt;
        return decode_path(s);
    }

    // 分母 <= D, 分子 <= N の有理数上の二分探索
    // return {max_true, min_false}
    template <class F>
    static pair<Frac, Frac> binary_search(F f, T D, T N) {
        assert(D > 0 && N > 0);

        Frac l{0, 1}, r{1, 0};

        // x <- x + k * y とできる最大の k を求める
        // k = 1 は条件を満たすことが保証されている
        auto extend = [&](Frac& x, Frac y, bool value) {
            T cap = max(N, D);

            if (y.first > 0)
                cap = min(cap, (N - x.first) / y.first);
            if (y.second > 0)
                cap = min(cap, (D - x.second) / y.second);

            T lo = 1;

            // 指数探索
            while (lo < cap) {
                T hi = lo + min(lo, cap - lo);

                if (f(add(x, y, hi)) == value) {
                    lo = hi;
                    continue;
                }

                // 通常の二分探索
                while (hi - lo > 1) {
                    T mid = lo + (hi - lo) / 2;

                    if (f(add(x, y, mid)) == value)
                        lo = mid;
                    else
                        hi = mid;
                }
                break;
            }

            x = add(x, y, lo);
        };

        // l + r が分子・分母の制約を満たす間
        while (l.first  <= N - r.first &&
               l.second <= D - r.second) {
            if (f(add(l, r))) {
                extend(l, r, true);
            } else {
                extend(r, l, false);
            }
        }

        return {l, r};
    }
};
using ll = long long;

// |a| <= N, 1 <= b <= D, 2ND < mod
// a / b == x (mod mod) を満たす既約分数 {a, b}
pair<ll, ll> rational_reconstruction(ll x, ll mod, ll N, ll D) {
    assert(mod >= 2);
    assert(N >= 0 && D >= 1);
    assert(N <= (mod - 1) / 2 / D);

    x %= mod;
    if (x < 0) x += mod;

    ll r0 = mod, r1 = x;
    ll t0 = 0, t1 = 1;

    while (r1 > N) {
        ll q = r0 / r1;

        r0 -= q * r1;
        t0 -= q * t1;

        swap(r0, r1);
        swap(t0, t1);
    }

    if (t1 < 0) {
        r1 = -r1;
        t1 = -t1;
    }

    if (t1 <= 0 || t1 > D) return {-1,-1};
    if (gcd(r1, t1) != 1) return {-1,-1};
    if (gcd(t1, mod) != 1) return {-1,-1};

    return pair{r1, t1};
}

// modint 版：分子・分母の上限を指定
template <class mint>
pair<ll, ll> rational_reconstruction(mint x, ll N, ll D) {
    return rational_reconstruction(x.val(), mint::mod(), N, D);
}

// modint 版：分子・分母の上限を自動設定
template <class mint>
pair<ll, ll> rational_reconstruction(mint x) {
    ll mod = mint::mod();

    // B = floor(sqrt((mod - 1) / 2))
    ll h = (mod - 1) / 2;
    ll lo = 0, hi = mod;

    while (hi - lo > 1) {
        ll mid = lo + (hi - lo) / 2;
        if (mid <= h / mid) lo = mid;
        else hi = mid;
    }

    return rational_reconstruction(x, lo, max(1LL, lo));
}
