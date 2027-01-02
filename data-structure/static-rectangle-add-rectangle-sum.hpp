#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <vector>

namespace static_rectangle_sum_detail {

template <typename S>
struct Moments {
    // c, a*c, b*c, a*b*c
    S s0{}, s1{}, s2{}, s3{};

    Moments& operator+=(const Moments& a) {
        s0 += a.s0;
        s1 += a.s1;
        s2 += a.s2;
        s3 += a.s3;
        return *this;
    }

    Moments& operator-=(const Moments& a) {
        s0 -= a.s0;
        s1 -= a.s1;
        s2 -= a.s2;
        s3 -= a.s3;
        return *this;
    }

    S eval(S x, S y) const {
        return x * (y * s0 - s2) - y * s1 + s3;
    }
};

template <typename A>
struct FenwickTree {
    int n;
    std::vector<A> dat;

    explicit FenwickTree(int n_) : n(n_), dat(n) {}

    void add(int i, const A& a) {
        for (++i; i <= n; i += i & -i) dat[i - 1] += a;
    }

    A prefix(int r) const {
        A s{};
        for (; r > 0; r &= r - 1) s += dat[r - 1];
        return s;
    }

    A sum(int l, int r) const {
        A sl{}, sr{};
        // Stop once the two prefix decompositions share their remaining nodes.
        while (l != r) {
            if (l < r) {
                sr += dat[r - 1];
                r &= r - 1;
            }
            else {
                sl += dat[l - 1];
                l &= l - 1;
            }
        }
        sr -= sl;
        return sr;
    }
};

// Rectangle == false: add at a single coordinate.
// Rectangle == true: add to each integer lattice point in a half-open rectangle.
// All updates are applied before all queries, regardless of registration order.
// T: coordinate type. S: additive group (point), ring (rectangle).
// For rectangle mode S must also be constructible from T, and all arithmetic
// including intermediate products must fit in S (or be modular).
template <typename T, typename S, bool Rectangle>
class StaticRectangleSum {
    using A = std::conditional_t<Rectangle, Moments<S>, S>;

    struct Point {
        T x, y;
        S w;
    };

    struct Query {
        T xl, xr, yl, yr;
    };

    struct IndexedPoint {
        T x;
        int y;
        A w;
    };

    struct Event {
        T x;
        int l, r, id;
        bool add;
    };

    std::vector<Point> points;
    std::vector<Query> queries;

public:
    StaticRectangleSum() = default;

    void reserve(std::size_t updates, std::size_t query_count) {
        points.reserve(updates * (Rectangle ? 4 : 1));
        queries.reserve(query_count);
    }

    void point_add(T x, T y, S w) requires (!Rectangle) {
        points.emplace_back(x, y, w);
    }

    void rect_add(T xl, T xr, T yl, T yr, S w) requires Rectangle {
        if (xl >= xr || yl >= yr) return;
        S neg{};
        neg -= w;
        points.emplace_back(xl, yl, w);
        points.emplace_back(xl, yr, neg);
        points.emplace_back(xr, yl, neg);
        points.emplace_back(xr, yr, w);
    }

    void rectangle_add(T xl, T xr, T yl, T yr, S w) requires Rectangle {
        rect_add(xl, xr, yl, yr, w);
    }

    // Register a query, returning its index in solve()'s result.
    int rect_sum(T xl, T xr, T yl, T yr) {
        queries.emplace_back(xl, xr, yl, yr);
        return static_cast<int>(queries.size()) - 1;
    }

    // May be called repeatedly, including after registering more operations.
    std::vector<S> solve() const {
        std::vector<S> ans(queries.size(), S{});
        if (points.empty() || queries.empty()) return ans;

        // Compress only update y coordinates. Sort the updates by y first
        // to avoid a lower_bound call for every update.
        auto sorted = points;
        std::sort(sorted.begin(), sorted.end(),
                  [](const Point& a, const Point& b) { return a.y < b.y; });

        std::vector<T> ys;
        ys.reserve(sorted.size());
        std::vector<IndexedPoint> ps;
        ps.reserve(sorted.size());

        for (const auto& p : sorted) {
            if (ys.empty() || ys.back() != p.y) ys.emplace_back(p.y);
            int y = static_cast<int>(ys.size()) - 1;
            if constexpr (Rectangle) {
                S ax = S(p.x) * p.w;
                S by = S(p.y) * p.w;
                ps.emplace_back(p.x, y, A{p.w, ax, by, ax * S(p.y)});
            }
            else {
                ps.emplace_back(p.x, y, p.w);
            }
        }

        auto get_idx = [&](T y) {
            return static_cast<int>(std::lower_bound(ys.begin(), ys.end(), y)
                                    - ys.begin());
        };

        std::vector<Event> events;
        events.reserve(2 * queries.size());
        for (int i = 0; i < static_cast<int>(queries.size()); ++i) {
            const auto& q = queries[i];
            if (q.xl >= q.xr || q.yl >= q.yr) continue;
            int l = get_idx(q.yl);
            int r = get_idx(q.yr);
            // For rectangle add, l == r does NOT imply an empty rectangle:
            // its interior can still contain values from earlier corners.
            if constexpr (!Rectangle) {
                if (l == r) continue;
            }
            events.emplace_back(q.xl, l, r, i, false);
            events.emplace_back(q.xr, l, r, i, true);
        }

        std::sort(ps.begin(), ps.end(),
                  [](const IndexedPoint& a, const IndexedPoint& b) {
                      return a.x < b.x;
                  });
        std::sort(events.begin(), events.end(),
                  [](const Event& a, const Event& b) { return a.x < b.x; });

        FenwickTree<A> ft(static_cast<int>(ys.size()));
        std::size_t p = 0;

        for (const auto& event : events) {
            // Strict inequality: query rectangles are half-open.
            while (p < ps.size() && ps[p].x < event.x) {
                ft.add(ps[p].y, ps[p].w);
                ++p;
            }

            S s{};
            if constexpr (Rectangle) {
                const auto& q = queries[event.id];
                A lo = ft.prefix(event.l);
                A hi = event.l == event.r ? lo : ft.prefix(event.r);
                S x = S(event.x);
                s = hi.eval(x, S(q.yr)) - lo.eval(x, S(q.yl));
            }
            else {
                s = ft.sum(event.l, event.r);
            }

            if (event.add) ans[event.id] += s;
            else           ans[event.id] -= s;
        }
        return ans;
    }
};

} // namespace static_rectangle_sum_detail

template <typename T, typename S>
using StaticPointAddRectangleSum =
    static_rectangle_sum_detail::StaticRectangleSum<T, S, false>;

template <typename T, typename S>
using StaticRectangleAddRectangleSum =
    static_rectangle_sum_detail::StaticRectangleSum<T, S, true>;
