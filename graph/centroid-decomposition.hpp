#pragma once
#include <vector>
#include <utility>
#include <cassert>

// Monoid interface: value_type, static unit(), static op(a, b).
// Example monoids; users can define their own.
template<class T>
struct Monoid_Add {
    using value_type = T;
    static T unit() { return T(0); }
    static T op(const T& a, const T& b) { return a + b; }
};

template<class T>
struct Monoid_Xor {
    using value_type = T;
    static T unit() { return T(0); }
    static T op(const T& a, const T& b) { return a ^ b; }
};

// Topological index only; independent of any path-aggregate type.
struct CentroidIndex {
    struct Entry {
        int c;       // decomposition ancestor / component center
        int pos;     // local index within S_c (center has pos = 0)
        int branch;  // component of S_c - {c}; -1 for the center
    };

    // paths[v]: entries in root-to-v order in the decomposition tree.
    std::vector<std::vector<Entry>> paths;
    // sep[c]: branch b is [sep[c][b], sep[c][b+1]).
    // sep[c][0] = 1, sep[c].back() = |S_c|, also when S_c = {c}.
    std::vector<std::vector<int>> sep;

    explicit CentroidIndex(int n) : paths(n), sep(n) {}

    int size(int c) const { return sep[c].back(); }
    int branch_count(int c) const { return (int)sep[c].size() - 1; }

    std::pair<int, int> branch_range(int c, int b) const {
        assert(0 <= b && b < branch_count(c));
        return {sep[c][b], sep[c][b + 1]};
    }

    // Excluded interval; empty when the queried vertex is the center.
    std::pair<int, int> excluded(const Entry& e) const {
        return e.branch == -1 ? std::pair<int, int>{0, 0}
                              : branch_range(e.c, e.branch);
    }

    // Enumerate the (at most two) nonempty intervals complementary
    // to excluded(e). Across paths[v], these sets partition the tree.
    template<class F>
    void for_each_remaining(const Entry& e, F&& f) const {
        auto [l, r] = excluded(e);
        if (l > 0) f(0, l);
        if (r < size(e.c)) f(r, size(e.c));
    }

    // Build arrays indexed by (c, pos). T must be default-constructible
    // and assignable. f(v, entry) returns the initial value at that slot.
    // O(n log n) additional space.
    template<class T, class F>
    std::vector<std::vector<T>> make_arrays(F&& f) const {
        int n = (int)paths.size();
        std::vector<std::vector<T>> a(n);
        for (int c = 0; c < n; ++c) a[c].resize(size(c));
        for (int v = 0; v < n; ++v)
            for (const auto& e : paths[v])
                a[e.c][e.pos] = f(v, e);
        return a;
    }
};

// All decomposition decisions depend only on topology, not weights.
// g must remain alive and unchanged while this object exists.
// Precondition: g is a connected, nonempty undirected tree. C++23.
struct CentroidDecomposition {
    const std::vector<std::vector<int>>& g;
    int n, tree_root;
    std::vector<int> tree_parent;       // original rooted tree
    int root = -1;
    std::vector<int> par, depth, order; // decomposition-tree information

    explicit CentroidDecomposition(
        const std::vector<std::vector<int>>& g, int tree_root = 0)
        : g(g), n((int)g.size()), tree_root(tree_root),
          par(n, -1), depth(n, -1) {
        assert(0 <= tree_root && tree_root < n);
        build();
    }

    // Avoid storing a dangling reference to a temporary adjacency list.
    CentroidDecomposition(const std::vector<std::vector<int>>&&, int = 0) = delete;

    // Child endpoint of an original-tree edge, regardless of traversal direction.
    int child(int u, int v) const {
        assert(tree_parent[u] == v || tree_parent[v] == u);
        return tree_parent[v] == u ? v : u;
    }

    // Generic walk-state interface.
    // init(c) -> S; extend(const S&, u, v) -> S for adjacent u -> v.
    // f(c, vs, sep), where vs[i] = {original vertex, walk state};
    // center at vs[0], sep contains all branch boundaries.
    // Callback arguments are temporary views, valid only during the call.
    // S must be copy/move constructible. O(n log n) time, O(n) workspace
    // assuming constant-size states and constant-time transitions.
    template<class Init, class Extend, class F>
    void for_each_component(Init&& init, Extend&& extend, F&& f) const {
        using S = std::decay_t<std::invoke_result_t<Init&, int>>;
        struct Frame { int u, p; S val; };
        std::vector<Frame> st;
        std::vector<std::pair<int, S>> vs;
        std::vector<int> sep;

        for (int c : order) {
            int d = depth[c];
            vs.clear();
            sep.clear();
            vs.emplace_back(c, init(c));
            sep.emplace_back(1);

            for (int v : g[c]) {
                if (depth[v] <= d) continue;
                st.emplace_back(v, c, extend(std::as_const(vs[0].second), c, v));
                while (!st.empty()) {
                    Frame cur = std::move(st.back());
                    st.pop_back();
                    for (int y : g[cur.u]) {
                        if (y == cur.p || depth[y] <= d) continue;
                        st.emplace_back(y, cur.u, extend(std::as_const(cur.val), cur.u, y));
                    }
                    vs.emplace_back(cur.u, std::move(cur.val));
                }
                sep.emplace_back((int)vs.size());
            }

            f(c, std::as_const(vs), std::as_const(sep));
        }
    }

    // Convenience overload: unweighted edge distance.
    template<class F>
    void for_each_component(F&& f) const {
        for_each_component(
            [](int) { return 0; },
            [](int d, int, int) { return d + 1; },
            std::forward<F>(f));
    }

    // Monoid overload. a is always indexed by ORIGINAL vertex.
    // edge=false: append vertex a[v], excluding the center.
    // edge=true : append a[child(u,v)] (weight of the traversed edge).
    // Order of op is from center to vertex, also for noncommutative M.
    // An undirected edge has the same value in both orientations.
    template<class M, bool edge = false, class F>
    void for_each_component(
        const std::vector<typename M::value_type>& a, F&& f) const {
        using S = typename M::value_type;
        assert((int)a.size() == n);
        for_each_component(
            [](int) { return M::unit(); },
            [&](const S& x, int u, int v) {
                if constexpr (edge) return M::op(x, a[child(u, v)]);
                else                return M::op(x, a[v]);
            },
            std::forward<F>(f));
    }

    // Topological index + per-component processing in the same traversal.
    // The callback receives the computed states, but idx never stores them.
    // O(n log n) time and space, excluding the callback and its data.
    template<class Init, class Extend, class F>
    CentroidIndex make_index(Init&& init, Extend&& extend, F&& f) const {
        return index_from(
            [&](auto&& callback) {
                for_each_component(std::forward<Init>(init),
                                   std::forward<Extend>(extend), callback);
            }, std::forward<F>(f));
    }

    // Unweighted edge distances passed only to the callback.
    template<class F>
    CentroidIndex make_index(F&& f) const {
        return index_from(
            [&](auto&& callback) { for_each_component(callback); },
            std::forward<F>(f));
    }

    // Pure topology: no weights, distance calculation or stored states.
    CentroidIndex make_index() const {
        struct Empty {};
        return make_index(
            [](int) { return Empty{}; },
            [](const Empty&, int, int) { return Empty{}; },
            [](int, const auto&, const auto&) {});
    }

    template<class M, bool edge = false, class F>
    CentroidIndex make_index(
        const std::vector<typename M::value_type>& a, F&& f) const {
        return index_from(
            [&](auto&& callback) {
                for_each_component<M, edge>(a, callback);
            }, std::forward<F>(f));
    }

    // Explicitly opt in to storing aggregates, separate from the index.
    // Returns {idx, values}, where values[c][pos] is the walk state.
    // Optional callback f(c, vs, sep) runs once per component, just as in
    // make_index. S must be copy-constructible. No second traversal.
    template<class Init, class Extend, class F>
    auto make_index_with_values(Init&& init, Extend&& extend, F&& f) const {
        using S = std::decay_t<std::invoke_result_t<Init&, int>>;
        return collect_values<S>([&](auto&& callback) {
            return make_index(std::forward<Init>(init),
                              std::forward<Extend>(extend), callback);
        }, std::forward<F>(f));
    }

    template<class Init, class Extend>
    auto make_index_with_values(Init&& init, Extend&& extend) const {
        return make_index_with_values(std::forward<Init>(init),
                                      std::forward<Extend>(extend),
                                      [](int, const auto&, const auto&) {});
    }

    template<class F>
    auto make_index_with_values(F&& f) const {
        return collect_values<int>([&](auto&& callback) {
            return make_index(callback);
        }, std::forward<F>(f));
    }

    auto make_index_with_values() const {
        return make_index_with_values([](int, const auto&, const auto&) {});
    }

    template<class M, bool edge = false, class F>
    auto make_index_with_values(
        const std::vector<typename M::value_type>& a, F&& f) const {
        return collect_values<typename M::value_type>([&](auto&& callback) {
            return make_index<M, edge>(a, callback);
        }, std::forward<F>(f));
    }

    template<class M, bool edge = false>
    auto make_index_with_values(
        const std::vector<typename M::value_type>& a) const {
        return make_index_with_values<M, edge>(
            a, [](int, const auto&, const auto&) {});
    }

private:
    // Common topology-only indexing logic for all enumeration modes.
    template<class Enumerate, class F>
    CentroidIndex index_from(Enumerate&& enumerate, F&& f) const {
        CentroidIndex idx(n);
        enumerate([&](int c, const auto& vs, const auto& sep) {
            idx.sep[c] = sep;
            idx.paths[c].emplace_back(c, 0, -1);
            for (int b = 0; b + 1 < (int)sep.size(); ++b)
                for (int i = sep[b]; i < sep[b + 1]; ++i)
                    idx.paths[vs[i].first].emplace_back(c, i, b);
            f(c, vs, sep);
        });
        return idx;
    }

    template<class S, class MakeIndex, class F>
    std::pair<CentroidIndex, std::vector<std::vector<S>>>
    collect_values(MakeIndex&& make, F&& f) const {
        std::vector<std::vector<S>> values(n);
        auto idx = make([&](int c, const auto& vs, const auto& sep) {
            values[c].reserve(vs.size());
            for (const auto& [v, x] : vs) values[c].emplace_back(x);
            f(c, vs, sep);
        });
        return {std::move(idx), std::move(values)};
    }

    // Nonrecursive O(n log n) construction (including long paths).
    void build() {
        struct Task { int r, p, d; };
        std::vector<Task> tasks{{tree_root, -1, 0}};
        std::vector<int> vertices, prev(n), sz(n);
        order.reserve(n);

        while (!tasks.empty()) {
            auto [r, p, d] = tasks.back();
            tasks.pop_back();
            vertices.clear();
            vertices.emplace_back(r);
            prev[r] = -1;

            for (int i = 0; i < (int)vertices.size(); ++i) {
                int u = vertices[i];
                sz[u] = 1;
                for (int v : g[u]) {
                    if (v == prev[u] || depth[v] != -1) continue;
                    prev[v] = u;
                    vertices.emplace_back(v);
                }
            }

            // The first component is the entire tree, rooted at tree_root.
            // The same traversal also supplies the fixed original parent array.
            if (p == -1) {
                assert((int)vertices.size() == n);
                tree_parent = prev;
            }

            for (int i = (int)vertices.size() - 1; i > 0; --i) {
                int u = vertices[i];
                sz[prev[u]] += sz[u];
            }

            int m = (int)vertices.size(), c = r;
            while (true) {
                int next = -1;
                for (int v : g[c]) {
                    if (depth[v] != -1 || v == prev[c]) continue;
                    if (sz[v] > m / 2) {
                        next = v;
                        break;
                    }
                }
                if (next == -1) break;
                c = next;
            }

            par[c] = p;
            depth[c] = d;
            order.emplace_back(c);
            if (p == -1) root = c;

            for (int v : g[c])
                if (depth[v] == -1)
                    tasks.emplace_back(v, c, d + 1);
        }
    }
};
