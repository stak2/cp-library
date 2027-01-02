#pragma once
#include <vector>
using namespace std;

template <class S, class T,
S (*merge)(S, S), S (*e)(), S (*put_edge)(T, int), T (*put_vertex)(S, int)>
struct ReRooting {
    struct E {
        int to, idx;
    };
    int n;
    vector<vector<E>> g;
    vector<vector<T>> sub;
    vector<T> res;

    ReRooting(int n_): n(n_), g(n_), sub(n_), res(n_) {}

    T dfs1(int u, int p = -1) {
        sub[u] = vector<T>(g[u].size());
        S prod = e();
        for (int i = 0; i < (int)g[u].size(); i++) {
            int v = g[u][i].to;
            if (v == p) continue;
            sub[u][i] = dfs1(v, u);
            prod = merge(prod, put_edge(sub[u][i], g[u][i].idx));
        }
        return put_vertex(prod, u);
    }

    void dfs2(int u, const S& s = e(), int p = -1) {
        int deg = g[u].size();
        for (int i = 0; i < deg; i++) {
            if(g[u][i].to == p) sub[u][i] = put_vertex(s, p);
        }
        vector<S> suffix_prod(deg+1);
        suffix_prod[deg] = e();
        for (int i = deg-1; i >= 0; i--) {
            suffix_prod[i] = merge(suffix_prod[i+1], put_edge(sub[u][i], g[u][i].idx));
        }

        res[u] = put_vertex(suffix_prod.front(), u);

        S prefix_prod = e();
        for (int i = 0; i < deg; i++) {
            int v = g[u][i].to;
            if (v != p) {
                dfs2(v, merge(prefix_prod, suffix_prod[i+1]), u);
            }
            prefix_prod = merge(prefix_prod, put_edge(sub[u][i], g[u][i].idx));
        }
    }

    void add_edge(int u, int v, int idx) {
        g[u].emplace_back(v, idx);
        g[v].emplace_back(u, idx);
    }

    void build() {
        dfs1(0);
        dfs2(0);
    }
};

// using ll = long long;
// using T = ll;
// using S = T;
// // struct S {
// //
// // };
//
// S merge(S a, S b) {
// }
//
// S e() {
// }
//
// T put_vertex(S a, int u) {
// }
//
// S put_edge(T a, int idx) {
// }
//
