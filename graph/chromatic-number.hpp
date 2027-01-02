#pragma once
#include "../number-theory/pollard-rho.hpp"
#include "../modint/modint.hpp"
#include <chrono>
using namespace std;
using ll = long long;

ll random_prime(ll lb, ll ub) {
    mt19937_64 mt(chrono::steady_clock::now().time_since_epoch().count());
    uniform_int_distribution<ll> rand(lb, ub);
    uint64_t q;
    while (!is_prime(q = rand(mt)));
    return q;
}

using mint = dynamic_modint<-1>;

int chromatic_number(const vector<vector<int>> &g) {
    int n = (int)g.size();
    vector<int> adj(n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) adj[i] |= g[i][j] << j;

    int mod = random_prime(1000000000, 2000000000);
    mint::set_mod(mod);

    vector<mint> ind(1<<n), aux(1<<n, 1);
    ind[0] = 1;
    for(int s = 1; s < 1<<n; s++) {
        int v = __builtin_ctz(s);
        ind[s] = ind[s & ~(1<<v)] + ind[s & ~(1<<v) & ~adj[v]];
    }
    int k = 1;
    for (; k < n; k++) {
        mint all = 0;
        for (int s = 0; s < 1<<n; s++) {
            aux[s] *= ind[s];
            if ((n - __builtin_popcount(s))&1) all -= aux[s];
            else all += aux[s];
        }
        if (all.val()) break;
    }
    return k;
}

