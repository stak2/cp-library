#pragma once
#include <vector>
#include <cmath>
#include <cassert>
#include <numeric>
using namespace std;

struct rangesieve{
    using ll = long long;
    ll l,r,m; // [l,r]
    vector<bool> isprime;
    vector<vector<ll>> prime_factors;
    rangesieve(ll l, ll r): l(l),r(r),m(sqrtl(r)+1),isprime(m,true),prime_factors(r-l+1){
        isprime[1] = false;
        for(ll p = 2; p <= m; p++){
            if(!isprime[p]) continue;
            for(ll q = p+p; q <= m; q += p){
                isprime[q] = false;
            }
            for(ll v = (l+p-1)/p*p; v <= r; v += p){
                prime_factors[v-l].emplace_back(p);
            }
        }
    }

    vector<pair<ll,int>> factorize(ll n){
        vector<pair<ll,int>> res;
        const auto& pfs = prime_factors[n-l];
        for(ll p : pfs){
            int e = 0;
            while(n % p == 0){
                n /= p;
                e++;
            }
            if(e > 0) res.emplace_back(p,e);
        }
        if(n > 1) res.emplace_back(n,1);
        return res;
    }
};
