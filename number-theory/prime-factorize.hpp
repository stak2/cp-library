#pragma once
#include <vector>
#include <cmath>
using namespace std;

struct Factorization{
    using ll = long long;
    vector<bool> isprime;
    vector<ll> primes;
    Factorization(ll n) : isprime(sqrtl(n)+1,true){
        isprime[1] = false;
        for(ll i = 2; i*i <= n; i++){
            if(!isprime[i]) continue;
            primes.push_back(i);
            for(ll j = i+i; j*j <=n; j += i){
                isprime[j] = false;
            }
        }
    }

    vector<pair<ll,int>> factorize(ll n){
        vector<pair<ll,int>> res;
        for(ll p : primes){
            /* if(p * p > n) break; */
            int e = 0;
            while(n%p == 0){
                n /= p;
                e++;
            }
            if(e > 0) res.emplace_back(p, e);
        }
        if(n > 1) res.emplace_back(n, 1);
        return res;
    }

    vector<ll> divisors(ll n){
        vector<ll> res{1};
        const auto& pf = factorize(n);
        for(auto x : pf){
            int s = res.size();
            for(int i = 0; i < s; i++){
                ll m = 1;
                for(int _ = 0; _ < x.second; _++){
                    m *= x.first;
                    res.push_back(res[i]*m);
                }
            }
        }
        return res;
    }
};
