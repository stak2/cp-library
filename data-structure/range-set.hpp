#pragma once
#include <iostream>
#include <set>
#include <tuple>
using namespace std;

template <typename T> struct RangeSet{
    set<pair<T, T>> st;
    T TINF;
    RangeSet(){
        TINF = numeric_limits<T>::max() / 2;
        st.emplace(TINF, TINF);
        st.emplace(-TINF, -TINF);
    }
    bool covered(T l, T r){
        assert(l <= r);
        auto ite = prev(st.lower_bound({l + 1, l + 1}));
        return ite->first <= l and r <= ite->second;
    }
    bool covered(T x) { return covered(x, x); }
    pair<T, T> covered_by(T l, T r){
        assert(l <= r);
        auto ite = prev(st.lower_bound({l + 1, l + 1}));
        if (ite->first <= l and r <= ite->second) return *ite;
        return make_pair(-TINF, -TINF);
    }
    pair<T, T> covered_by(T x) { return covered_by(x, x); }
    T insert(T l, T r){
        assert(l <= r);
        auto ite = prev(st.lower_bound({l + 1, l + 1}));
        if (ite->first <= l and r <= ite->second) return T(0);
        T sum_erased = T(0);
        if (ite->first <= l and l <= ite->second + 1){
            l = ite->first;
            sum_erased += ite->second - ite->first + 1;
            ite = st.erase(ite);
        }
        else ite = next(ite);
        while (r > ite->second){
            sum_erased += ite->second - ite->first + 1;
            ite = st.erase(ite);
        }
        if (ite->first - 1 <= r and r <= ite->second){
            sum_erased += ite->second - ite->first + 1;
            r = ite->second;
            st.erase(ite);
        }
        st.emplace(l, r);
        return r - l + 1 - sum_erased;
    }
    T insert(T x) { return insert(x, x); }
    T erase(T l, T r){
        assert(l <= r);
        auto ite = prev(st.lower_bound({l + 1, l + 1}));
        if (ite->first <= l and r <= ite->second){
            if (ite->first < l) st.emplace(ite->first, l - 1);
            if (r < ite->second) st.emplace(r + 1, ite->second);
            st.erase(ite);
            return r - l + 1;
        }
        T ret = T(0);
        if (ite->first <= l and l <= ite->second){
            ret += ite->second - l + 1;
            if (ite->first < l) st.emplace(ite->first, l - 1);
            ite = st.erase(ite);
        }
        else ite = next(ite);
        while (ite->second <= r){
            ret += ite->second - ite->first + 1;
            ite = st.erase(ite);
        }
        if (ite->first <= r and r <= ite->second){
            ret += r - ite->first + 1;
            if (r < ite->second) st.emplace(r + 1, ite->second);
            st.erase(ite);
        }
        return ret;
    }
    T erase(T x) { return erase(x, x); }
    int size() { return (int)st.size() - 2; }
    T mex(T x = 0){
        auto ite = prev(st.lower_bound({x + 1, x + 1}));
        if (ite->first <= x and x <= ite->second) return ite->second + 1;
        else return x;
    }
    void output(){
        cout << "RangeSet : ";
        for (auto &p : st){
            if (p.first == -TINF or p.second == TINF) continue;
            cout << "[" << p.first << ", " << p.second << "] ";
        }
        cout << "\n";
    }
    vector<pair<T, T>> get_ranges(){
        vector<pair<T, T>> res;
        for (auto &[l, r] : st){
            if (l == -TINF or r == TINF)
                continue;
            res.emplace_back(l, r);
        }
        return res;
    }
};
