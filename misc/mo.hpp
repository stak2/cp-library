#pragma once
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
using namespace std;

struct Mo{
    int n,q,w;
    vector<int> l,r,ord;

    Mo(int N, int Q): n(N), q(Q),ord(Q) {
        w = max<int>(1, 1.0 * N / max<double>(1.0, sqrt(Q * 2.0 / 3.0)));
        iota(ord.begin(), ord.end(), 0);
    }

    void insert(int x, int y){ // [x, y)
        l.emplace_back(x);
        r.emplace_back(y);
    }

    template <typename AL, typename AR, typename DL, typename DR, typename CA>
    void build(const AL &add_left, const AR &add_right, const DL &del_left, const DR &del_right, const CA &calc_ans){
        sort(ord.begin(), ord.end(), [&](int i, int j){
            if((l[i]/w != l[j]/w)) return l[i] < l[j];
            if(l[i]/w & 1) return r[i] > r[j];
            return r[i] < r[j];
        });

        int nl = 0, nr = 0;
        for(int i : ord){
            while(nl > l[i]) add_left(--nl);
            while(nr < r[i]) add_right(nr++);
            while(nl < l[i]) del_left(nl++);
            while(nr > r[i]) del_right(--nr);
            calc_ans(i);
        }
    }
};

// int main() {
//     int n,q; in(n,q);
//     Mo mo(n,q);
//     auto add_left = [&](int idx){
//     };
//
//     auto add_right = [&](int idx){
//         add_left(idx);
//     };
//
//     auto del_left = [&](int idx){
//     };
//
//     auto del_right = [&](int idx){
//         del_left(idx);
//     };
//
//     auto calc_ans = [&](int idx){
//     };
//
//     rep(i,q){
//         int l,r; in(l,r);
//         mo.insert(l-1,r);
//     }
//     mo.build(add_left, add_right, del_left, del_right, calc_ans);
// }
