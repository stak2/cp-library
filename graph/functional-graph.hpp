#pragma once
#include <vector>
using namespace std;

struct FunctionalGraph{
    int n;
    const vector<int> &to;
    vector<bool> seen;
    vector<int> par; // 最初に到達するループ内の頂点番号
    vector<vector<int>> tree;
    vector<vector<int>> cycle;

    FunctionalGraph(const vector<int> &a): n(a.size()), to(a) {
        seen.assign(n, false);
        par.assign(n, -1);
        tree.resize(n);
        build();
    }

    void build() {
        for (int i = 0; i < n; i++) {
            if (seen[i]) continue;
            int now = i;
            do {
                seen[now] = true;
                now = to[now];
            } while (!seen[now]);
            int conf = now;
            if (par[conf] == -1) {
                vector<int> cc;
                while (par[now] == -1) {
                    cc.push_back(now);
                    par[now] = now;
                    now = to[now];
                }
                cycle.emplace_back(std::move(cc));
            }
            now = i;
            while (par[now] == -1) {
                par[now] = par[conf];
                tree[to[now]].push_back(now);
                now = to[now];
            }
        }
    }
};

// int main(){
//     ios_base::sync_with_stdio(false);
//     cin.tie(nullptr);
//     int n; in(n);
//     vector<int> a(n); in(a);
//     rep(i,n) a[i]--;
//
//     FunctionalGraph fg(a);
//     vector<int> dep(n);
//     queue<int> q;
//     rep(i,n) if(fg.par[i] == i){
//         q.push(i);
//         while(q.size()){
//             int x = q.front(); q.pop();
//             for(int y : fg.tree[x]){
//                 dep[y] = dep[x]+1;
//                 q.push(y);
//             }
//         }
//     }
//     ll ans = 0;
//     vector<int> ci(n);
//     rep(i, fg.cycle.size()){
//         for(auto e : fg.cycle[i]){
//             ci[e] = i;
//         }
//     }
//     rep(i,n) ans += dep[i] + fg.cycle[ci[fg.par[i]]].size();
//     out(ans);
// }
//
