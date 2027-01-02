#pragma once
#include <vector>
#include <algorithm>
using namespace std;

struct LowLink {
    const vector<vector<int>> &g;
    vector<bool> used;
    vector<int> ord,low;
    vector<int> articulation;
    vector<pair<int, int>> bridge;
    vector<int> delta;
    int cc;

    LowLink (const vector<vector<int>> &g) : g(g) {
        used.assign(g.size(), false);
        ord.assign(g.size(), 0);
        low.assign(g.size(), 0);
        delta.assign(g.size(), 0);
        cc = 0;
        int k = 0;
        for (int i = 0; i < (int)g.size(); i++) if (!used[i]) {
            k = dfs(i, k, -1);
            cc++;
        }
    }

    int dfs(int idx, int k, int par) {
        used[idx] = true;
        ord[idx] = k++;
        low[idx] = ord[idx];
        bool is_articulation = false;
        int ch = 0;
        int cnt = 0;
        for (int to : g[idx]){
            if (!used[to]) {
                ch++;
                k = dfs(to, k, idx);
                low[idx] = min(low[idx], low[to]);
                is_articulation |= (~par and ord[idx] <= low[to]);
                if(ord[idx] < low[to]) bridge.emplace_back(minmax(idx,to));
                if(ord[idx] <= low[to]) cnt++;
            }
            else if(to != par) {
                low[idx] = min(low[idx], low[to]);
            }
        }
        is_articulation |= (par == -1 and ch > 1);
        if(is_articulation) articulation.emplace_back(idx);

        if (par == -1 and ch == 0) delta[idx] = -1;
        else if (is_articulation){
            if(par == -1) delta[idx] = cnt-1;
            else delta[idx] = cnt;
        }
        return k;
    }
};

// int main(){
//     ios_base::sync_with_stdio(false);
//     cin.tie(nullptr);
//     int h,w; in(h,w);
//     vector<string> s(h); in(s);
//     vector<vector<int>> g(h*w);
//     rep(i,h)rep(j,w-1) if(s[i][j]=='#' and s[i][j+1]=='#') {
//         g[i*w+j].pb(i*w+j+1);
//         g[i*w+j+1].pb(i*w+j);
//     }
//     rep(i,h-1)rep(j,w) if(s[i][j]=='#' and s[i+1][j]=='#') {
//         g[i*w+j].pb((i+1)*w+j);
//         g[(i+1)*w+j].pb(i*w+j);
//     }
//
//     LowLink l(g);
//     mint num = 0;
//     int den = 0;
//     int cc_green = l.cc;
//     rep(i,h)rep(j,w){
//         if(s[i][j]=='#'){
//             den++;
//             num += l.delta[i*w+j];
//         }
//         else{
//             cc_green--;
//         }
//     }
//     out(num/den + cc_green);
// }
//
