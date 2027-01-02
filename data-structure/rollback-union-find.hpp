#pragma once
#include <vector>
#include <stack>
using namespace std;

struct RollbackUnionFind {
struct S{
    int id;
    int dat;
    bool ist; 
};

    vector<int> data;
    vector<bool> is_tree;
    stack<S> history;
    int count_tree;

    RollbackUnionFind(int sz): count_tree(sz) {
        data.assign(sz, -1);
        is_tree.assign(sz, true);
    }

    bool merge(int x, int y) {
        x = leader(x); y = leader(y);
        history.emplace(count_tree, -1, -1);
        history.emplace(x, data[x], is_tree[x]);
        history.emplace(y, data[y], is_tree[y]);
        if (x == y) {
            if (is_tree[x]) {
                is_tree[x] = false;
                count_tree--;
            }
            return false;
        }
        if (data[x] > data[y]) swap(x, y);
        if (is_tree[x] and is_tree[y]) {
            count_tree--;
        }
        else if (is_tree[x] or is_tree[y]) {
            is_tree[x] = false;
            count_tree--;
        }
        data[x] += data[y];
        data[y] = x;
        is_tree[y] = is_tree[x];
        return true;
    }

    int leader(int k) {
        if (data[k] < 0) return k;
        return leader(data[k]);
    }

    bool same(int x, int y) { return leader(x) == leader(y); }

    int size(int k) { return -data[leader(k)]; }

    void undo() {
        auto [id, dat, ist] = history.top(); history.pop();
        data[id] = dat; is_tree[id] = ist;

        id = history.top().id;
        dat = history.top().dat;
        ist = history.top().ist;
        history.pop();
        data[id] = dat; is_tree[id] = ist;

        id = history.top().id;
        count_tree = id;
        history.pop();
    }
};

// int main(){
//     ios_base::sync_with_stdio(false);
//     cin.tie(nullptr);
//     int n; in(n);
//     vector<vector<int>> g(n);
//     vector<int> a(n), b(n);
//     rep(i,n){
//         in(a[i],b[i]);
//         a[i]--; b[i]--;
//     }
//     rep(i,n-1){
//         int u,v; in(u,v); u--; v--;
//         g[u].pb(v);
//         g[v].pb(u);
//     }
//     RollbackUnionFind uf(n);
//     vector<int> ans(n);
//     auto dfs = [&] (auto dfs, int u, int p) -> void{
//         ans[u] = n - uf.count_tree;
//         for(int v : g[u]) if (v != p){
//             uf.merge(a[v], b[v]);
//             dfs(dfs, v, u);
//             uf.undo();
//         }
//     };
//     uf.merge(a[0],b[0]);
//     dfs(dfs, 0, -1);
//     FOR(i,1,n) out(ans[i]);
// }
//
