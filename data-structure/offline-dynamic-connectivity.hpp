#pragma once
#include <vector>
#include <stack>
#include <cassert>
#include <chrono>
using namespace std;

struct RollbackUnionFind {
    vector<int> data;
    stack<pair<int, int>> history;
    int inner_snap;

    RollbackUnionFind(int sz): inner_snap(0) {
        data.assign(sz, -1);
    }

    bool merge(int x, int y) {
        x = leader(x); y = leader(y);
        history.emplace(x, data[x]);
        history.emplace(y, data[y]);
        if (x == y) {
            return false;
        }
        if (data[x] > data[y]) swap(x, y);
        data[x] += data[y];
        data[y] = x;
        return true;
    }

    int leader(int k) {
        if (data[k] < 0) return k;
        return leader(data[k]);
    }

    bool same(int x, int y) { return leader(x) == leader(y); }

    int size(int k) { return -data[leader(k)]; }

    void undo() {
        data[history.top().first] = history.top().second;
        history.pop();
        data[history.top().first] = history.top().second;
        history.pop();
    }

    void snapshot() { inner_snap = int(history.size() >> 1); }

    int get_state() { return int(history.size() >> 1); }

    void rollback(int state = -1) {
        if (state == -1) state = inner_snap;
        state <<= 1;
        assert(state <= (int)history.size());
        while(state < (int)history.size()) undo();
    }
};

struct custom_hash {
    const unsigned long long FIXED_RANDOM = chrono::duration_cast<chrono::nanoseconds>(chrono::high_resolution_clock::now().time_since_epoch()).count();
    static unsigned long long splitmix64(unsigned long long x) {
        x += 0x9e3779b97f4a7c15;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9;
        x = (x ^ (x >> 27)) * 0x94d049bb133111eb;
        return x ^ (x >> 31);
    }

    template <typename T>
    unsigned long long hash_combine(unsigned long long hr, const T &x) const noexcept {
        return hr ^ ((*this)(x) + (hr << 11) + (hr >> 13));
    }
    template <typename T, typename U>
    unsigned long long operator()(const pair<T, U> &p) const noexcept {
        return hash_combine((*this)(p.first), p.second);
    }

    unsigned long long operator()(const unsigned long long x) const noexcept {
        return splitmix64(x + FIXED_RANDOM);
    }
    unsigned long long operator()(const string& x) const noexcept {
        return splitmix64(std::hash<string>()(x) + FIXED_RANDOM);
    }
};

template <typename K, typename V>
struct HashMap {
    using u32 = uint32_t;
    using u64 = uint64_t;

    HashMap (u32 n = 0) { build(n); }
    void build(u32 n) {
        u32 k = 8;
        while (k < n*2) k *= 2;
        cap = k/2, mask = k-1;
        key.resize(k), val.resize(k), used.assign(k, false);
    }

    // do not change size
    void clear() {
        used.assign(used.size(), false);
        cap = (mask+1)/2;
    }
    int size() const { return used.size()/2 - cap; }

    int index(const K& k) const {
        int i = 0;
        for (i = hash(k); used[i] and key[i] != k; i = (i+1)&mask);
        return i;
    }

    V& operator[](const K& k) {
        if (cap == 0) extend();
        int i = index(k);
        if (!used[i]) { used[i] = true, key[i] = k, val[i] = V{}, cap--; }
        return val[i];
    }

    V get(const K& k, V default_value) const {
        int i = index(k);
        return used[i] ? val[i] : default_value;
    }

    bool count(const K& k) const {
        int i = index(k);
        return used[i] and key[i] == k;
    }

    void erase(const K& k) {
        int i = index(k);
        if(used[i]) { used[i] = false, key[i] = 0, val[i] = V{}, cap++; }
    }

    // execute f(key, val) for every entry
    template <typename F>
    void enumerate_all(F f) const {
        for (int i = 0; i < (int)used.size(); i++) if (used[i]) f(key[i], val[i]);
    }

private:
    custom_hash ch;
    u32 cap, mask;
    vector<K> key;
    vector<V> val;
    vector<bool> used;

    u64 hash(K x) const {
        return ch(x) & mask;
    }

    void extend() {
        vector<pair<K, V>> dat;
        dat.reserve(used.size()/2-cap);
        for (int i = 0; i < (int)used.size(); i++) if (used[i]) dat.emplace_back(key[i], val[i]);
        build(2 * dat.size());
        for (const auto& [k, v] : dat) (*this)[k] = v;
    }
};

struct OfflineDynamicConnectivity {
    int n, q, sz;
    vector<vector<pair<int, int>>> seg, qadd, qdel;
    // unordered_map<pair<int,int>, pair<int,int>, custom_hash> cnt;
    HashMap<pair<int, int>, pair<int, int>> cnt;
    stack<tuple<int, int, int>> stk;

    OfflineDynamicConnectivity(int n_, int q_): n(n_), q(q_), qadd(q_), qdel(q_) {
        sz = 1;
        while(sz < q_) sz *= 2;
        seg.resize(sz*2);
        cnt.build(sz);
    }

    void add_edge(int t, int u, int v) {
        if (u > v) swap(u,v);
        qadd[t].emplace_back(u,v);
    }
    void del_edge(int t, int u, int v) {
        if (u > v) swap(u,v);
        qdel[t].emplace_back(u,v);
    }

    void build() {
        for (int i = 0; i < q; i++) {
            for (auto& e : qadd[i]) {
                auto& dat = cnt[e];
                if (dat.second++ == 0) dat.first = i;
            }
            for (auto& e : qdel[i]) {
                auto& dat = cnt[e];
                if (--dat.second == 0) add_segment(e, dat.first, i);
            }
        }
        // for (const auto& [e, dat] : cnt) {
        //     if (dat.second != 0) add_segment(e, dat.first, q);
        // }
        cnt.enumerate_all([&](const auto& e, const pair<int,int>& dat){
            if (dat.second != 0) add_segment(e, dat.first, q);
        });
    }

    void add_segment(const pair<int,int> &e, int l, int r) {
        l += sz; r += sz;
        while (l < r) {
            if (l & 1) seg[l++].emplace_back(e);
            if (r & 1) seg[--r].emplace_back(e);
            l >>= 1; r >>= 1;
        }
    }

    template <typename QADD, typename QDEL, typename QEVENT>
    void run(const QADD& qadd, const QDEL& qdel, const QEVENT& qevent) {
        stk.emplace(1, 0, sz);
        while (!stk.empty()) {
            auto [id, l, r] = stk.top(); stk.pop();
            if (q <= l) continue;
            if (id >= 0) {
                for (const auto& [u, v] : seg[id]) {
                    qadd(u, v);
                }

                stk.emplace(~id, -1, -1);

                if (l+1 == r) {
                    qevent(l);
                }
                else {
                    stk.emplace(id*2+1, (l+r)>>1, r);
                    stk.emplace(id*2  , l, (l+r)>>1);
                }
            }
            else {
                id = ~id;
                for (auto it = seg[id].rbegin(); it != seg[id].rend(); it++) {
                    qdel(it->first, it->second);
                }
            }
        }
    }
};

// void solve(){
//     ios_base::sync_with_stdio(false);
//     cin.tie(nullptr);
//     int n; in(n);
//     vvc<pair<int,int>> ec(n);
//     OfflineDynamicConnectivity odc(n, 2*n);
//     rep(i,n-1){
//         int u,v,w; in(u,v,w); u--; v--; w--;
//         ec[w].emplace_back(u,v);
//         odc.add_edge(0, u, v);
//     }
//     rep(i,n){
//         for(auto [u,v] : ec[i]){
//             odc.del_edge(2*i, u, v);
//         }
//         for(auto [u,v] : ec[i]){
//             odc.add_edge(2*i+1, u, v);
//         }
//     }
//     RollbackUnionFind uf(n);
//     ll ans = 0;
//     auto qadd = [&] (int u, int v) -> void { uf.merge(u,v); };
//     auto qdel = [&] (int u, int v) -> void { uf.undo(); };
//     auto qevent = [&] (int u) -> void {
//         if (u%2 == 0) {
//             for(auto [x,y] : ec[u/2]){
//                 ll sx = uf.size(x);
//                 ll sy = uf.size(y);
//                 ans += sx * sy;
//             }
//         }
//     };
//     odc.build();
//     odc.run(qadd, qdel, qevent);
//     out(ans);
// }
