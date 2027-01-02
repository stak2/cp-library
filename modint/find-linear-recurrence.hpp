#pragma once
#include <vector>
using namespace std;

template <typename mint>
vector<mint> find_linear_recurrence(vector<mint> s) {
    int n = (int)s.size();
    vector<mint> q{1};
    int l = 0;
    vector<mint> q_prv{1};
    int i0 = -1;
    mint b = 1;

    for (int i = 0; i < n; i++) {
        mint delta = 0;
        for (int j = 0; j <= l; j++) delta += q[j] * s[i-j];
        if (delta == 0) {
            continue;
        }
        vector<mint> q_nxt = q;
        if ((int)q_nxt.size() < i-i0 + (int)q_prv.size()) {
            q_nxt.insert(q_nxt.end(), i-i0 + (int)q_prv.size() - (int)q_nxt.size(), mint::raw(0));
        }
        mint c = delta / b;
        for (int j = 0; j < (int)q_prv.size(); j++) q_nxt[j + i - i0] -= c * q_prv[j];

        if (2*l <= i) {
            l = i + 1 - l;
            q_prv = q;
            i0 = i;
            b = delta;
        }
        q = q_nxt;
    }
    return q;
}

