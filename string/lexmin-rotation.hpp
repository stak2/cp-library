#pragma once
#include <vector>
#include <tuple>
using namespace std;

// https://en.wikipedia.org/wiki/Lexicographically_minimal_string_rotation
// minimize s[k:]+s[:k]
template<typename STRING>
pair<int,STRING> lexmin_rotation(STRING s){
    int n = s.size();
    vector<int> f(n * 2, -1);
    int k = 0;
    for (int j = 1; j < n * 2; j++) {
        int i = f[j - k - 1];
        while (i != -1 and s[j % n] != s[(k + i + 1) % n]) {
            if (s[j % n] < s[(k + i + 1) % n]) k = j - i - 1;
            i = f[i];
        }
        if (i == -1 and s[j % n] != s[(k + i + 1) % n]) {
            if (s[j % n] < s[(k + i + 1) % n]) k = j;
            f[j - k] = -1;
        }
        else f[j - k] = i + 1;
    }
    k %= n;
    rotate(s.begin(), s.begin() + k, s.end());
    return {k, s};
}
