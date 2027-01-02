#pragma once
#include <vector>
#include <cassert>
using namespace std;

#define ZERO 0
#define ONE 1
#define UPD(c, a, b) (c) += (a) * (b)

template <class T>
vector<vector<T>> matrix_mul(const vector<vector<T>> &a, const vector<vector<T>> &b,
                             int aR = -1, int bR = -1, int bC = -1) {
    assert(a.size() > 0 and b.size() > 0);
    if (aR == -1) aR = a.size(), bR = b.size(), bC = b[0].size();
    assert(bR == (int)a[0].size());
    vector<vector<T>> c(aR, vector<T>(bC, ZERO));
    for (int i = 0; i < aR; i++) for (int k = 0; k < bC; k++) {
        for (int j = 0; j < bR; j++) UPD(c[i][k], a[i][j], b[j][k]);
    }
    return c;
}

template <class T>
vector<vector<T>> matrix_pow(vector<vector<T>> a, long long k) {
    int n = a.size();
    vector<vector<T>> b(n, vector<T> (n, ZERO));
    for (int i = 0; i < n; i++) b[i][i] = ONE;
    while (k) {
        if (k & 1) b = matrix_mul<T>(b, a);
        k >>= 1;
        if (k) a = matrix_mul<T>(a, a);
    }
    return b;
}

template <class T, int N>
array<array<T, N>, N> matrix_mul(const array<array<T, N>, N> &a, const array<array<T, N>, N> &b) {
    array<array<T, N>, N> c{};
    for (int i = 0; i < N; i++) for (int k = 0; k < N; k++) {
        T sum = ZERO;
        for (int j = 0; j < N; j++) UPD(sum, a[i][j], b[j][k]);
        c[i][k] = sum;
    }
    return c;
}

template <class T, int N>
array<array<T, N>, N> matrix_pow(array<array<T, N>, N> a, long long k) {
    array<array<T, N>, N> b{};
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++)
        b[i][j] = ZERO;
    for (int i = 0; i < N; i++) b[i][i] = ONE;
    while (k) {
        if (k & 1) b = matrix_mul<T, N>(b, a);
        k >>= 1;
        if (k) a = matrix_mul<T, N>(a, a);
    }
    return b;
}

#undef ZERO
#undef ONE
#undef UPD
