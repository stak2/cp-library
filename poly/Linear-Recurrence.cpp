template <typename mint>
mint linear_recurrence_ntt(Polynomial<mint> p, Polynomial<mint> q, long long k) {
    using poly = Polynomial<mint>;
    p.shrink();
    q.shrink();
    assert(!q.empty());
    int shift = 0;
    for (size_t i = 0; i < q.size(); i++) {
        if(q[i] == 0) shift++;
        else break;
    }
    k -= shift;
    q >>= shift;
    mint ans = 0;
    if (p.size() >= q.size()) {
        poly quo = p / q, rem = p - q * quo;
        if (k < (int)quo.size()) ans = quo[k];
        rem.shrink();
        p = rem;
    }
    if(p.empty()) return ans;

    int n = 1;
    while (n < (int)q.size()) n *= 2;
    vector<int> br(n);
    const int log = countr_zero(static_cast<unsigned>(n));
    for (int i = 0; i < n; i++) br[i] = (br[i >> 1] >> 1) + ((i & 1) << (log - 1));
    constexpr int mod = mint::mod();
    constexpr int inv2 = atcoder::internal::pow_mod_constexpr(2, mod - 2, mod);
    constexpr int pr = atcoder::internal::primitive_root_constexpr(mod);
    constexpr int trz = countr_zero(static_cast<unsigned>(mod - 1));
    constexpr int rt = atcoder::internal::pow_mod_constexpr(pr, (mod - 1) >> trz, mod);
    constexpr int inv_rt = atcoder::internal::pow_mod_constexpr(rt, mod - 2, mod);
    const int w = atcoder::internal::pow_mod_constexpr(inv_rt, (1 << trz) / (2 * n), mod);
    vector<mint> wp(n);
    mint wi = inv2;
    for (int i : br) wp[i] = wi, wi *= w;

    auto ntt_doubling = [&] (poly &a) -> void {
        int m = a.size();
        auto b = a;
        b.intt();
        mint zeta = mint(pr).pow((mod - 1) / (2 * m));
        mint zeta_pow = 1;
        for (int i = 0; i < m; i++) b[i] *= zeta_pow, zeta_pow *= zeta;
        b.ntt();
        copy(b.begin(), b.end(), back_inserter(a));
    };

    p.resize(2 * n); q.resize(2 * n);
    p.ntt(); q.ntt();
    while (k >= n) {
        if (k & 1) {
            for (int i = 0; i < n; i++) p[i] = (p[2*i]*q[2*i+1] - p[2*i+1]*q[2*i]) * wp[i];
        }
        else {
            for (int i = 0; i < n; i++) p[i] = (p[2*i]*q[2*i+1] + p[2*i+1]*q[2*i]) * inv2;
        }
        for (int i = 0; i < n; i++) q[i] = q[2*i] * q[2*i+1];
        p.resize(n);
        q.resize(n);
        k /= 2;
        if (k < n) break;
        ntt_doubling(p); ntt_doubling(q);
    }
    p.intt(); q.intt();
    q = q.inv(k+1);
    for (int i = 0; i <= k; i++) ans += p[i] * q[k-i];
    return ans;
}
