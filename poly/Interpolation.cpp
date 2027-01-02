#pragma once
#include "polynomial.hpp"
#include <algorithm>
#include <bit>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

using Poly = Polynomial<mint>;
#ifndef POLY998_STORAGE_DEFINED
#define POLY998_STORAGE_DEFINED
enum class Storage { cached, linear };
#endif

// C++23. Coefficients are in increasing degree order.
// Cached: O(n log n) storage. Linear: O(n) storage with local rebuilding.
// Each operation takes O(n log^2 n) for inputs of length <= n.
template<int B = 16>
class Interpolation {
    static_assert(B >= 1 && B <= 256 && std::has_single_bit(unsigned(B)));
    using View = std::span<const mint>;
    std::vector<mint> x;
    Poly root, inv, weights;
    int n, K = B, chunk;
    std::vector<Poly> twist, untwist;
    // Scaling is fused into the twist factors or the final output.
    static void intt_raw(Poly& f) { ntt_impl::transform<true>(f); }
    static int lg(int s) { return std::countr_zero(unsigned(s)); }

    // A contiguous level occupies 2*size entries. No stored pointers.
    struct Tree {
        int size;
        Poly data;
        explicit Tree(int k) : size(k), data(2*k*(1+lg(k/B))) {}
        std::span<mint> at(int pos, int s) {
            return std::span<mint>(data).subspan(2*size*lg(size/s)+2*pos,2*s);
        }
    };
    Poly checkpoints;
    std::vector<Tree> cache;

    Poly product(int l) const {
        Poly p{1};
        p.reserve(B+1);
        for (int i=l;i<std::min(n,l+B);++i) {
            p.emplace_back(0);
            for (int j=int(p.size())-1;j>0;--j) p[j]=p[j-1]-x[i]*p[j];
            p[0]*=-x[i];
        }
        return p;
    }

    // Input is the length-s spectrum of a polynomial of degree <= s.
    // For a monic degree-s product, x^s contributes +1 on even roots
    // and -1 on odd roots. Only the odd half needs the correction.
    void extend(Poly& f, bool monic=false) const {
        int s=f.size();
        Poly odd=f;
        intt_raw(odd);
        if (monic) odd[0]-=2*s;
        const auto& t=twist[lg(s)];
        for (int i=0;i<s;++i) odd[i]*=t[i];
        odd.ntt();
        f.insert(f.end(),odd.begin(),odd.end());
    }
    Poly merge_product(View a, View b, bool full) const {
        int s=a.size();
        Poly p(s);
        for (int i=0;i<s;++i) p[i]=a[i]*b[i];
        extend(p,full);
        return p;
    }
    void build(Tree& t, int base) const {
        for (int s=B;s<=t.size;s*=2) {
            for (int j=0;j<t.size;j+=s) {
                auto dst=t.at(j,s);
                if (base+j>=n) {
                    std::fill(dst.begin(),dst.end(),mint(1));
                    continue;
                }
                Poly p;
                if (s==B) {
                    p=product(base+j);
                    p.resize(2*s);
                    p.ntt();
                } else {
                    p=merge_product(t.at(j,s/2),t.at(j+s/2,s/2),base+j+s<=n);
                }
                std::copy(p.begin(),p.end(),dst.begin());
            }
        }
    }
    // Only the roots of the O(log n) bottom trees persist in linear mode.
    Poly upper(int l,int s) const {
        if (l>=n) return Poly(2*s,1);
        if (s==chunk)
            return Poly(checkpoints.begin()+2*l,checkpoints.begin()+2*(l+s));
        return merge_product(upper(l,s/2),upper(l+s/2,s/2),l+s<=n);
    }
    // Supply both sibling spectra. In linear mode the recursive stack
    // holds a geometric sequence of temporary arrays.
    template<class F>
    auto children(Tree* t,int l,int s,F fn) {
        int m=s/2;
        if (t) {
            int j=l%chunk;
            return fn(View(t->at(j,m)),View(t->at(j+m,m)));
        }
        Poly a=upper(l,m), b=upper(l+m,m);
        return fn(View(a),View(b));
    }
    // High half of a cyclic product in bit-reversed NTT order.
    Poly descend(const Poly& h, View p) const {
        int m=h.size()/2;
        Poly g(m);
        auto mul=[&](int i) {
            return h[i]*p[i];
        };
        for (int i=0;i<m;++i) g[i]=mul(m+i);
        intt_raw(g);
        const auto& t=untwist[lg(m)];
        for (int i=0;i<m;++i) g[i]*=t[i];
        g.ntt();
        for (int i=0;i<m;++i) g[i]=mul(i)-g[i];
        return g;
    }
    void down(Tree* t,int l,int s,Poly h,Poly& out) {
        if (!t && s==chunk) {
            Tree local(s);
            build(local,l);
            down(&local,l,s,std::move(h),out);
            return;
        }
        if (s==B) {
            intt_raw(h);
            int d=std::min(B,n-l), z=h.size();
            Poly p=product(l);
            for (int i=l;i<l+d;++i) {
                mint q=0,v=0;
                for (int j=d-1;j>=0;--j) {
                    q=p[j+1]+x[i]*q;
                    v+=q*h[z-1-j];
                }
                out[i]=v;
            }
            return;
        }
        int m=s/2;
        children(t,l,s,[&](View a,View b) {
            down(t,l,m,descend(h,b),out);
            if (l+m<n) down(t,l+m,m,descend(h,a),out);
        });
    }
    Poly apply(const std::vector<mint>& f) {
        if (!n || f.empty()) return Poly(n);
        if (f.size()>(1u<<22)) throw std::length_error("input too long");
        int z=K, len=int(f.size());
        Poly h(z),out(n);
        if ((int)inv.size()<len) inv=root.rev().inv(len);
        auto g=convolution(Poly(f.rbegin(),f.rend()),inv.pre(len));
        for (int j=std::max(0,len-n);j<len;++j) h[z-n+len-1-j]=g[j];
        h.ntt();
        down(cache.empty()?nullptr:&cache.front(),0,K,std::move(h),out);
        // Every descent scales by 2, and the final inverse by its length.
        mint scale=mint(z).inv();
        for (auto& v:out) v*=scale;
        return out;
    }

    // Return a length-2s spectrum, except at the root (coefficients).
    Poly up(Tree* t,int l,int s,const std::vector<mint>& c) {
        if (!t && s==chunk) {
            Tree local(s);
            build(local,l);
            return up(&local,l,s,c);
        }
        if (s==B) {
            int d=std::min(n-l,s);
            Poly g(2*s);
            Poly p=product(l);
            for (int i=l;i<l+d;++i) {
                mint q=0;
                for (int j=d-1;j>=0;--j) {
                    q=p[j+1]+x[i]*q;
                    g[j]+=q*c[i];
                }
            }
            if (s==K) g.resize(n);
            else g.ntt();
            return g;
        }
        int m=s/2;
        Poly a=up(t,l,m,c);
        if (l+m<n) {
            Poly b=up(t,l+m,m,c);
            children(t,l,s,[&](View pl,View pr) {
                for (int i=0;i<s;++i) {
                    a[i]*=pr[i];
                    a[i]+=b[i]*pl[i];
                }
            });
        }
        if (s==K) {
            intt_raw(a);
            a.resize(n);
            mint is=mint(s).inv();
            for (auto& v:a) v*=is;
        } else extend(a);
        return a;
    }
    Poly evaluate(const std::vector<mint>& f) { return apply(f); }
public:
    explicit Interpolation(std::vector<mint> points, Storage mode=Storage::cached)
        : x(std::move(points)), n(int(x.size())) {
        if (x.size()>(1u<<22)) throw std::length_error("too many points");
        while (K<n) K*=2;
        chunk=K;
        if (mode==Storage::linear)
            while (chunk>B && K/chunk<lg(K)) chunk/=2;
        twist.resize(lg(K)+1);
        untwist.resize(lg(K)+1);
        for (int s=B;s<=K;s*=2) {
            auto& t=twist[lg(s)];
            auto& u=untwist[lg(s)];
            t.resize(s); u.resize(s);
            mint w=mint(3).pow((mint::mod()-1)/(2*s)), iw=w.inv();
            t[0]=u[0]=mint(s).inv();
            for (int j=1;j<s;++j) {
                t[j]=t[j-1]*w;
                u[j]=u[j-1]*iw;
            }
        }
        if (chunk==K) {
            cache.emplace_back(K);
            build(cache.front(),0);
            auto p=cache.front().at(0,K);
            root.assign(p.begin(),p.begin()+K);
        } else {
            checkpoints.resize(2*K);
            Tree local(chunk);
            for (int l=0;l<n;l+=chunk) {
                build(local,l);
                std::copy_n(local.data.begin(),2*chunk,checkpoints.begin()+2*l);
            }
            root=upper(0,K);
            root.resize(K);
        }
        root.intt();
        root.resize(n+1);
        if (n==K) { root[0]-=1; root[n]=1; }
    }
    const Poly& product_polynomial() const { return root; }
    Poly interpolate(std::vector<mint> y) {
        if (y.size()!=x.size()) throw std::invalid_argument("wrong number of values");
        if (!n) return {};
        if (weights.empty()) {
            Poly d=root.differentiate();
            Poly v=evaluate(d), prefix(n+1,1);
            for (int i=0;i<n;++i) prefix[i+1]=prefix[i]*v[i];
            if (prefix[n]==0) throw std::invalid_argument("duplicate points");
            mint r=prefix[n].inv();
            weights.resize(n);
            for (int i=n-1;i>=0;--i) {
                weights[i]=r*prefix[i];
                r*=v[i];
            }
        }
        for (int i=0;i<n;++i) y[i]*=weights[i];
        return up(cache.empty()?nullptr:&cache.front(),0,K,y);
    }
};

inline poly interpolation(const std::vector<mint>& x, const std::vector<mint>& y,
        Storage mode=Storage::cached) {
    return Interpolation<>(x,mode).interpolate(y);
}

