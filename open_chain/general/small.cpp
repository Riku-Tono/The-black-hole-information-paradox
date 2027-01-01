// Integer certificate for the two- and three-spin chains. See small_ja.md.
// Reuse the four-spin interval bounds and half-space elimination verbatim.
#define ENDPOINT_COMMON_ONLY
#include "../verify.cpp"

namespace small {

// Bounds for 2*cos(k*pi/(2*n+1)). See the isolating polynomials in small_ja.md.
void set_coefficients(int n) {
    const int m = 2*n+1;
    const Z centers[2][3] = {{217168846,82951118,0},
                             {241851989,167366769,59732508}};
    I c[8] = {two};
    for (int k=1; k<=n; ++k) {
        const Z x = centers[n-2][k-1];
        const int s = k%2 ? 1 : -1;
        const auto polynomial = [&](Z t) {
            I z{t,t};
            if (n==2) return z*z-sign(z,s)-one;
            return z*z*z-sign(z*z,s)-z-z+sign(one,s);
        };
        c[k] = {x-8,x+8};
        const I l=polynomial(x-8), r=polynomial(x+8);
        require(n==3 && k==3 ? (l.l>0 && r.h<0) : (l.h<0 && r.l>0));
        require(c[k].l>0 && c[k].h<2*Q);
        require(k==n ? c[k].h<Q : c[k].l>Q);
    }
    for (int k=n+1; k<=m; ++k) c[k]=-c[m-k];
    const auto cosine = [&](int k) {
        k%=2*m;
        return c[min(k,2*m-k)];
    };
    for (int k=1; k<=n; ++k) {
        Row& w=U[k-1];
        for (int j=0; j<2*n; ++j) {
            I q=cosine(k*j)-cosine(k*(j+2));
            w[j]=sign({down(q.l,m),-down(-q.h,m)}, j%4<2 ? 1 : -1);
        }
        for (int j=0; j<2*n; ++j)
            V[k-1][j]=(j ? w[j-1] : zero)-(j+1<2*n ? w[j+1] : zero);
    }
}

// Pad only the spectator columns, leaving the two message columns at 6,7.
void get_rows(int n,const Box& b,Row& u,Row& v) {
    Phase t[3];
    for (int k=0; k<n; ++k) t[k]=phase(b.p[k],(b.sheet>>k)&1 ? -1 : 1);
    for (int j=0; j<2*n; ++j) {
        I e=zero,f=zero;
        for (int k=0; k<n; ++k) {
            e=e+U[k][j]*(j%2 ? t[k].s : t[k].c);
            f=f+V[k][j]*(j%2 ? t[k].c : t[k].s);
        }
        const int col=j<2*n-2 ? j : j+8-2*n;
        u[col]=unit(e);
        v[col]=unit(f);
    }
    v[0]=-u[1];
    v[7]=u[6];
}

void visit(int n,Box b,int depth) {
    deepest=max(deepest,depth);
    bool near_origin=b.sheet==0;
    for (int j=0; j<n; ++j) near_origin &= 40*mag(b.p[j])<=Q;
    if (near_origin) {
        ++local;
        volume+=Z(1)<<(limit-depth);
        return;
    }
    Row u{},v{};
    get_rows(n,b,u,v);
    if (safe(u,v)) {
        ++passed;
        volume+=Z(1)<<(limit-depth);
        return;
    }
    if (depth>=limit) {
        cerr<<"unresolved N="<<n<<" sheet="<<b.sheet<<" depth="<<depth;
        for (int j=0; j<n; ++j) cerr<<" "<<b.p[j].l<<".."<<b.p[j].h;
        cerr<<endl;
        exit(2);
    }
    const int k=depth%n;
    const Z m=(b.p[k].l+b.p[k].h)/2;
    require(b.p[k].l<m && m<b.p[k].h && 2*m==b.p[k].l+b.p[k].h);
    Box right=b;
    b.p[k].h=right.p[k].l=m;
    visit(n,b,depth+1);
    visit(n,right,depth+1);
}

void run(int n) {
    set_coefficients(n);
    passed=local=0;
    deepest=0;
    // Simultaneous phase shift by pi preserves all required inequalities.
    for (int sheet=0; sheet<(1<<n); sheet+=2) {
        const Z before=passed+local;
        volume=0;
        visit(n,{{{-Q,Q},{-Q,Q},{-Q,Q}},sheet},0);
        require(volume==(Z(1)<<limit));
        cout<<"N="<<n<<" sheet="<<sheet<<" leaves="<<passed+local-before<<endl;
    }
    cout<<"PASS N="<<n<<" sheets="<<(1<<(n-1))<<" checked="<<passed
        <<" small_angle="<<local<<" total="<<passed+local
        <<" max_depth="<<deepest<<" unresolved=0\n";
}
} // namespace small

int main() {
    small::run(2);
    small::run(3);
    return 0;
}
