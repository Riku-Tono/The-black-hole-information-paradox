// Open Ising chain, site 3. See README_ja.md for the two local estimates and
// the derivation of the strict half-spaces. All decisions use integers.
// No arguments, input files, external solver or compiler extensions.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <utility>
using namespace std;
using Z = int64_t;
constexpr Z Q = 1LL << 27;
struct I { Z l,h; };  // Closed interval [l/Q, h/Q].
constexpr I one{Q,Q}, two{2*Q,2*Q}, zero{0,0};
Z mag(I a) { return max(-a.l,a.h); }
Z low(I a) { return max({a.l,-a.h,Z(0)}); }
I operator+(I a,I b) { return {a.l+b.l,a.h+b.h}; }
I operator-(I a) { return {-a.h,-a.l}; }
I operator-(I a,I b) { return a+(-b); }
Z down(Z a,Z b) { return a/b - (a%b<0); }
I operator*(I a,I b) {
    Z p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
    return {down(min({p,q,r,s}),Q),-down(-max({p,q,r,s}),Q)};
}
I div9(I a) { return {down(a.l,9),-down(-a.h,9)}; }
I sign(I a,int s) { return s==1?a:-a; }
I unit(I a) {return {max(-Q,a.l),min(Q,a.h)};}
void require(bool ok) {if(!ok) {cerr<<"check failed\n";exit(1);}}
using Row=array<I,8>;
Row U[4],V[4];
void coefficients() {
    // c[k] encloses 2 cos(k*pi/9). Check both signs of X^3 - 3X - (+/-1).
    I c[10]={two};
    for(auto [k,x]: {pair<int,Z>{1,252246817},{2,205633489},{4,46613328}}) {
        auto f=[k](Z y) {I z{y,y};return z*z*z-z-z-z-sign(one,k==1?1:-1);};
        c[k]={x-8,x+8};
        I l=f(x-8),r=f(x+8);
        require(k==4 ? (l.l>0 && r.h<0) : (l.h<0 && r.l>0));
    }
    c[3]=one;
    for(int k=5;k<=9;k++) c[k]=-c[9-k];
    auto C=[&](int k){k%=18;return c[min(k,18-k)];};
    for(int k=1;k<=4;k++) {
        Row& b=U[k-1];
        for(int j=0;j<8;j++)
            b[j]=sign(div9(C(k*j)-C(k*(j+2))),j%4<2?1:-1);
        for(int j=0;j<8;j++)
            V[k-1][j]=(j?b[j-1]:zero)-(j<7?b[j+1]:zero);
    }
}
struct Phase {I c,s;};
// For |p|<=1, 2p/(1+p^2) increases, (1-p^2)/(1+p^2) decreases in |p|.
Phase phase(I p,int t) {
    auto ratio=[](Z n,Z d) {return I{down(n*Q,d),-down(-n*Q,d)};};
    auto at=[&](Z x) {
        I y=I{x,x}*I{x,x},d=one+y,num=one-y;
        I c={ratio(num.l,d.h).l,ratio(num.h,d.l).h};
        I s={ratio(2*abs(x),d.h).l,ratio(2*abs(x),d.l).h};
        return Phase{c,sign(s,x>=0?1:-1)};
    };
    I c={at(mag(p)).c.l,at(low(p)).c.h},s={at(p.l).s.l,at(p.h).s.h};
    return {unit(sign(c,t)),unit(sign(s,t))};
}
struct Box {I p[3];int sheet;};
// theta_1 = theta_2 + theta_4. The two rows are orthonormal for every box point.
void rows(const Box& b, Row& u,Row& v) {
    Phase t[4];
    for(int j=0;j<3;j++) t[j+1]=phase(b.p[j],b.sheet>>j&1?-1:1);
    t[0]={unit(t[1].c*t[3].c-t[1].s*t[3].s),unit(t[1].c*t[3].s+t[1].s*t[3].c)};
    for(int j=0;j<8;j++) {
        I e=zero,f=zero;
        for(int k=0;k<4;k++) {
            e=e+U[k][j]*(j%2?t[k].s:t[k].c);
            f=f+V[k][j]*(j%2?t[k].c:t[k].s);
        }
        u[j]=unit(e);v[j]=unit(f);
    }
    v[0]=-u[1];v[7]=u[6];
}
using Six=array<I,6>;
Z fixed_lower(I a,I b,I c,I d,const Row& u,const Row& v,Six& x,Six& y) {
    Z h=max({2*low(a)+max(Z(0),d.l),low(b-c)+d.l,low(b+c)-d.h,low(b),low(c)});
    for(int j=0;j<6;j++) {
        x[j]=a*u[j]-b*v[j]; y[j]=c*u[j]-a*v[j];
        h=max({h,low(x[j]),low(y[j])});
    }
    for(int j=0;j<6;j++)for(int k=0;k<6;k++)if(j!=k)
        h=max(h,low(x[j])+low(y[k]));
    return h;
}
// Sufficient conditions for the diagonal estimate (the t=-1 cases in safe).
bool diagonal(I a,I e,I r) {
    return e.l>=Q/2 && mag(r)<=Q/2 && 3*mag(a)<=2*Q &&
           3*(Q-e.l+(I{0,mag(r)}*I{0,mag(a)}).h)<=Q-mag(r);
}
// Intersect strict half-planes B*y + C*z > 0 on y,z >= 0.
struct Cone {
    struct Line { Z a,b,c; };
    Line upper[140],lower[140];
    int nu=0,nl=0;
    Z lo=0,ld=1,hi=1,hd=0;
    bool cut(Z b,Z c) {
        if(b<=0 && c<=0)return false;
        if(b<0 && c*hd<hi*(-b)){ hi=c;hd=-b; }
        if(c<0 && (-c)*ld>lo*b){ lo=-c;ld=b; }
        return lo*hd<hi*ld;
    }
    // Necessary condition a*X + b*Y + c*Z > 0, with X,Y,Z nonnegative.
    // Round towards +infinity, then eliminate X by pairing lower / upper bounds.
    bool add(Z a,Z b,Z c) {
        constexpr Z scale=Q/4096;
        a=-down(-a,scale);b=-down(-b,scale);c=-down(-c,scale);
        require(abs(a)<=9*4096 && abs(b)<=6*4096 && abs(c)<=6*4096);
        if(a==0)return cut(b,c);
        if(a<0) {
            if(!cut(b,c))return false;
            for(int i=0;i<nl;i++) {
                auto [x,y,z]=lower[i];
                if(!cut(x*b-a*y,x*c-a*z))return false;
            }
            require(nu<140);
            upper[nu++]={a,b,c};
        } else {
            if(b>=0 && c>=0)return true;
            for(int i=0;i<nu;i++) {
                auto [x,y,z]=upper[i];
                if(!cut(a*y-x*b,a*z-x*c))return false;
            }
            require(nl<140);
            lower[nl++]={a,b,c};
        }
        return true;
    }
};
// Reject |A*a+B*b+C*c| > 2*h by relaxing the coefficients, keeping the
// signs of (a,b,c) up to an overall flip. X,Y,Z stand for |a|, |b|, |c|.
bool excluded(I A,I B,I C,const Row& u,const Row& v) {
    I a=u[6],b=u[7],c=v[6];
    for(int i:{1,-1})for(int j:{1,-1})for(int k:{1,-1}) {
        // Choose the signs of the three entries after an overall sign flip.
        if(min({sign(a,i).h,sign(b,j).h,sign(c,k).h})<0 &&
           min({sign(a,-i).h,sign(b,-j).h,sign(c,-k).h})<0)continue;
        Z f=sign(A,i).h,g=sign(B,j).h,h=sign(C,k).h;
        Cone P;
        if(!P.add(f-4*Q,g,h) || !P.add(f,g-2*Q,h) || !P.add(f,g,h-2*Q))continue;
        // |b|+|c| - sgn(bc)*D, and 2|a|+D.
        int s=j*k;
        Z m=s==1?mag(a):-low(a);
        if(!P.add(f+2*m,g-2*Q-2*low(c),h-2*Q) ||
           !P.add(f+2*m,g-2*Q,h-2*Q-2*low(b)))continue;
        Z n=s==1?mag(c):-low(c),p=s==1?mag(b):-low(b);
        if(!P.add(f-4*Q-2*low(a),g+2*n,h) ||
           !P.add(f-4*Q-2*low(a),g,h+2*p))continue;
        // Every signed pair d*x_l + e*y_r with l != r is a lower bound on h.
        bool possible=true;
        for(int l=0;l<6 && possible;l++)for(int r=0;r<6 && possible;r++)if(l!=r) {
            for(int d:{1,-1})for(int e:{1,-1}) {
                Z x=sign(u[l],d*i).l-sign(v[r],e*i).h;
                Z y=-sign(v[l],d*j).h, z=sign(u[r],e*k).l;
                if(!P.add(f-2*x,g-2*y,h-2*z)) possible=false;
            }
        }
        if(possible)return false;
    }
    return true;
}
// For both column choices, bound |linear form + t*(x_j - s*y_j)| by
// interval arithmetic, the diagonal estimate or the strict inequalities.
bool safe(const Row& u,const Row& v) {
    I a=u[6],b=u[7],c=v[6],d=a*a-b*c;
    Six x,y;
    Z h=fixed_lower(a,b,c,d,u,v,x,y);
    for(int s:{1,-1}) {
        I l=a+sign(c,s),r=b+sign(a,s);
        for(int j=0;j<6;j++) {
            I z=x[j]-sign(y[j],s);
            if(max(mag(l),mag(r))+mag(z)<=2*h)continue;
            for(int t:{1,-1}) {
                I p=sign(u[j],t),q=sign(v[j],t);
                if(mag(l+sign(z,t))>2*h && !(j==0 && t==-1 && diagonal(a,u[0],u[1])) &&
                   !excluded(one+p+sign(q,s),-q,sign(one-p,s),u,v)) return false;
                if(mag(r+sign(z,t))>2*h && !(j==1 && t==-1 && diagonal(a,v[1],u[1])) &&
                   !excluded(sign(one,s)+p+sign(q,s),one-q,-sign(p,s),u,v)) return false;
            }
        }
    }
    return true;
}
constexpr int limit=48;
Z passed=0,local=0,volume=0;
int deepest=0;
void prove(Box b,int depth) {
    deepest=max(deepest,depth);
    // |2 atan(p)| <= 2|p|. These boxes are covered by the small-angle lemma.
    if(!b.sheet && 40*(mag(b.p[0])+mag(b.p[2]))<=Q && 40*mag(b.p[1])<=Q) {
        local++;
        volume+=Z(1)<<(limit-depth);
        return;
    }
    Row u,v;rows(b,u,v);
    if(safe(u,v)) {
        passed++;
        volume+=Z(1)<<(limit-depth);
        return;
    }
    if(depth>=limit) {
        cerr<<"unresolved sheet="<<b.sheet<<" depth="<<depth<<" ";
        for(I p:b.p) cerr<<p.l<<".."<<p.h<<" ";
        cerr<<endl;
        exit(2);
    }
    int k=depth%3;
    Z m=(b.p[k].l+b.p[k].h)/2;
    require(b.p[k].l<m && m<b.p[k].h && 2*m==b.p[k].l+b.p[k].h);
    Box right=b;
    b.p[k].h=right.p[k].l=m;
    prove(b,depth+1);
    prove(right,depth+1);
}
#ifndef ENDPOINT_COMMON_ONLY
int main() {
    coefficients();
    for(int sheet=0;sheet<8;sheet++) {
        Z before=passed+local;
        volume=0;
        prove({{{-Q,Q},{-Q,Q},{-Q,Q}},sheet},0);
        require(volume==(Z(1)<<limit));
        cout<<"sheet "<<sheet<<" leaves="<<passed+local-before<<endl;
    }
    cout<<"PASS sheets=8 checked="<<passed<<" small_angle="<<local
        <<" total="<<passed+local<<" max_depth="<<deepest<<" unresolved=0\n";
}
#endif
