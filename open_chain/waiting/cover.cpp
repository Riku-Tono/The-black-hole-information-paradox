// Dyadic cover from time 1 up to the first unresolved interval.
// All operations including interpolation and time stepping are integer.
#include <cstdint>
#include <iostream>
#include <algorithm>
#include <cstdlib>
#ifdef _MSC_VER
#include <intrin.h>
#endif
using namespace std;
using Z=int64_t;
using U=uint64_t;
constexpr int bits=58, bottom=-30, top=22;
constexpr Z Q=Z(1)<<bits, tolerance=65536;
void require(bool ok){if(!ok){cerr<<"invalid input or no stopping interval\n";exit(2);}}

// Signed 128-bit accumulator, floor on return.
struct Acc {
#ifdef _MSC_VER
    U lo=0;
    Z hi=0;
    void add(Z x,Z y) {
        Z h;
        U l=U(_mul128(x,y,&h));
        lo+=l; hi+=h+Z(lo<l);
    }
    Z result() const { return Z(__shiftright128(lo,U(hi),bits)); }
#else
    __int128 sum=0;
    void add(Z x,Z y) { sum+=(__int128)x*y; }
    Z result() const { return Z(sum>>bits); }
#endif
};
inline Z mul(Z x,Z y) { Acc s; s.add(x,y); return s.result(); }

template<int D> struct Run {
    static constexpr int m=D-2;
    struct Point {
        Z u[D],x[m],y[m],h[6],G;
        int px,py;
        void score() {
            Z a=u[m], b=u[m+1], c=u[m-1]-b, det=mul(a,a)-mul(b,c);
            h[0]=2*a+det; h[1]=-2*a+det;
            h[2]=b-c+det; h[3]=c-b+det;
            h[4]=b+c-det; h[5]=-b-c-det;
            Z plus=0,minus=0;
            px=py=0;
            for(int j=0;j<m;j++){
                Z v=(j?u[j-1]:0)-u[j+1];
                x[j]=mul(a,u[j])-mul(b,v);
                y[j]=mul(c,u[j])-mul(a,v);
                plus=max(plus,abs(x[j]-y[j]));
                minus=max(minus,abs(x[j]+y[j]));
                if(abs(x[j])>abs(x[px]))px=j;
                if(abs(y[j])>abs(y[py]))py=j;
            }
            G=max(max(abs(a+c),abs(b+a))+plus, max(abs(a-c),abs(b-a))+minus);
            if(px==py) {
                int k=px==0?1:0, l=k;
                for(int j=0;j<m;j++) if(j!=px) {
                    if(abs(x[j])>abs(x[k])) k=j;
                    if(abs(y[j])>abs(y[l])) l=j;
                }
                if(abs(x[k])+abs(y[py])>abs(x[px])+abs(y[l]))px=k;
                else py=l;
            }
        }
        Z H() const { return max(*max_element(h,h+6),abs(x[px])+abs(y[py])); }
    };
    Z power[top-bottom+1][D][D]; // transposed
    U leaves=0;
    void load() {
        for(auto& w:power) for(auto& col:w) for(Z& x:col){
            Z z; cin>>z; require(bool(cin) && z>=-Q-1 && z<=Q+1); x=z;
        }
    }
    void advance(const Point& l,int p,Point& z) const {
        for(int j=0;j<D;j++) {
            Acc s;
            for(int k=0;k<D;k++) s.add(l.u[k],power[p-bottom][j][k]);
            z.u[j]=s.result();
        }
        z.score();
    }
    // Both endpoints must pass with the SAME signed fixed circuit.
    static bool pair_bound(const Point& l,const Point& r,Z margin) {
        int k=l.px,j=l.py;
        if(2*(abs(l.x[k])+abs(l.y[j]))-l.G<=margin) return false;
        Z x=l.x[k]>=0?r.x[k]:-r.x[k];
        Z y=l.y[j]>=0?r.y[j]:-r.y[j];
        return 2*(x+y)-r.G>margin;
    }
    bool visit(const Point& l,const Point& r,int p,U index) {
        if(p<=0) {
            // length 2^p. Uniform interpolation bound 32*length^2/8.
            Z margin=tolerance+((4*Q)>>(-2*p));
            for(int j=0;j<6;j++) {
                if(2*l.h[j]-l.G>margin && 2*r.h[j]-r.G>margin) {++leaves;return true;}
            }
            if(pair_bound(l,r,margin) || pair_bound(r,l,margin)) {++leaves;return true;}
        }
        if(p==bottom || l.G-2*l.H()>tolerance) {
            cout<<"STOP "<<D/2<<" "<<index<<" "<<p<<" "<<leaves
                <<" "<<2*l.H()-l.G<<" "<<2*r.H()-r.G<<endl;
            return false;
        }
        Point mid;
        advance(l,p-1,mid);
        return visit(l,mid,p-1,2*index) && visit(mid,r,p-1,2*index+1);
    }
    void run() {
        load();
        Point l,r;
        for(int i=0;i<D;i++) l.u[i]=power[-bottom][i][0];
        l.score();
        for(int p=0;p<top;p++) {
            for(int i=0;i<D;i++)r.u[i]=power[p+1-bottom][i][0];
            r.score();
            if(!visit(l,r,p,1))return;
            l=r;
        }
        require(false);
    }
};
int main(){
    ios::sync_with_stdio(false);
    int n;
    while(cin>>n){
        if(n==5) Run<10>().run();
        else if(n==6) Run<12>().run();
        else if(n==7) Run<14>().run();
        else if(n==8) Run<16>().run();
        else require(false);
    }
}
