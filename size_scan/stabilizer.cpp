// Exact Bell recovery on m=2..5 qubits. Base-4 I X Y Z labels, product = XOR times phase.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>
#include <unordered_map>
#include <stdexcept>
#ifdef VECTOR512
#include <immintrin.h>
#endif
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
using namespace std;
using U16=uint16_t;
using U32=uint32_t;
using U64=uint64_t;
static inline double even3(double x,double y,double z){
    return max(abs(x+y)+z,abs(x-y)-z);
}
// Max over proper signed permutations.
static inline double best(const double *v){
    return max(max(even3(v[0],v[4], v[8]),even3(v[0],v[5],-v[7])),
           max(max(even3(v[1],v[5], v[6]),even3(v[1],v[3],-v[8])),
               max(even3(v[2],v[3], v[7]),even3(v[2],v[4],-v[6]))));
}
static inline double finish(const double *v){
    double s=best(v);
    for(int t=0;t<3;++t){
        double a=0,b=0;
        for(int j=0;j<3;j++){
            a=max(a,abs(v[9+j]+v[3*j+t]));
            b=max(b,abs(v[9+j]-v[3*j+t]));
        }
        s=max(s,(a+b)*0.5);
    }
    return s;
}
struct PairMap{int a[8],b[8];};
#ifdef VECTOR512
using V=__m512d;
static inline V hi(V a,V b){return _mm512_max_pd(a,b);}
static inline V mag(V a){return _mm512_abs_pd(a);}
static inline V flip(V a){return _mm512_sub_pd(_mm512_setzero_pd(),a);}
static inline V parity3(V x,V y,V z){
    return hi(_mm512_add_pd(mag(_mm512_add_pd(x,y)),z),
              _mm512_sub_pd(mag(_mm512_sub_pd(x,y)),z));
}
static inline V finish8(const V *v){
    V s=hi(hi(parity3(v[0],v[4],v[8]),parity3(v[0],v[5],flip(v[7]))),
        hi(hi(parity3(v[1],v[5],v[6]),parity3(v[1],v[3],flip(v[8]))),
           hi(parity3(v[2],v[3],v[7]),parity3(v[2],v[4],flip(v[6])))));
    for(int t=0;t<3;t++){
        V a=hi(mag(_mm512_add_pd(v[9],v[t])),hi(mag(_mm512_add_pd(v[10],v[3+t])),mag(_mm512_add_pd(v[11],v[6+t]))));
        V b=hi(mag(_mm512_sub_pd(v[9],v[t])),hi(mag(_mm512_sub_pd(v[10],v[3+t])),mag(_mm512_sub_pd(v[11],v[6+t]))));
        s=hi(s,_mm512_mul_pd(_mm512_add_pd(a,b),_mm512_set1_pd(.5)));
    }
    return s;
}
// Walsh butterfly: lower lanes x+y, upper lanes y-x where y is the partner.
static inline V walsh8(const double *c, const U16 *ix){
    V x=_mm512_i32gather_pd(_mm256_cvtepu16_epi32(_mm_loadu_si128((const __m128i*)ix)),c,8);
    V y=_mm512_permute_pd(x,0x55);
    x=_mm512_mask_sub_pd(_mm512_add_pd(y,x),0xaa,y,x);
    y=_mm512_shuffle_f64x2(x,x,0xb1);
    x=_mm512_mask_sub_pd(_mm512_add_pd(y,x),0xcc,y,x);
    y=_mm512_shuffle_f64x2(x,x,0x4e);
    return _mm512_mask_sub_pd(_mm512_add_pd(y,x),0xf0,y,x);
}
#endif
struct Solver {
    int m,D,k;
    vector<uint8_t> phase;
    vector<array<U16,3>> fixed;
    // Commuting generators in reduced echelon form, ordered by highest bit.
    int g[4]={},piv[4]={};
    unordered_map<U64,U32> ids[5];
    U32 counts[5]={};
    vector<U32> edges[5];
    PairMap perms[5][128]={};
    vector<U16> logical;
    int ph(int p,int q)const{return phase[p*D+q];}
    explicit Solver(int n):m(n),D(1<<(2*n)),k(n-1),phase(D*D){
        const int single[4][4]={{0,0,0,0},{0,0,1,3},{0,3,0,1},{0,1,3,0}};
        for(int p=0;p<D;p++) for(int q=0;q<D;q++){
            int z=0;
            for(int i=0;i<m;i++) z+=single[(p>>(2*i))&3][(q>>(2*i))&3];
            phase[p*D+q]=z&3;
            if(p && p<q && q<(p^q) && (z&1))
                fixed.push_back({U16(p),U16((p^q)+(z%4==1?D:0)),U16(q)});
        }
        for(int r=1;r<=k;r++){
            const int h=1<<(r-1);
            for(int d=1;d<2*h;d++)for(int flip=0;flip<h;flip++){
                int bit=d&-d;
                PairMap &w=perms[r][8*d+flip];
                for(int a=0;a<h;a++){
                    int x=a^flip;
                    w.a[a]=(x&(bit-1))|((x&~(bit-1))<<1);
                    w.b[a]=w.a[a]^d;
                }
            }
        }
        // Count of isotropic subspaces of rank r in F_2^(2m).
        for(int r=0;r<=k;r++){
            U64 num=1,den=1;
            for(int i=0;i<r;i++){num*=((1ull<<(2*(m-i)))-1);den*=((1ull<<(r-i))-1);}
            size_t count=size_t(num/den);
            if(r<k)ids[r].reserve(count);
            else logical.reserve(count*4*(1<<k));
            edges[r].reserve(count*((1<<r)-1));
            enumerate(0,r,0,0);
            if(counts[r]!=count)throw runtime_error("subspace count");
            if(r){ids[r-1].clear();ids[r-1].rehash(0);}
        }
        if(fixed.size()!=size_t((D-1)*D/12))throw runtime_error("fixed count");
    }
    void enumerate(int r,int target,int mask,U64 id){
        if(r==target){
            if(r<k)ids[r].emplace(id,counts[r]);
            counts[r]++;
            // All hyperplanes. Delete the lowest row l in d and XOR it into each
            // other selected row. Correct signs of products of commuting Paulis.
            for(int d=1;d<(1<<r);d++){
                int l=0;while(!(d>>l&1))l++;
                int flip=0,b=0;U64 parent=0;
                for(int i=0;i<r;i++)if(i!=l){
                    int q=g[i];
                    if(d>>i&1){flip|=(ph(q,g[l])>>1)<<b;q^=g[l];}
                    parent|=U64(q)<<(10*b++);
                }
                edges[r].push_back((ids[r-1].at(parent)<<7)|(8*d+flip));
            }
            if(r==k)make_logical(mask);
            return;
        }
        int cap=1<<(2*m-target+r+1);
        for(int p=r?2*piv[r-1]:1;p<cap;p++){
            if(p&mask)continue;
            bool ok=true;
            for(int i=0;i<r;i++)if(ph(p,g[i])&1){ok=false;break;}
            if(!ok)continue;
            int h=1;while(h*2<=p)h*=2;
            piv[r]=h;g[r]=p;
            enumerate(r+1,target,mask|h,id|(U64(p)<<(10*r)));
        }
    }
    void make_logical(int mask){
        // Zero pivot bits give canonical representatives modulo the stabilizer.
        int x=0,z=0;
        for(int p=1;p<D;p++){
            if(p&mask)continue;
            bool ok=true;
            for(int i=0;i<k;i++)if(ph(p,g[i])&1){ok=false;break;}
            if(!ok)continue;
            if(!x)x=p;
            else if(ph(x,p)&1){z=p;break;}
        }
        if(!z)throw runtime_error("missing logical qubit");
        int L[4]={x,x^z,z,0};
        for(int t=0;t<4;t++){
            size_t s=logical.size();
            logical.push_back(U16(L[t]+((t==1 && ph(x,z)==1)?D:0)));
            for(int i=0;i<k;i++){
                for(int j=0;j<(1<<i);j++){
                    int a=logical[s+j],q=a&(D-1);
                    logical.push_back(U16(a^g[i]^((ph(q,g[i])>>1)*D)));
                }
            }
        }
    }
    double fixed_score(const double *c)const{
        double f=0;
        for(auto &p:fixed){
            double v[9];
            for(int a=0;a<3;a++)for(int t=0;t<3;t++)v[3*a+t]=c[2*D*a+p[t]];
            f=max(f,best(v));
        }
        return .25*(1+f);
    }
    void scalar_leaf(const double *c,const U16 *ix,double *out)const{
        const int w=1<<k;
        double v[16][12];
        for(int t=0;t<4;t++)for(int a=0;a<3;a++){
            double x[16];
            for(int s=0;s<w;s++)x[s]=c[2*D*a+ix[t*w+s]];
            for(int h=1;h<w;h*=2)for(int b=0;b<w;b+=2*h)for(int j=b;j<b+h;j++){
                double y=x[j],z=x[j+h];x[j]=y+z;x[j+h]=y-z;
            }
            for(int s=0;s<w;s++)v[s][t==3?9+a:3*a+t]=x[s];
        }
        for(int s=0;s<w;s++)out[s]=finish(v[s]);
    }
    void reduce(int r,U32 group,const double *scores,double *parent)const{
        int w=1<<r;
        const U32* e=edges[r].data()+group*(w-1);
        for(int i=0;i<w-1;i++){
            double *p=parent+size_t(e[i]>>7)*(w/2);
            const PairMap &map=perms[r][e[i]&127];
            for(int j=0;j<w/2;j++)p[j]=max(p[j],scores[map.a[j]]+scores[map.b[j]]);
        }
    }
#ifdef VECTOR512
    template<int w>
    void vector_leaf(const double *c,U32 group,double *parent)const{
        const U16 *ix=logical.data()+group*4*w;
        V v[12],u[12];
        for(int t=0;t<4;t++)for(int a=0;a<3;a++){
            int j=t==3?9+a:3*a+t;
            V x=walsh8(c+2*D*a,ix+t*w);
            if constexpr(w==16){
                V y=walsh8(c+2*D*a,ix+t*w+8);
                v[j]=_mm512_add_pd(x,y);u[j]=_mm512_sub_pd(x,y);
            }else v[j]=x;
        }
        V lo=finish8(v);
        if constexpr(w==16){
            V hiVal=finish8(u);
            const U32* e=edges[4].data()+group*15;
            for(int i=0;i<15;i++){
                double *p=parent+size_t(e[i]>>7)*8;
                const PairMap &map=perms[4][e[i]&127];
                V a=_mm512_permutex2var_pd(lo,_mm512_cvtepi32_epi64(_mm256_loadu_si256((const __m256i*)map.a)),hiVal);
                V b=_mm512_permutex2var_pd(lo,_mm512_cvtepi32_epi64(_mm256_loadu_si256((const __m256i*)map.b)),hiVal);
                _mm512_storeu_pd(p,hi(_mm512_loadu_pd(p),_mm512_add_pd(a,b)));
            }
        }else{
            double val[8];_mm512_storeu_pd(val,lo);
            reduce(3,group,val,parent);
        }
    }
#endif
    double adaptive_score(const double *c,bool fast)const{
        vector<double> prev;
        for(int r=k;r>=1;r--){
            int w=1<<r;
            vector<double> values(size_t(counts[r-1])*(w/2),0.);
            for(U32 i=0;i<counts[r];i++){
                if(r!=k){reduce(r,i,prev.data()+i*w,values.data());continue;}
#ifdef VECTOR512
                if(fast && w==16){vector_leaf<16>(c,i,values.data());continue;}
                if(fast && w==8){vector_leaf<8>(c,i,values.data());continue;}
#endif
                double val[16];
                scalar_leaf(c,logical.data()+i*4*w,val);
                reduce(r,i,val,values.data());
            }
            values.swap(prev);
        }
        // Walsh values omit the 1/2^k projector normalization.
        return .25*(1+prev[0]/(1<<k));
    }
};
API void* make_solver(int m,U32* counts){
    if(m<2||m>5)return nullptr;
    try{
        Solver *s=new Solver(m);
        copy(s->counts,s->counts+m,counts);
        return s;
    }catch(...){return nullptr;}
}
API void free_solver(void *ptr){delete (Solver*)ptr;}
API void solve(void *ptr,int n,const double *inputs,double *out,int fast){
    const Solver &s=*(Solver*)ptr;
    const int d=s.D;
    vector<double> c(6*d);
    for(int i=0;i<n;i++,inputs+=3*d,out+=2){
        for(int a=0;a<3;a++)for(int p=0;p<d;p++){
            double v=inputs[a*d+p];
            c[2*d*a+p]=v;c[2*d*a+d+p]=-v;
        }
        out[0]=s.fixed_score(c.data());
        out[1]=s.adaptive_score(c.data(),fast!=0);
    }
}

