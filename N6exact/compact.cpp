// Exhaustive adaptive decoder, all early partners, up to m=6.
// /arch:AVX512. Rank-5 leaves and rank-3 winners stored as 16-bit fixed point.
// The order of binary coordinates is X_0 ... X_{m-1} Y_{m-1} ... Y_0,
// so that coordinates a,b pair iff a+b=2*m-1. Highest set bit is a pivot.
#include <immintrin.h>
#include <algorithm>
#include <cstdint>
#include <vector>
#include <cmath>
#include <cstdio>
#include <chrono>
#include <thread>
#include <atomic>
using namespace std;
using U=uint32_t; using W=uint64_t; using S=uint16_t;
static constexpr int B=12; static constexpr W column=0x1001001001001ull;
static inline W low(int k){return (1ull<<k)-1;}
static inline int bit0(U x){return _tzcnt_u32(x);}
static inline int bit1(U x){return 31-_lzcnt_u32(x);}
static inline U entry(W g,int j){return (g>>(B*j))&4095;}
static inline U insert0(U g,int j){return g+(g&~((1u<<j)-1));}
static inline W spread(U g){return _pdep_u64(g,column);}
static inline U extract(W g,int t){return U(_pext_u64(g,column<<t));}
static inline U norm(int x){return x<0?-x:x;}
using V=__m512;
static inline V hi(V x,V y){return _mm512_max_ps(x,y);}
static inline V mag(V x){return _mm512_abs_ps(x);}
static inline V neg(V x){return _mm512_sub_ps(_mm512_setzero_ps(),x);}
static inline V add(V x,V y){return _mm512_add_ps(x,y);}
static inline V sub(V x,V y){return _mm512_sub_ps(x,y);}
static inline V even3(V x,V y,V z){return hi(add(mag(add(x,y)),z),sub(mag(sub(x,y)),z));}
static inline V finish(const V *v){
    V s=hi(hi(even3(v[0],v[4],v[8]),even3(v[0],v[5],neg(v[7]))),
       hi(hi(even3(v[1],v[5],v[6]),even3(v[1],v[3],neg(v[8]))),
          hi(even3(v[2],v[3],v[7]),even3(v[2],v[4],neg(v[6])))));
    for(int t=0;t<3;t++){
        V a=hi(mag(add(v[9],v[t])),hi(mag(add(v[10],v[3+t])),mag(add(v[11],v[6+t]))));
        V b=hi(mag(sub(v[9],v[t])),hi(mag(sub(v[10],v[3+t])),mag(sub(v[11],v[6+t]))));
        s=hi(s,_mm512_mul_ps(add(a,b),_mm512_set1_ps(.5f)));
    }
    return s;
}
static inline V walsh(const float *c, __m512i ix){
    V x=_mm512_i32gather_ps(ix,c,4);
    V y=_mm512_permute_ps(x,0xb1);
    x=_mm512_mask_sub_ps(add(y,x),0xaaaa,y,x);
    y=_mm512_permute_ps(x,0x4e);
    x=_mm512_mask_sub_ps(add(y,x),0xcccc,y,x);
    y=_mm512_shuffle_f32x4(x,x,0xb1);
    x=_mm512_mask_sub_ps(add(y,x),0xf0f0,y,x);
    y=_mm512_shuffle_f32x4(x,x,0x4e);
    return _mm512_mask_sub_ps(add(y,x),0xff00,y,x);
}
struct Info{
    W mask=0,piv=0;
    U offset=0,count=0;
    int p[6]={},f[12]={};
    int opposite[6]={};
    U id(W g) const {return offset+U(_pext_u64(g,mask));}
};
struct Chunk {U pivots,lo,hi;};
struct DP{
    int n,D,k,T,sign;
    float scale;
    vector<Info> tbl;
    vector<Chunk> work[6];
    U cnt[6]={};
    vector<int> rev,idx;
    vector<unsigned char> ph;
    vector<float> c;
    alignas(64) S perm[32][16][32]={};
    atomic<bool> bad{false};
    chrono::steady_clock::time_point base=chrono::steady_clock::now();
    double sec(){return chrono::duration<double>(chrono::steady_clock::now()-base).count();}
    explicit DP(int m,int threads,float sc):n(m),D(1<<(2*m)),k(m-1),T(threads),sign(D),scale(sc),tbl(D),rev(D),idx(D),ph(D*D),c(D*6){
        for(int i=0;i<D;i++)for(int j=0;j<2*n;j++)if(i>>j&1){
            rev[i]|=1<<(2*n-1-j);
            idx[i]|=1<<(j<n?2*j:2*(2*n-1-j)+1);
        }
        const int single[4][4]={{0,0,0,0},{0,0,1,3},{0,3,0,1},{0,1,3,0}};
        for(int i=0;i<D;i++)for(int j=0;j<D;j++){
            int q=0;
            for(int z=0;z<n;z++)q+=single[(idx[i]>>(2*z))&3][(idx[j]>>(2*z))&3];
            ph[i*D+j]=q&3;
        }
        for(U mask=0;mask<U(D);mask++){
            int r=__popcnt(mask);
            if((rev[mask]&mask)||r>k)continue;
            Info &a=tbl[mask]; U prev=0;
            for(int i=0;i<r;i++){
                int p=a.p[i]=bit0(mask^prev);
                a.opposite[i]=2*n-1-p;
                a.piv|=1ull<<(p+B*i);
                a.mask|=(low(p)&~W(mask|rev[prev]))<<(B*i);
                prev|=1u<<p;
            }
            U freebits=(D-1)^mask^rev[mask];
            for(int t=0;freebits;t++,freebits&=freebits-1)a.f[t]=bit0(freebits);
            a.offset=cnt[r];a.count=1u<<__popcnt64(a.mask);cnt[r]+=a.count;
            for(U q=0;q<a.count;q+=8192)work[r].push_back({mask,q,min(q+8192,a.count)});
        }
        for(int d=1;d<32;d++)for(int flip=0;flip<16;flip++){
            int l=bit0(d);
            for(int b=0;b<16;b++){
                int t=insert0(b^flip,l);
                perm[d][flip][b]=S(t);
                perm[d][flip][16+b]=S(t^d);
            }
        }
    }
    inline int phase(U p,U q)const{return ph[(p&(D-1))*D+(q&(D-1))];}
    template<int R> inline W form(const Info &a,U index)const{
        W g=a.piv|_pdep_u64(index,a.mask);
        for(int j=0;j<R;j++){
            U q=entry(g,j);
            for(int i=j+1;i<R;i++){
                U p=entry(g,i);
                W bit=__popcnt(rev[q]&p)&1;
                g|=bit<<(B*i+a.opposite[j]);
            }
        }
        return g;
    }
    template<int R> inline U basis(const Info &a,W g,int j)const{
        int t=a.f[j];
        U x=1u<<t;
        U v=extract(g,2*n-1-t);
        for(int b=0;b<R;b++)x|=((v>>b)&1)<<a.opposite[b];
        return x;
    }
    template<int R> inline void leaf(const Info &a,W g,S *dst){
        constexpr int L=1<<R;
        U x=basis<R>(a,g,0),z=basis<R>(a,g,1);
        U h[4]={x,x^z^((phase(x,z)==1)?sign:0),z,0};
        V lo[12],up[12];
        for(int t=0;t<4;t++){
            alignas(64) int ix[32]={};
            ix[0]=h[t];
            for(int i=0;i<R;i++){
                U p=entry(g,i);
                const auto *pht=ph.data()+p*D;
                for(int j=0;j<(1<<i);j++){
                    int q=ix[j];ix[j+(1<<i)]=q^p^((pht[q&(D-1)]>>1)*sign);
                }
            }
            __m512i ix0=_mm512_load_si512(ix);
            __m512i ix1=_mm512_load_si512(ix+16);
            for(int b=0;b<3;b++){
                int j=(t==3?9+b:3*b+t);
                const float *ptr=c.data()+2*D*b;
                V y=walsh(ptr,ix0);
                if constexpr(R==5){
                    V z0=walsh(ptr,ix1);
                    lo[j]=add(y,z0);up[j]=sub(y,z0);
                }else lo[j]=y;
            }
        }
        alignas(64) S scores[32];
        for(int i=0;i<(R==5?2:1);i++){
            V v=_mm512_mul_ps(finish(i?up:lo),_mm512_set1_ps(scale));
            if(_mm512_cmp_ps_mask(v,_mm512_set1_ps(65534.f),_CMP_GT_OQ))bad=true;
            _mm256_store_si256((__m256i*)(scores+16*i),_mm512_cvtusepi32_epi16(_mm512_cvtps_epi32(v)));
        }
        memcpy(dst,scores,L*sizeof(S));
    }
    template<int R> inline void level(const Info &a,U mask,W g,const S *child,S *parent){
        constexpr int L=1<<R;
        // The 15 commuting extensions come from the nonzero quotient vectors.
        U b[16]={};
        for(int i=0;i<4;i++){
            U v=basis<R>(a,g,i);
            for(int j=0;j<(1<<i);j++)b[j+(1<<i)]=v^b[j];
        }
        alignas(32) S val[16]={};
        __m256i best=_mm256_setzero_si256();
        for(int j=1;j<=15;j++){
            U q=b[j]; int p=bit1(q),l=__popcnt(mask&((1u<<p)-1));
            U w=extract(g,p);
            W h=g^(spread(w)*q);
            W t=low(B*l);
            h=(h&t)|((h&~t)<<B)|(W(q)<<(B*l));
            U group=tbl[mask|(1<<p)].id(h);
            const S *ptr=child+size_t(group)*2*L;
            U flip=0;
            for(U bits=w;bits;bits&=bits-1){
                int i=bit0(bits);flip|=(phase(q,entry(g,i))>>1)<<i;
            }
            U d=insert0(w,l)|(1u<<l);
            if constexpr(R==4){
                __m512i permuted=_mm512_permutexvar_epi16(_mm512_load_si512(perm[d][flip]),_mm512_loadu_si512(ptr));
                best=_mm256_max_epu16(best,_mm256_avg_epu16(_mm512_castsi512_si256(permuted),_mm512_extracti64x4_epi64(permuted,1)));
            }else{
                for(int t=0;t<L;t++){
                    int i=perm[d][flip][t];val[t]=max(val[t],S((ptr[i]+ptr[i^d]+1)/2));
                }
            }
        }
        if constexpr(R==4)_mm256_store_si256((__m256i*)val,best);
        reduce<R>(a,mask,g,val,parent);
    }
    template<int R> inline void reduce(const Info &a,U mask,W g,const S *val,S *parent){
        constexpr int L=1<<R;
        for(int l=0;l<R;l++){
            U q=entry(g,l),fl=0;
            for(int i=l+1;i<R;i++)fl|=(phase(q,entry(g,i))>>1)<<i;
            U reduced=mask^(1u<<a.p[l]);
            W sm=low(B*l),h=(g&sm)|((g>>B)&~sm);
            for(int e=0;e<(L>>(l+1));e++){
                U extra=e<<l, d=(1+2*e)<<l;
                U flip=(fl>>1)&extra;
                W key=h^(spread(extra)*q);
                S* out=parent+size_t(tbl[reduced].id(key))*(L/2);
                if constexpr(R==4){
                    __m128i lo=_mm_load_si128((__m128i*)perm[d][flip]);
                    __m128i up=_mm_load_si128((__m128i*)(perm[d][flip]+16));
                    __m256i v=_mm256_permutexvar_epi16(_mm256_set_m128i(up,lo),_mm256_load_si256((const __m256i*)val));
                    __m128i s=_mm_avg_epu16(_mm256_castsi256_si128(v),_mm256_extracti128_si256(v,1));
                    _mm_storeu_si128((__m128i*)out,_mm_max_epu16(_mm_loadu_si128((__m128i*)out),s));
                }else{
                    for(int t=0;t<L/2;t++){
                        U x=perm[d][flip][t];
                        out[t]=max(out[t],S((val[x]+val[x^d]+1)/2));
                    }
                }
            }
        }
    }
    template<int R,int mode> void pass(const S* child,S* parent,size_t stride){
        atomic<U> next{0};
        auto run=[&](int tid){
            S* dst=parent+stride*tid;
            for(;;){
                U q=next++;
                if(q>=work[R].size())return;
                const Chunk &chunk=work[R][q]; const Info &a=tbl[chunk.pivots];
                for(U index=chunk.lo;index<chunk.hi;index++){
                    W g=form<R>(a,index);
                    if constexpr(mode==0)leaf<R>(a,g,dst+(size_t(a.offset+index)<<R));
                    if constexpr(mode==1)level<R>(a,chunk.pivots,g,child,dst);
                    if constexpr(mode==2)reduce<R>(a,chunk.pivots,g,child+(size_t(a.offset+index)<<R),dst);
                }
            }
        };
        vector<thread> threads;
        for(int i=1;i<T;i++)threads.emplace_back(run,i);
        run(0);
        for(auto &t:threads)t.join();
        if(stride)for(int i=1;i<T;i++)for(size_t j=0;j<stride;j++)parent[j]=max(parent[j],parent[j+stride*i]);
    }
    template<int R> double solve(){
        vector<S> leaves(size_t(cnt[R])<<R);
        pass<R,0>(nullptr,leaves.data(),0);
        printf(" m=%d leaves %.2fs",n,sec());fflush(stdout);
        if(bad){printf(" overflow\n");fflush(stdout);return -1.;}
        size_t stride=(size_t(cnt[R-2])<<(R-2));
        vector<S> prev(stride*T);
        pass<R-1,1>(leaves.data(),prev.data(),stride);
        vector<S>().swap(leaves);
        printf(" mid %.2fs",sec());fflush(stdout);
        for(int i=R-2;i>0;i--){
            size_t sz=size_t(cnt[i-1])<<(i-1);
            vector<S> tmp(sz*T);
            if(i==3)pass<3,2>(prev.data(),tmp.data(),sz);
            if(i==2)pass<2,2>(prev.data(),tmp.data(),sz);
            if(i==1)pass<1,2>(prev.data(),tmp.data(),sz);
            prev.swap(tmp);
        }
        printf(" done %.2fs\n",sec());fflush(stdout);
        return .25+prev[0]/(4.*scale);
    }
    double run(const double *input){
        base=chrono::steady_clock::now();bad=false;
        for(int i=0;i<3;i++)for(int j=0;j<D;j++){
            float x=float(input[i*D+idx[j]]);
            c[i*2*D+j]=x;c[i*2*D+j+D]=-x;
        }
        return n==6?solve<5>():n==5?solve<4>():solve<3>();
    }
};
extern "C" __declspec(dllexport) int dp6(int n,int t,float scale,const double *in,double *out,int count){
    if(n<4||n>6||t<1||t>3)return 1;
    try{
        DP s(n,t,scale);
        for(int i=0;i<count;i++){
            out[i]=s.run(in+size_t(3*s.D)*i);
            if(out[i]<0)return 2;
        }
        return 0;
    }catch(...){return 3;}
}

