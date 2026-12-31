// Test the actual 6-qubit kernels against scalar sums. No production tables needed.
#include "compact.cpp"
#include <cassert>
#include <random>
#include <array>
using namespace std;
static mt19937 randomizer(24681357);
template<int R> void check_group(const DP &s, U mask, const Info &a, W g, U index){
    assert(a.id(g)==a.offset+index);
    assert((g>>(12*R))==0);
    for(int i=0;i<R;i++){
        U p=entry(g,i);
        assert(bit1(p)==a.p[i]);
        assert((p&mask)==(1u<<a.p[i]));
        for(int j=0;j<R;j++) assert(!(s.phase(p,entry(g,j))&1));
    }
    for(int i=0;i<2*s.n-2*R;i++){
        U p=s.basis<R>(a,g,i);
        assert(bit1(p)==a.f[i] && !(p&mask));
        for(int j=0;j<R;j++) assert(!(s.phase(p,entry(g,j))&1));
        for(int j=0;j<2*s.n-2*R;j++){
            U q=s.basis<R>(a,g,j);
            assert((s.phase(p,q)&1)==(i+j==2*s.n-2*R-1));
        }
    }
}
static double rotprep(const double (&v)[4][3]){
    double best=0;
    int p[3]={0,1,2};
    do{
        int parity=(p[0]>p[1])+(p[1]>p[2])+(p[0]>p[2]);
        for(int b=0;b<8;b++)if(!((parity+__popcnt(b))&1)){
            double z=0;
            for(int i=0;i<3;i++)z+=(b&(1<<i)?-1:1)*v[p[i]][i];
            best=max(best,z);
        }
    }while(next_permutation(p,p+3));
    for(int t=0;t<3;t++){
        double f=0;
        for(int u=0;u<2;u++){
            double z=0;
            for(int j=0;j<3;j++)z=max(z,abs(v[3][j]+(u?1:-1)*v[t][j]));
            f+=z/2;
        }
        best=max(best,f);
    }
    return best;
}
static void check_leaf(DP &s, const Info &a,W g){
    S scores[32];s.leaf<5>(a,g,scores);
    U x=s.basis<5>(a,g,0),z=s.basis<5>(a,g,1);
    U L[4]={x,x^z,z,0};
    for(int b=0;b<32;b++){
        double v[4][3]={};
        for(int t=0;t<4;t++)for(int w=0;w<32;w++){
            U p=L[t];int h=2*__popcnt(b&w)+(t==1?1+s.phase(x,z):0);
            for(int i=0;i<5;i++)if(w>>i&1){
                U q=entry(g,i);h+=s.phase(p,q);p^=q;
            }
            assert(!(h&1));
            for(int j=0;j<3;j++)v[t][j]+=(h&2?-1:1)*s.c[2*s.D*j+p];
        }
        // Dyadic inputs make every addition in either implementation exact.
        double r=rotprep(v)*s.scale;
        assert(scores[b]==nearbyint(r));
    }
}
static void check_level(DP &s,U mask,const Info &a,W g){
    // Local test mapping places the 15 children into consecutive slots by
    // the 4-bit extension label, and the 15 parents by their deleted column.
    S children[15][32],out[15][8]={},wanted[15][8]={};
    for(auto &c:children)for(auto &x:c)x=randomizer()&65535;
    Info high[4],lowg[4];
    W keep=0;
    for(int i=0;i<4;i++){
        int bit=a.f[i],loc=__popcnt(mask&((1u<<bit)-1));
        Info &h=s.tbl[mask|(1u<<bit)];high[i]=h;
        h.mask=keep<<(loc*12);h.offset=(1u<<i)-1;
        keep|=1ull<<bit;
        Info &l=s.tbl[mask^(1u<<a.p[i])];lowg[i]=l;
        l.mask=0;l.offset=16-(16>>i);
        for(int j=i;j<3;j++)l.mask|=1ull<<(j*12+a.p[i]);
    }
    s.level<4>(a,mask,g,&children[0][0],&out[0][0]);
    U best[16]={};
    for(int b=1;b<=15;b++){
        U q=0;
        for(int i=0;i<4;i++)if(b>>i&1)q^=s.basis<4>(a,g,i);
        U p=bit1(q);int l=__popcnt(mask&((1u<<p)-1));
        U sums[16]={};
        for(int y=0;y<32;y++){
            U x=0;
            for(int i=0;i<4;i++){
                U t=entry(g,i);U b0=(y>>(i+(i>=l)))&1;
                if(t>>p&1)b0^=((y>>l)&1)^(s.phase(t,q)>>1);
                x|=b0<<i;
            }
            sums[x]+=children[b-1][y];
        }
        for(int x=0;x<16;x++)best[x]=max(best[x],(sums[x]+1)/2);
    }
    for(int d=1;d<16;d++){
        U l=bit0(d),row=16-(16>>l)+(d>>(l+1)),sums[8]={};
        for(int x=0;x<16;x++){
            U z=0;
            for(U i=0;i<4;i++)if(i!=l){
                U b=(x>>i)&1;
                if(d>>i&1)b^=((x>>l)&1)^(s.phase(entry(g,i),entry(g,l))>>1);
                z|=b<<(i-(i>l));
            }
            sums[z]+=best[x];
        }
        for(int j=0;j<8;j++)wanted[row][j]=(sums[j]+1)/2;
    }
    for(int i=0;i<4;i++){
        s.tbl[mask|(1u<<a.f[i])]=high[i];s.tbl[mask^(1u<<a.p[i])]=lowg[i];
    }
    assert(!memcmp(out,wanted,sizeof(out)));
}
int main(){
    DP s(6,1,16384);
    const U counts[]={1,4095,1396395,50868675,213648435,103378275};
    for(int i=0;i<=5;i++)assert(s.cnt[i]==counts[i]);
    for(int j=0;j<3;j++)for(int i=0;i<s.D;i++){
        float x=(int(randomizer()%1025)-512)/32768.f;
        s.c[2*s.D*j+i]=x;s.c[(2*j+1)*s.D+i]=-x;
    }
    int groups=0,leaves=0,levels=0;
    for(U mask=1;mask<4096;mask++){
        const Info &a=s.tbl[mask];
        if(!a.count)continue;
        for(U idx:{0u,a.count-1,U(randomizer()%a.count)}){
            groups++;
            switch(__popcnt(mask)){
                case 1: check_group<1>(s,mask,a,s.form<1>(a,idx),idx);break;
                case 2: check_group<2>(s,mask,a,s.form<2>(a,idx),idx);break;
                case 3: check_group<3>(s,mask,a,s.form<3>(a,idx),idx);break;
                case 4: {
                    W g=s.form<4>(a,idx);check_group<4>(s,mask,a,g,idx);
                    check_level(s,mask,a,g);levels++;break;
                }
                case 5: {
                    W g=s.form<5>(a,idx);check_group<5>(s,mask,a,g,idx);
                    check_leaf(s,a,g);leaves++;break;
                }
            }
        }
    }
    assert(!s.bad);
    printf("PASS groups=%d leaf_scores=%d middle_outputs=%d\n",groups,leaves*32,levels*120);
    return 0;
}
