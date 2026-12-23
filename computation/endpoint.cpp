// Gardner 14. Ada Folio, Pan Arabica Systems.
// Exact all-size extension search. See PROOF.md. GCC C++17.
// Usage: endpoint side [cap first last]   (inclusive, zero-based root indices)
// Without the bracketed arguments read queries: cap a b permit-list ... -1
// a,b must be canonical. The permit-list restricts additions only.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <tuple>
#include <vector>
#if defined(__AVX512VPOPCNTDQ__) && defined(__AVX512VL__) && !defined(SCALAR)
#include <immintrin.h>
#define FAST
#endif
using namespace std;
using U=unsigned long long;
using B=U __attribute__((vector_size(32)));
static_assert(sizeof(U)==8 && sizeof(unsigned)==4);
int pop(B b){
#ifdef FAST
    auto t=_mm256_popcnt_epi64((__m256i)b);
    auto u=_mm_add_epi64(_mm256_castsi256_si128(t),_mm256_extracti128_si256(t,1));
    return _mm_cvtsi128_si32(u)+_mm_extract_epi32(u,2);
#else
    return __builtin_popcountll(b[0])+__builtin_popcountll(b[1])
         + __builtin_popcountll(b[2])+__builtin_popcountll(b[3]);
#endif
}
B bit[196],line[196][196],board;
int n,N;
using Key=tuple<int,int,int>;
Key key[196][196];
vector<Key> roots;
vector<B> longLines;
int lineID[196][196];
vector<int> incident[196];

int rotate90(int p){return n-1-p/n+n*(p%n);}
int reflect(int p){return n*(n-1-p/n)+p%n;}
void init(){
    N=n*n;
    for(int i=0;i<N;i++){bit[i][i/64]|=1ULL<<(i%64);board|=bit[i];}
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
        B b={};
        int x=i%n,y=i/n;
        for(int t=0;t<N;t++)
            if((j%n-x)*(t/n-y)==(j/n-y)*(t%n-x))b|=bit[t];
        int l=pop(b);
        line[i][j]=line[j][i]=b;
        Key k(-l,i,j);
        for(int flip=0;flip<2;flip++){
            int a=flip?reflect(i):i, d=flip?reflect(j):j;
            for(int h=0;h<4;h++){
                k=min(k,Key(-l,min(a,d),max(a,d)));
                a=rotate90(a);d=rotate90(d);
            }
        }
        key[i][j]=key[j][i]=k;
        if(k==Key(-l,i,j))roots.push_back(k);
        if(l>=6 && !lineID[i][j]){
            longLines.push_back(b);
            int id=longLines.size();
            for(int p=0;p<N;p++)if(pop(b&bit[p])){
                incident[p].push_back(id);
                for(int q=0;q<N;q++)if(pop(b&bit[q]))lineID[p][q]=id;
            }
        }
    }
    sort(roots.begin(),roots.end());
    for(auto &v:incident)assert(v.size()<=8);
    assert(longLines.size()<160);
}

// Four byte fields per line: the excess over 3, 4, 5 and 7.
// Only lines of length >= 6 can have positive excess.
// Block 0, lane 0, is a permanent zero for missing incidences.
struct Group {
#ifdef FAST
    using Vec=U __attribute__((vector_size(64)));
    Vec block[4]{},possible[4]{};
    void set(int j,B b,B can){
        for(int t=0;t<4;t++){block[t][j]=b[t];possible[t][j]=can[t];}
    }
    Vec count(B b,Vec* v){
        Vec a={};
        for(int i=0;i<4;i++)a+=(Vec)_mm512_popcnt_epi64((__m512i)(v[i]&b[i]));
        return a;
    }
    void update(B u,B avail,B used,unsigned *e){
        Vec size=count(u,block),cnt=count(avail,possible);
        Vec old={};
        for(int i=0;i<4;i++)old|=block[i]&used[i];
        Vec v=(size>5)&(cnt>=2)&(old==0)&(size-5);
        Vec x=v+(((v>1)&(v-1))<<8)+(((v>2)&(v-2))<<16)+(((v>4)&(v-4))<<24);
        _mm256_storeu_si256((__m256i*)e,_mm512_cvtepi64_epi32((__m512i)x));
    }
#else
    B block[8]{},possible[8]{};
    void set(int j,B b,B can){block[j]=b;possible[j]=can;}
    void update(B u,B avail,B used,unsigned *e){
        for(int j=0;j<8;j++){
            e[j]=0;
            if(pop(used&block[j]) || pop(avail&possible[j])<2)continue;
            int b=pop(u&block[j])-2;
            e[j]=max(0,b-3)+(max(0,b-4)<<8)+(max(0,b-5)<<16)+(max(0,b-7)<<24);
        }
    }
#endif
};
struct Search{
    Group groups[20];
    B ok[196]{},gain[13][196],selected[13];
    int lid[196][8]{},m=0,L,lim;
    int pick[12],witness[12],found=0;
    U nodes[13]{},wins[13]{},trim=0,stop=0;
    void search(int k,B holes,B avail){
        ++nodes[k];
        int H=pop(holes);
        if(!H){
            ++wins[k];
            if(!found){found=k;copy(pick,pick+k,witness);}
            return;
        }
        int r=min(lim-k,pop(avail));
        if(!r)return;
        int head[512]={},next[196],hi=0,lo=511;
        B used=selected[k]=selected[k-1]|bit[pick[k-1]];
        unsigned extra[160];
        if(r>1)for(int i=0;i<=m;i+=8)
            groups[i/8].update(holes,avail,used,extra+i);
        B *prev=gain[k-1], *cur=gain[k], *row=line[pick[k-1]];
        for(int w=0;w<4;w++)for(U v=avail[w];v;v&=v-1){
            int p=w*64+__builtin_ctzll(v);
            B g=prev[p]|row[p];cur[p]=g;
            int t=2*pop(g&holes);
            if(r>1){
                // No carry between fields: 8 lines times at most 9.
                unsigned z=0;
                for(int j=0;j<8;j++)z+=extra[lid[p][j]];
                int t3=z&255, t4=(r-1)+((z>>8)&255);
                int t5=2*(r-1)+((z>>16)&255), t7=4*(r-1)+(z>>24);
                t+=min({t3,t4,t5,t7,(r-1)*max(0,L-5)});
            }
            assert(t>=0 && t<512);
            next[p]=head[t];head[t]=p+1;
            hi=max(hi,t);lo=min(lo,t);
        }
        int req=2*H-3*r*(r-1);
        if(r*hi<req){++stop;return;}
        int order[196],val[196],len=0;
        for(int t=hi;t>=lo;t--)for(int z=head[t];z;z=next[z-1]){
            order[len]=z-1;val[len++]=t;
        }
        int sum=accumulate(val,val+r,0);
        for(int i=0;i<len;i++){
            if(sum<req){++stop;break;}
            // A completion containing the lowest score can use at most
            // r-1 others. Remove that score only on strict failure.
            while(len>i+r && sum-val[i+r-1]+val[len-1]<req){
                avail^=bit[order[--len]];++trim;
            }
            int p=order[i];
            avail^=bit[p];pick[k]=p;
            B u=holes&~cur[p];
            search(k+1,u,avail&u&ok[p]);
            sum-=val[i];
            if(i+r<len)sum+=val[i+r];
        }
    }
    void run(Key root,int cap,B permit){
        auto [l,a,b]=root;
        L=-l;lim=cap;
        assert(cap>=2 && cap<=12 && root==key[a][b]);
        int perm[160]={};
        B lm[160];
        for(int i=0;i<(int)longLines.size();i++)
            if(pop(longLines[i])<=L)lm[perm[i+1]=++m]=longLines[i];
        for(int p=0;p<N;p++){
            for(int q=0;q<N;q++)if(p!=q&&key[p][q]>=root)ok[p]|=bit[q];
            gain[1][p]=line[p][a];
            int c=0;
            for(int id:incident[p]){
                int j=perm[id];
                if(j && pop(ok[p]&lm[j]))lid[p][c++]=j;
            }
        }
        for(int i=1;i<=m;i++){
            B poss={};
            for(int p=0;p<N;p++)if(pop(bit[p]&lm[i])&&pop(ok[p]&lm[i]))poss|=bit[p];
            groups[i/8].set(i%8,lm[i],poss);
        }
        selected[1]=bit[a];pick[0]=a;pick[1]=b;
        B u=board&~line[a][b];
        search(2,u,ok[a]&ok[b]&u&permit);
    }
    void print(int i){
        auto [l,a,b]=roots.at(i);
        cout<<i<<' '<<-l<<' '<<a<<' '<<b<<' '<<lim;
        for(int j=2;j<=lim;j++)cout<<' '<<nodes[j];
        cout<<' '<<stop<<' '<<trim;
        for(int j=2;j<=lim;j++)cout<<' '<<wins[j];
        for(int j=0;j<found;j++)cout<<' '<<witness[j];
        cout<<endl;
    }
};
int main(int argc,char**argv){
    if(argc!=2 && argc!=5)return 2;
    n=stoi(argv[1]);if(n<3||n>14)return 2;
    init();
    if(argc==5){
        int lo=stoi(argv[3]),hi=stoi(argv[4]);
        if(lo<0||lo>hi||hi>=(int)roots.size())return 2;
        for(int i=lo;i<=hi;++i){
            Search s;s.run(roots[i],stoi(argv[2]),board);s.print(i);
        }
    }else{
        int cap,a,b,p;
        while(cin>>cap>>a>>b){
            if(a<0||b<=a||b>=N)return 2;
            B permit={};
            for(;;){
                if(!(cin>>p)||p< -1||p>=N)return 2;
                if(p==-1)break;
                permit|=bit[p];
            }
            Key root(-pop(line[a][b]),a,b);
            int i=lower_bound(roots.begin(),roots.end(),root)-roots.begin();
            if(roots.at(i)!=root)return 2;
            Search s;s.run(root,cap,permit);s.print(i);
        }
    }
}
