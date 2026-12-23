// Ada Folio, Pan Arabica Systems. Alternate search for Gardner 14.
// GNU C++17, std::bitset _Find_first and _Find_next extensions.
// Same seed IDs as endpoint.cpp. Different order of whole pair orbits.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
#include <tuple>
#include <map>
#include <string>
using namespace std;
const int M=196;
using Bits=bitset<M>;
int n,N;
Bits rays[M][M],universe,one[M];
int image[8][M],lengths[M][M];
using Pair=tuple<int,int,int>;
vector<Pair> seeds;
map<pair<int,int>,vector<Bits>> parallels;
// Favor central rows/columns, then outer ones, then non-axial lines.
// Break remaining ties by decreasing second and then first point ID.
Pair priorityOf(Pair x){
    auto [d,a,b]=x;
    int c=-1;
    if(a/n==b/n)c=min(a/n,n-1-a/n);
    if(a%n==b%n)c=min(a%n,n-1-a%n);
    return {d,-c,-(b*N+a)};
}
void setup(int s){
 n=s;N=n*n;
 for(int p=0;p<N;p++){
  universe.set(p);one[p].set(p);
  int a=p%n,b=p/n;
  for(int t=0;t<8;t++){
   int x=(t&1)?n-1-a:a,y=(t&2)?n-1-b:b;
   image[t][p]=t&4?y+n*x:x+n*y;
  }
 }
 for(int dy=0;dy<n;dy++)for(int dx=1-n;dx<n;dx++){
  if((dy==0 && dx<=0)||gcd(dx,dy)!=1)continue;
  auto in=[&](int x,int y){return x>=0&&y>=0&&x<n&&y<n;};
  for(int p=0;p<N;p++){
   int x=p%n,y=p/n;
   if(in(x-dx,y-dy)||!in(x+dx,y+dy))continue;
   Bits l;
   vector<int> row;
   for(;in(x,y);x+=dx,y+=dy){l.set(x+n*y);row.push_back(x+n*y);}
   if(row.size()>=6)parallels[{dx,dy}].push_back(l);
   for(int u:row)for(int v:row)if(u!=v){
    assert(!lengths[u][v]);
    rays[u][v]=l;
    lengths[u][v]=row.size();
   }
  }
 }
 bool marked[M][M]{};
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if(!marked[i][j]){
  assert(lengths[i][j]>0);
  seeds.emplace_back(-lengths[i][j],i,j);
  for(auto &f:image)marked[f[i]][f[j]]=marked[f[j]][f[i]]=true;
 }
 sort(seeds.begin(),seeds.end());
}
// A line weight is the excess over a 3-site allowance per future pair.
// There are <=4 straight or diagonal lines, <=4 other lines of length >=6.
// Each of the latter has weight <=2.
// Sum the largest t of the eight line weights via a table. Four
// unordered digits in 0..9 have 715 multisets; in 0..2 there are 15.
int axis[10000],slant[81];
unsigned char credit[11][715][15];
using Four=array<int,4>;
vector<Four> makeIndex(int radix,int *ids){
    map<Four,int> labels;
    vector<Four> states;
    for(int i=0;i<radix*radix*radix*radix;i++){
        Four row; int h=i;
        for(int &a:row){a=h%radix;h/=radix;}
        sort(row.begin(),row.end());
        if(!labels.count(row)){
            labels[row]=states.size();states.push_back(row);
        }
        ids[i]=labels.at(row);
    }
    return states;
}
void tables(){
    auto big=makeIndex(10,axis),small=makeIndex(3,slant);
    assert(big.size()==715 && small.size()==15);
    for(int x=0;x<715;x++)for(int y=0;y<15;y++){
        vector<int> w(big[x].begin(),big[x].end());
        w.insert(w.end(),small[y].begin(),small[y].end());
        sort(w.rbegin(),w.rend());
        for(int t=0;t<=10;t++)credit[t][x][y]=accumulate(w.begin(),w.begin()+min(t,8),0);
    }
}
using Word=unsigned long long;
array<Word,4> words(Bits b){
    array<Word,4> v;
    for(auto &w:v){w=(b&Bits(~0ULL)).to_ullong();b>>=64;}
    return v;
}
struct Tree{
 Bits adj[M],effect[13][M];
 int bound,L,A,B; Bits example;
 unsigned long long visited[13]{},full[13]{};
 alignas(64) Word cover[4][160]{},support[4][160]{};
 int m=0;
 int mainID[M][4]{},obliqueID[M][4]{};
 Tree(int index,int lim):bound(lim){
    auto [v,a,b]=seeds.at(index);
    L=-v;A=a;B=b;
    for(int p=0;p<N;p++)adj[p]=universe^one[p];
    for(int j=0;j<(int)seeds.size();j++)if(priorityOf(seeds[j])<priorityOf(seeds[index])){
        auto [d,x,y]=seeds[j];
        for(auto& f:image){
            adj[f[x]].reset(f[y]);adj[f[y]].reset(f[x]);
        }
    }
    int count[M][2]{};
    for(auto &[dir,ls]:parallels){
        bool oblique=max(abs(dir.first),dir.second)>1;
        for(auto l:ls){
            Bits ep;
            for(int i=l._Find_first();i<N;i=l._Find_next(i))
               if((adj[i]&l).any())ep.set(i);
            if(ep.none())continue;
            assert(!oblique||l.count()<=7);
            ++m; assert(m<160);
            for(int j=0;j<4;j++){
                cover[j][m]=words(l)[j];support[j][m]=words(ep)[j];
            }
            for(int p=ep._Find_first();p<N;p=ep._Find_next(p)){
                int j=count[p][oblique]++;
                assert(j<4);
                (oblique?obliqueID:mainID)[p][j]=m;
            }
        }
    }
 }
 void rec(Bits selected,Bits holes,Bits options,int k,int last){
    ++visited[k];

    if(holes.none()){++full[k];if(example.none())example=selected;return;}
    int r=bound-k;
    if(!r||options.none())return;
    if(r<=2){
        // Bypass all numerical bounds. Try every remaining subset of
        // one or two points by choosing the least remaining ID first.
        while(options.any()){
            int p=options._Find_first();
            options.reset(p);
            Bits u=holes;
            u.reset(p);
            for(int q=selected._Find_first();q<N;q=selected._Find_next(q))u&=~rays[p][q];
            rec(selected|one[p],u,options&adj[p]&u,k+1,p);
        }
        return;
    }
    auto h=words(holes),s=words(selected),a0=words(options);
    // A line containing an old point cannot take two new ones.
    alignas(64) int wt[160];
    for(int j=0;j<160;j++){
        int left=0,free=0;
        Word blocked=0;
        for(int i=0;i<4;i++){
            left+=__builtin_popcountll(h[i]&cover[i][j]);
            free+=__builtin_popcountll(a0[i]&support[i][j]);
            blocked|=s[i]&cover[i][j];
        }
        wt[j]=((free>=2)&(blocked==0))?max(0,left-5):0;
    }
    int buckets[512]={},link[M],top=0;
    for(int p=options._Find_first();p<N;p=options._Find_next(p)){
        auto more=(effect[k-1][p]|rays[last][p])&holes;
        effect[k][p]=more;
        auto a=mainID[p],b=obliqueID[p];
        int x=wt[a[0]]+10*wt[a[1]]+100*wt[a[2]]+1000*wt[a[3]];
        int y=wt[b[0]]+3*wt[b[1]]+9*wt[b[2]]+27*wt[b[3]];
        int best=credit[r-1][axis[x]][slant[y]];
        int g=2*more.count()+best;
        link[p]=buckets[g];buckets[g]=p+1;
        top=max(top,g);
    }
    int goal=2*int(holes.count())-3*r*(r-1);
    // Visit each possible first point in descending score order.
    // Re-sum the best r scores left, with zero padding. Never drop a
    // low-scoring point from the children on account of its score.
    if(top*r<goal)return;
    int scores[M+11]{},points[M],z=0;
    for(int v=top;v>0;v--)for(int p=buckets[v]-1;p>=0;p=link[p]-1){
        scores[z]=v;points[z++]=p;
    }
    for(int i=0;i<z;i++){
        int sum=0;
        for(int j=0;j<r;j++)sum+=scores[i+j];
        if(sum<goal)return;
        int p=points[i];
        options.reset(p);
        auto rem=holes^effect[k][p];
        rec(selected|one[p],rem,options&adj[p]&rem,k+1,p);
    }
 }
 void run(Bits allow){
    auto rem=universe^rays[A][B];
    for(int p=0;p<N;p++)effect[1][p]=rays[A][p];
    rec(one[A]|one[B],rem,allow&rem&adj[A]&adj[B],2,B);
 }
};
void solve(int index,int cap,Bits allowed){
    assert(2<=cap && cap<=12);
    Tree t(index,cap);
    t.run(allowed);
    cout<<index<<' '<<t.L<<' '<<t.A<<' '<<t.B<<' '<<cap;
    for(int j=2;j<=cap;j++)cout<<' '<<t.visited[j];
    for(int j=2;j<=cap;j++)cout<<' '<<t.full[j];
    for(int j=0;j<N;j++)if(t.example[j])cout<<' '<<j;
    cout<<endl;
}
int main(int argc,char**argv){
    if(argc!=2 && argc!=5)return 2;
    int s=stoi(argv[1]);if(s<3||s>14)return 2;
    setup(s);tables();
    if(argc==5){
        int lo=stoi(argv[3]),hi=stoi(argv[4]);
        if(lo<0||lo>hi||hi>=(int)seeds.size())return 2;
        for(int i=lo;i<=hi;i++)solve(i,stoi(argv[2]),universe);
    }else{
        int cap,a,b;
        while(cin>>cap>>a>>b){
            if(a<0||b<=a||b>=N)return 2;
            Bits permitted;
            int p;
            while(cin>>p && p!=-1){
                if(p<0||p>=N)return 2;
                permitted.set(p);
            }
            if(!cin)return 2;
            Pair seed(-lengths[a][b],a,b);
            auto pos=find(seeds.begin(),seeds.end(),seed);
            if(pos==seeds.end())return 2;
            solve(pos-seeds.begin(),cap,permitted);
        }
    }
}
