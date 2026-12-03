// Independent checker of every row of the analytic cap table.
// For the t-sieve use a full CRT period of consecutive integers.
#include <iostream>
#include <fstream>
#include <vector>
#include <map>
#include <array>
#include <numeric>
#include <algorithm>
#include <cassert>
#include <set>
#include <cmath>
using namespace std;
using Z=long long; using Wide=__int128;
struct Step {int x,z,t,y;};
array<vector<Step>,256> steps;
array<vector<int>,10801> costs;
map<pair<int,int>,int> gap_cache;
int gaps(int d,int g){
    if(d%2==0){while(d%2==0)d/=2;}
    int rad=1,dbl=1; vector<int> ps;
    for(int j=3,n=d;n>1;j+=2){
        if(j*j>n)j=n;
        if(n%j)continue;
        ps.push_back(j);rad*=j;
        if(g%j==0)dbl*=j;
        while(n%j==0)n/=j;
    }
    auto key=make_pair(rad,dbl);auto it=gap_cache.find(key);
    if(it!=gap_cache.end())return it->second;
    int best=0;
    // The (at most two) forbidden residues for each prime may be
    // shifted to {0} or {0,delta}. CRT translates all choices at once.
    for(int delta=1;delta<=dbl;++delta){
        if(gcd(delta,dbl)!=1)continue;
        int run=0, leading=0; bool any_good=false;
        for(int k=0;k<rad;++k){
            bool good=true;
            for(int p:ps){
                if(k%p==0 || (dbl%p==0 && (k-delta)%p==0)){good=false;break;}
            }
            if(good){if(!any_good)leading=run;any_good=true;run=0;}
            else best=max(best,++run);
        }
        assert(any_good);best=max(best,run+leading);
    }
    return gap_cache[key]=best+1;
}
int seedkey(int a,int h,int t){return (a%4*2+h%2)*32+t;}
void make_steps(const vector<unsigned char>& seeds){
    for(int key=0;key<256;++key)for(int x=0;x<4;++x){
        for(int zs:{1,2})for(int ts:{1,2})for(int ys:{1,2,4}){
            bool ok=false;
            for(int z0=0;z0<zs && !ok;++z0)for(int t0=0;t0<ts && !ok;++t0)for(int y0=0;y0<ys && !ok;++y0){
                bool valid=true;
                for(int z=z0;z<2;z+=zs)for(int t=t0;t<2;t+=ts)for(int y=y0;y<4;y+=ys)
                    if(!seeds[key*64+((x*4+y)*2+z)*2+t])valid=false;
                if(valid)ok=true;
            }
            // a,h,u,v,c,e = 2,1,1,1,0,0. Exceptional mod-eight dyadic lemma.
            if(x==0 && key==184 && zs==2 && ts==2 && ys==2) ok=true;
            if(ok)steps[key].push_back({x,zs,ts,ys});
        }
    }
}
struct Option {int x,d,g,content;};
bool interval(const vector<Option>& opts,const vector<Step>& possible,int norm,int lo,int hi){
    // [max(sqrt(norm)/4, lo), hi): use the true Q and exact squared inequalities.
    if(norm>=16*hi*hi || lo>=hi)return true;
    for(const auto& o:opts){
        const auto& costs_d=costs[o.d];
        const int budget=o.d*hi/o.content;
        const int yg=upper_bound(costs_d.begin(),costs_d.end(),budget)-costs_d.begin()+1;
        const Z d=o.d;
        for(const auto& s:possible){
            if(s.x!=o.x) continue;
            const Z t2=Z(s.t*o.g)*(s.t*o.g),z2=s.z*s.z;
            const Z w=max(2*t2+6*z2,4*t2+3*z2), T=3*s.y*yg;
            if(norm>=16*lo*lo){
                if(d*(norm-16*T*T)>Z(norm)*w)return true;
            }else{
                const Z L=4*d*(lo*lo-T*T), R=lo*w;
                if(L>0 && Wide(L)*L>Wide(norm)*R*R)return true;
            }
        }
    }
    return false;
}
int main(int argc,char** argv){
    assert(argc==4);
    ifstream seedbits(argv[1],ios::binary);
    vector<unsigned char> seeds((istreambuf_iterator<char>(seedbits)),{});
    assert(seeds.size()==16384);make_steps(seeds);
    ifstream cf(argv[2]);
    for(int d=1;d<=10800;++d){int t,len;cf>>t>>len;assert(cf && d==t);while(len--){int k;cf>>k;costs[d].push_back(k);}}
    ifstream table(argv[3]); set<pair<int,int>> all;
    Z rows=0,cells=0,global=0,bandwise=0,available=0;
    int a,h;
    while(table>>a>>h){
        ++rows;assert(all.emplace(a,h).second);
        const int n=a*a-12*h*h;
        assert(n>1200 && n<129600 && h>=0 && 4*h<=a);
        vector<Option> opts;
        if(h){
            for(int x=1;3*x<a;++x){
                const int d=(a-3*x)*x-h*h;
                if(d>0){int g=gcd(gcd(a,x),h);opts.push_back({x%4,d,gaps(d,g),g});}
            }
            sort(opts.begin(),opts.end(),[](auto l,auto r){return l.d>r.d;});
        }
        for(int i=0;i<32;++i){
            int k;table>>k;assert(table && 0<=k && k<=90);++cells;
            const bool ab=(i/16)==(i/8%2);
            if(!h || (a==4*h && ab)){++available;continue;}
            const auto& s=steps[seedkey(a,h,i)];
            if(interval(opts,s,n,k,90)){++global;continue;}
            for(int hi=5;hi<=90;hi+=5){
                if(!interval(opts,s,n,max(k,hi-5),hi)){
                    cerr<<"FAIL "<<a<<" "<<h<<" "<<n<<" "<<i<<" "<<k<<" "<<hi<<endl;
                    return 1;
                }
            }
            ++bandwise;
        }
    }
    for(a=1;a<720;++a)for(h=0;4*h<=a;++h){
        int n=a*a-12*h*h;
        if(1200<n && n<129600)assert(all.count({a,h})==1);
    }
    assert(rows==24652 && cells==788864 && available+global+bandwise==cells);
    cout<<"PASS unique heads "<<rows<<", dyadic head classes "<<cells
        <<", direct scalar cases "<<available<<", geometric one-band "<<global
        <<", geometric subdivided "<<bandwise<<", CRT t-gap patterns "<<gap_cache.size()<<endl;
}
