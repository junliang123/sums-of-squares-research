// Cover complete rays c=c0+4k using the three unchanged rows of the Gram matrix.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using I = std::int64_t;
using U = std::uint64_t;

I root(I n) {
    I q=I(std::sqrt(double(n)));
    while((q+1)*(q+1)<=n) ++q;
    while(q*q>n) --q;
    return q;
}
I floor_div(I n,I d) {return n>=0?n/d:-((-n+d-1)/d);}
I ceil_div(I n,I d) {return -floor_div(-n,d);}
I round_div(I n,I d) {return floor_div(2*n+d,2*d);}
I ceil_root(I n) {I q=root(n); return q+(q*q<n);}
bool seed[256][64];
int key(int a,int h,int u,int v,int c,int e) {
    return (((((a&3)*2+(h&1))*2+(u&1))*2+(v&1))*4+(c&3))*2+(e&1);
}
int lift(int x,int y,int z,int t) {
    return (((x&3)*4+(y&3))*2+(z&1))*2+(t&1);
}
struct Head {int a,h,x,p,d;};
struct Target {int u,v,c,e;};
struct Cert {int x,y,z,t;};
#ifdef VERIFY_RAYS
void audit_ray(int a,int h,const Target&,const Cert&,int size);
#endif
struct Schedule {Head H; int z,t; I P,Q,R,l,m;};
Schedule at(const Head& H,int u,int v,int z,int t) {
    const auto [a,h,x,p,d]=H;
    I l=u-3*z,m=v-t;
    return {H,z,t,x*l*l-2*h*l*t+I(p)*t*t,x*m*m-2*h*m*z+I(p)*z*z,
        x*l*m-h*(l*z+m*t)+I(p)*t*z,l,m};
}
bool ray(const Schedule& V,const Target& F,Cert& cert) {
    const auto [a,h,x,p,d]=V.H;
    const int mask=key(a,h,F.u,F.v,F.c,F.e);
    I bc=I(d)*F.e-V.R;
    int center=int(round_div(I(d)*F.c+3*V.Q-V.P,6*d));
    // Width scan is heuristic. Every returned certificate is exact.
    for(int offset: {0,1,-1,2,-2,3,-3,4,-4,5,-5,6,-6,7,-7,8,-8}){
        int y=center+offset;
        if(!seed[mask][lift(x,y,V.z,V.t)])continue;
        I ac=I(d)*(F.c-3*y)-V.P, cc=I(d)*y-V.Q;
        if(ac<=0 || cc<=0 || ac*cc<=bc*bc)continue;
        // Cofactors on deleting variable row 3 (with columns 1,2,3,4).
        // Explicit signed determinants avoid an inverse at primes dividing d.
        I col1=I(h)*(V.t*y-I(V.z)*F.e)-V.l*(I(x)*y-I(V.z)*V.z)
               +V.m*(I(x)*F.e-I(V.t)*V.z);
        I col2=I(p)*(I(V.t)*y-I(V.z)*F.e)-V.l*(h*y-V.z*V.m)
               +V.m*(I(h)*F.e-V.t*V.m);
        I k=std::gcd(std::gcd(cc,bc),std::gcd(col1,col2));
        if((k & (k-1))==0){cert={x,y,V.z,V.t}; return true;}
    }
    return false;
}
std::vector<Head> heads(int a,int h){
    std::vector<Head> v;
    for(int x=1;3*x<a;++x){
        int p=a-3*x,d=p*x-h*h;
        if(d>0)v.push_back({a,h,x,p,d});
    }
    std::sort(v.begin(),v.end(),[](const Head& l,const Head& r){
        return std::pair{-l.d,l.x}<std::pair{-r.d,r.x};});
    return v;
}
void extend_plans(std::vector<Schedule>& result,const std::vector<Head>& blocks,
                  int u,int v,I b0,I b1,I n,int radius){
        for(const auto& H:blocks){
            auto z0=int(round_div(H.x*b0+H.h*b1,n)),t0=int(round_div(H.h*b0+3*H.x*b1,n));
            for(int dz=-radius;dz<=radius;++dz)for(int dt=-radius;dt<=radius;++dt)
                if(std::max(std::abs(dz),std::abs(dt))==radius)
                    result.push_back(at(H,u,v,z0+dz,t0+dt));
        }
}
struct Count {I residues=0,rows=0,covered=0,values=0,shorter=0; U digest=14695981039346656037ULL;};
void mix(U& digest,I v) {digest=(digest^U(v))*1099511628211ULL;}
using Caps=std::array<int,32>;
void run_head(int a,int h,const Caps& caps,bool balance_h,Count& nout) {
    const int N=a*a-12*h*h;
    const auto blocks=heads(a,h);
    for(int u=-(a+6*h)/2;u<=(a+6*h)/2;++u)for(int v=-(a+2*h)/2;v<=(a+2*h)/2;++v){
        I b0=I(a)*u-6*h*v,b1=I(a)*v-2*h*u;
        if(-N>2*b0 || 2*b0>=N || -N>2*b1 || 2*b1>=N)continue;
        ++nout.residues;
        int base=((u&1)*2+(v&1))*8;
        int stop=*std::max_element(caps.begin()+base,caps.begin()+base+8);
        if(16*stop*stop<=N)continue;
        I m=u*b0+3*v*b1,n=u*b1+v*b0;
        std::vector<Schedule> plans;
        int radius=-1;
        std::array<int,8> last{};
        std::array<std::pair<int,int>,9> shifts;
        int k=0;
        for(int i=-1;i<=1;++i)for(int j=-1;j<=1;++j){
            int real=a*(i*i+3*j*j)+12*h*i*j+2*(u*i+3*v*j);
            int radical=2*h*(i*i+3*j*j)+2*a*i*j+2*(u*j+v*i);
            shifts[k++]={real,radical};
        }
        I bound=I(stop)*N*(balance_h?4:1);
        for(int e=int(ceil_div(n-bound,2*N));e<=floor_div(n+bound,2*N);++e){
            I V=2*I(N)*e-n;
            I lower=ceil_root(3*V*V+ceil_div(I(N)*N*N,16));
            if(balance_h){
                lower=std::max(lower,ceil_div((2*a+6*h)*V,a+4*h));
                if(a>4*h)lower=std::max(lower,ceil_div((6*h-2*a)*V,a-4*h));
                else if(V<0)continue;
            }else lower=std::max(lower,2*std::abs(V));
            int raw=int(ceil_div(lower+m,N));
            int lo=raw;
            int overall_hi=int(floor_div(root(3*V*V+I(stop)*stop*N*N-1)+m,N));
            if(raw>overall_hi)continue;
            for(const auto [real,radical]:shifts){
                I q=radical+2*e;
                lo=std::max(lo,int(ceil_root(N+3*q*q)-real));
            }
            for(int r=0;r<4;++r){
                int cap=caps[base+2*r+(e&1)];
                if(16*cap*cap<=N)continue;
                int hi=cap==stop?overall_hi:int(floor_div(root(3*V*V+I(cap)*cap*N*N-1)+m,N));
                int start=raw+((r-raw)&3),c=lo+((r-lo)&3);
                if(start>hi)continue;
                nout.shorter+=(std::min(hi+1,c)-start+3)/4;
                if(c>hi)continue;
                if(plans.empty())extend_plans(plans,blocks,u,v,b0,b1,N,++radius);
                ++nout.rows;
                int size=(hi-c)/4+1;
                nout.values+=size;
                Target target{u,v,c,e};
                Cert cert{};
                auto& hint=last[2*r+(e&1)];
                bool done=ray(plans[hint],target,cert);
                size_t index=0;
                while(!done){
                    while(index<plans.size()){
                        if(ray(plans[index],target,cert)){done=true;hint=int(index);break;}
                        ++index;
                    }
                    if(done || radius==2)break;
                    extend_plans(plans,blocks,u,v,b0,b1,N,++radius);
                }
                if(done){
#ifdef VERIFY_RAYS
                    audit_ray(a,h,target,cert,size);
#endif
                    nout.covered+=size;
                    for(int value:{a,h,u,v,c,e,size,cert.x,cert.y,cert.z,cert.t})mix(nout.digest,value);
                }else{
                    std::cout<<"R "<<a<<' '<<h<<' '<<u<<' '<<v<<' '<<c<<' '<<e<<' '<<size<<'\n';
                }
            }
        }
    }
    assert(nout.residues==N);
}
void report(int a,int h,const Caps& caps,bool balance_h){
    assert(a>0 && h>0 && 4*h<=a && a<=720);
    for(int c:caps)assert(0<=c&&c<=90);
    Count counts;
    run_head(a,h,caps,balance_h,counts);
    std::cout<<"H "<<a<<' '<<h<<' '<<a*a-12*h*h<<' '<<counts.residues<<' '<<counts.rows<<' '
             <<counts.covered<<' '<<counts.values<<' '<<counts.shorter<<' '<<counts.digest<<'\n'<<std::flush;
}
int main(int argc,char** argv){
    assert(argc==6);
    std::ifstream seeds(argv[1],std::ios::binary);
    for(auto& row:seed)for(auto& v:row){char b=0;seeds.get(b);v=(b==1);}
    assert(seeds && seeds.peek()==std::ifstream::traits_type::eof());
    Caps caps;
    if(std::string(argv[2])=="--head"){
        std::ifstream config(argv[5]);
        for(auto& c:caps){config>>c;assert(config);}
        std::string extra;assert(!(config>>extra));
        report(std::atoi(argv[3]),std::atoi(argv[4]),caps,true);
        return 0;
    }
    int lower=std::atoi(argv[2]),upper=std::atoi(argv[3]),first=std::atoi(argv[5]);
    int stop=std::atoi(argv[4]);caps.fill(stop);
    for(int a=first;a*a<=4*upper;++a)for(int h=1;4*h<=a;++h){
        int n=a*a-12*h*h;
        if(lower<n && n<=upper)report(a,h,caps,false);
    }
    return 0;
}
