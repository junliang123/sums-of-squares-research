// Independent trace-first enumeration of the uniform K-balanced finite domain.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <utility>
using I=std::int64_t;
I root(I n){
    I t=std::sqrt(double(n));
    while(t*t>n)--t;
    while((t+1)*(t+1)<=n)++t;
    return t;
}
I flo(I n,I d){return n>=0?n/d:-((-n+d-1)/d);}
I cei(I n,I d){return -flo(-n,d);}
int main(int argc,char** argv){
    assert(argc==4);
    int low=std::atoi(argv[1]),high=std::atoi(argv[2]),cap=std::atoi(argv[3]);
    for(int a=1;a*a<=4*high;++a)for(int h=1;h*4<=a;++h){
        int N=a*a-12*h*h;
        if(N<=low || N>high)continue;
        I kept=0,shorter=0,classes=0;
        for(int i=-2*a;i<=2*a;++i)for(int j=-a;j<=a;++j){
            I bu=I(a)*i-6*h*j,bv=I(a)*j-2*h*i;
            if(2*bu < -N || 2*bu>=N || 2*bv < -N || 2*bv>=N)continue;
            ++classes;
            I sq=i*i+3*j*j,sr=2*i*j,m=a*sq-6*h*sr,n=a*sr-2*h*sq;
            std::array<std::pair<int,int>,9> shifts;
            int k=0;
            for(int s=-1;s<=1;++s)for(int t=-1;t<=1;++t){
                int q=s*s+3*t*t,r=2*s*t;
                shifts[k++]={a*q+6*h*r+2*(s*i+3*t*j),a*r+2*h*q+2*(s*j+t*i)};
            }
            // For balanced K, 0<U<=2*N*S. Iterate c first and solve for |V|.
            for(int c=int(flo(m,N)+1);c<=flo(m+2*I(cap)*N,N);++c){
                I U=I(N)*c-m,top=16*U*U-I(N)*N*N;
                if(top<0)continue;
                I bound=std::min(U/2,root(top/48));
                I forbidden=U*U-I(cap)*cap*N*N;
                auto interval=[&](I vmin,I vmax){
                    for(int e=int(cei(n+vmin,2*N));e<=flo(n+vmax,2*N);++e){
                        bool ok=true;
                        for(const auto [p,q]:shifts){
                            I g=c+p,f=2*e+q;
                            if(g*g-3*f*f<N){ok=false;break;}
                        }
                        if(ok)++kept;else ++shorter;
                    }
                };
                if(forbidden<0){interval(-bound,bound);}
                else{
                    I min_abs=root(forbidden/3)+1;
                    if(min_abs<=bound){interval(-bound,-min_abs);interval(min_abs,bound);}
                }
            }
        }
        assert(classes==N);
        std::cout<<a<<' '<<h<<' '<<N<<' '<<kept<<' '<<shorter<<'\n';
    }
}
