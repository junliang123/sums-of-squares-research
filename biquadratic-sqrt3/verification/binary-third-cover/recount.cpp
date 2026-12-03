// Count the same window with c as outer coordinate; test actual minima independently.
// No calls to the ray search, its endpoint routines, or its Gram matrix checker.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <utility>

using Z=std::int64_t;
using R=std::pair<Z,Z>;
Z fl(Z x,Z m){ Z q=x/m;return q-(x%m<0); }
Z cl(Z x,Z m){return -fl(-x,m);}
Z sr(Z x){assert(x>=0);Z s=static_cast<Z>(std::sqrt(static_cast<double>(x)));
    while((s+1)*(s+1)<=x)++s;
    while(s*s>x)--s;
    return s;
}
R plus(R a,R b){return {a.first+b.first,a.second+b.second};}
R times(R a,R b){return {a.first*b.first+3*a.second*b.second,a.first*b.second+a.second*b.first};}
Z norm(R a){return a.first*a.first-3*a.second*a.second;}

struct Interval {Z lo,hi;};
void intersect(Interval& x,Interval y){x.lo=std::max(x.lo,y.lo);x.hi=std::min(x.hi,y.hi);}
Z length(Interval x,int parity){return std::max(Z(0),fl(x.hi-parity,2)-cl(x.lo-parity,2)+1);}

bool minimum(R A,R B,R C) {
    // The 231-vector criterion is proved under the H balance in the paper.
    const Z n=norm(A);
    for(R y: {R{1,0},R{1,1},R{0,1}}){
        const R z=times(B,y), cy=times(C,times(y,y));
        for(int i=-5;i<=5;++i)for(int j=-3;j<=3;++j){
            R x={i,j},cross=times(z,x);
            R value=plus(plus(times(A,times(x,x)),plus(cross,cross)),cy);
            if(norm(value)<n)return false;
        }
    }
    return true;
}

int main(int argc,char** argv){
    assert(argc==4);
    const Z a=std::stoi(argv[1]),h=std::stoi(argv[2]),n=a*a-12*h*h;
    assert(1200<n && n<129600 && 0<h && 4*h<=a && a<720);
    std::array<int,32> cut;
    std::ifstream f(argv[3]);for(int& k:cut){f>>k;assert(f && k>=0 && k<=90);}
    // The certified table has cap <=40 and no active head of norm above 22200.
    assert(*std::max_element(cut.begin(),cut.end())<=40 && n<=22200);
    Z raw=0, retained=0, exact=0, residues=0;
    std::uint64_t sum=0;
    for(int v=-540;v<=540;++v){
        // The numerator of B/A is (a*u-6*h*v,a*v-2*h*u).
        Interval ubox={cl(12*h*v-n,2*a),fl(12*h*v+n-1,2*a)};
        intersect(ubox,{cl(2*a*v-n+1,4*h),fl(2*a*v+n,4*h)});
        for(Z u=ubox.lo;u<=ubox.hi;++u) {
            ++residues;
            const R b={u,v}, A={a,2*h};
            const R b2=times(times(b,b),{a,-2*h});
            const int base=16*int(u&1)+8*(v&1);
            const int cap=*std::max_element(cut.begin()+base,cut.begin()+base+8);
            if(16*cap*cap<=n)continue;
            std::array<R,9> shift;int which=0;
            for(int i=-1;i<=1;++i)for(int j=-1;j<=1;++j){
                R x={i,j},bx=times(b,x);
                shift[which++]=plus(times(A,times(x,x)),plus(bx,bx));
            }
            for(Z c=fl(b2.first,n)+1;c<=fl(b2.first,n)+7*cap;++c){
                const Z W=c*n-b2.first;
                if(16*W*W<n*n*n)continue;
                const Z vlim=sr((16*W*W-n*n*n)/48);
                Interval V={-vlim,vlim};
                intersect(V,{cl(-(a-4*h)*W,2*a-6*h),fl((a+4*h)*W,2*a+6*h)});
                if(V.lo>V.hi)continue;
                Interval ewide={cl(V.lo+b2.second,2*n),fl(V.hi+b2.second,2*n)};
                if(ewide.lo>ewide.hi)continue;
                Interval keep=ewide;
                for(R s:shift){
                    const Z val=c+s.first;
                    if(val<=0 || val*val<n){keep={0,-1};break;}
                    const Z lim=sr((val*val-n)/3);
                    intersect(keep,{cl(-lim-s.second,2),fl(lim-s.second,2)});
                    if(keep.lo>keep.hi)break;
                }
                for(int parity=0;parity<2;++parity){
                    const int k=cut[base+2*(c&3)+parity];
                    if(16*k*k<=n)continue;
                    const Z delta=W*W-Z(k)*k*n*n;
                    // N(K)<k^2 excludes the closed central band when delta>=0.
                    const Z hole=delta<0?-1:sr(delta/3);
                    Interval segments[2]={ewide,{0,-1}};
                    if(hole>=0){
                        segments[1]=ewide;
                        intersect(segments[0],{ewide.lo,fl(b2.second-hole-1,2*n)});
                        intersect(segments[1],{cl(b2.second+hole+1,2*n),ewide.hi});
                    }
                    for(Interval seg:segments){
                        raw+=length(seg,parity);intersect(seg,keep);
                        retained+=length(seg,parity);
                        for(Z e=2*cl(seg.lo-parity,2)+parity;e<=seg.hi;e+=2){
                            exact+=minimum(A,b,{c,2*e});
                            // Both enumerations use the same unsigned accumulator on target tuples.
                            std::uint64_t hash=14695981039346656037ULL;
                            for(Z value: {a,h,u,Z(v),c,e})hash=(hash^std::uint64_t(value))*1099511628211ULL;
                            sum+=hash;
                        }
                    }
                }
            }
        }
    }
    assert(residues==n);
    std::cout<<raw<<" "<<retained<<" "<<exact<<" "<<sum<<"\n";
}
