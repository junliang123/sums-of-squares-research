// Horizontal slices over (a,b,c), with the relative norm down to Q(sqrt(s)).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using I = std::int64_t;
using V = std::array<I,4>;
I m, s, t, divisor, limit;

I floor_div(I x, I y) {
    assert(y>0);
    return x>=0 ? x/y : -((-x+y-1)/y);
}

__int128_t norm16(I a,I b,I c,I d) {
    I p=a*a+s*c*c-m*b*b-t*d*d, q=2*(a*c-(m/divisor)*b*d);
    assert(a*a>s*c*c && p>0 && (__int128_t)p*p>(__int128_t)s*q*q);
    return (__int128_t)p*p-(__int128_t)s*q*q;
}

int main() {
    int count, max_a;
    if (!(std::cin>>m>>s>>divisor>>limit>>max_a)) return 2;
    t=m*s/(divisor*divisor);
    if (!(std::cin>>count) || count<1) return 2;
    std::vector<V> walls(count);
    for (auto& row:walls) for(auto& x:row) if(!(std::cin>>x)) return 2;
    for (I a=501;a<=max_a;++a) {
        I number=0,bs=0,cs=0,ds=0,dmax=0;
        while(t*(dmax+1)*(dmax+1)<=a*a) ++dmax;
        for(I c=0; (m==6 || a%2==0) && s*c*c<a*a;c+=2) {
            for(I b=m==6 ? c%4 : 0; m*b*b<a*a; b+=(m==6 ? 4 : 2)) {
                I lo=-dmax,hi=dmax;
                for(auto [h,x,y,z]:walls) {
                    I base=h*a+x*b+y*c;
                    if(z>0) lo=std::max(lo,-floor_div(base,z));
                    if(z<0) hi=std::min(hi,floor_div(base,-z));
                    if(!z && base<0) { hi=lo-1; break; }
                    if(lo>hi) break;
                }
                if(lo>hi) continue;
                const I step=m==6 ? 2 : 4, residue=m==6 ? a : c;
                lo+=((residue-lo)%step+step)%step;
                hi-=((hi-residue)%step+step)%step;
                // A strict superlevel of the log norm on this segment is an interval.
                I left=lo;
                auto take=[&](I d) {++number; bs+=b; cs+=c; ds+=d;};
                for(;left<=hi && norm16(a,b,c,left)<=16*limit;left+=step) take(left);
                for(I right=hi;right>left && norm16(a,b,c,right)<=16*limit;right-=step) take(right);
            }
        }
        std::cout<<a<<" "<<number<<" "<<bs<<" "<<cs<<" "<<ds<<"\n";
    }
}
