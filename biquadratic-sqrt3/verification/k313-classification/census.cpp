// Horizontal slices over (a,b,c), with the relative norm down to Q(sqrt(13)).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using I = std::int64_t;
using V = std::array<I,4>;
constexpr I limit = 500000000;

I floor_div(I x, I y) {
    assert(y>0);
    return x>=0 ? x/y : -((-x+y-1)/y);
}

I norm16(I a,I b,I c,I d) {
    I p=a*a+13*c*c-3*b*b-39*d*d, q=2*a*c-6*b*d;
    assert(a*a>13*c*c && p>0 && p*p>13*q*q);
    return p*p-13*q*q;
}

int main() {
    int count;
    if (!(std::cin>>count) || count<1) return 2;
    std::vector<V> walls(count);
    for (auto& row:walls) for(auto& x:row) if(!(std::cin>>x)) return 2;
    for (I a=501;a*a*a*a<=16*2704*limit;++a) {
        I number=0,bs=0,cs=0,ds=0,dmax=0;
        while(39*(dmax+1)*(dmax+1)<=a*a) ++dmax;
        for(I c=a%2;13*c*c<a*a;c+=2) {
            for(I b=0;3*b*b<a*a;b+=2) {
                I lo=-dmax,hi=dmax;
                for(auto [h,x,y,z]:walls) {
                    I base=h*a+x*b+y*c;
                    if(z>0) lo=std::max(lo,-floor_div(base,z));
                    if(z<0) hi=std::min(hi,floor_div(base,-z));
                    if(!z && base<0) { hi=lo-1; break; }
                    if(lo>hi) break;
                }
                if(lo>hi) continue;
                lo+=(b-lo)%4<0 ? (b-lo)%4+4 : (b-lo)%4;
                hi-=(hi-b)%4<0 ? (hi-b)%4+4 : (hi-b)%4;
                // A strict superlevel of the log norm on this segment is an interval.
                I left=lo;
                auto take=[&](I d) {++number; bs+=b; cs+=c; ds+=d;};
                for(;left<=hi && norm16(a,b,c,left)<=16*limit;left+=4) take(left);
                for(I right=hi;right>left && norm16(a,b,c,right)<=16*limit;right-=4) take(right);
            }
        }
        std::cout<<a<<" "<<number<<" "<<bs<<" "<<cs<<" "<<ds<<"\n";
    }
}
