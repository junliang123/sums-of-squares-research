#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

// An element denotes (a+b*sqrt(3)+c*sqrt(11)+d*sqrt(33))/2.
using Z = std::int64_t;
using Vec = std::array<Z,4>;
using I = __int128_t;

Z ceil_div(Z x,Z n) { return x>=0 ? (x+n-1)/n : x/n; }
I norm16(const Vec& v) {
    auto [a,b,c,d]=v;
    Z p=a*a+3*b*b-11*c*c-33*d*d, q=2*(a*b-11*c*d);
    return I(p)*p-3*I(q)*q;
}

int main(int argc,char**argv) {
    if(argc!=2) return 2;
    Z limit=std::stoll(argv[1]), max_a=0;
    while(I(max_a+1)*(max_a+1)*(max_a+1)*(max_a+1)<=I(limit)*16*2304) ++max_a;
    int count;
    if(!(std::cin>>count) || count<1) return 2;
    std::vector<Vec> walls;
    for(int i=0;i<count;++i) {
        Z a,b,c,d;
        if(!(std::cin>>a>>b>>c>>d)) return 2;
        Vec wall={a*a+3*b*b+11*c*c+33*d*d-4,6*(a*b+11*c*d),
                  22*(a*c+3*b*d),66*(a*d+b*c)};
        assert(wall[0]>0);
        walls.push_back(wall);
    }
    Z visited=0;
    for(Z b=0;3*b*b<=max_a*max_a;b+=2)
    for(Z c=b%4;11*c*c<=max_a*max_a;c+=4)
    for(Z d=-max_a/5-1;d<=max_a/5+1;++d) {
        if(33*d*d>max_a*max_a) continue;
        Z a=501; // absolute trace exceeds the published range of 1000
        for(auto wall:walls) {
            a=std::max(a,ceil_div(-b*wall[1]-c*wall[2]-d*wall[3],wall[0]));
            if(a>max_a) break;
        }
        if(a%2 != (d%2+2)%2) ++a;
        for(;a<=max_a;a+=2) {
            Vec target={a,b,c,d};
            Z p=a*a+3*b*b-11*c*c-33*d*d;
            I norm=norm16(target);
            if(a*a<=3*b*b || p<=0 || norm<=0) continue;
            if(norm>16*I(limit)) break; // increasing along the positive cone
            ++visited;
            std::cout<<a<<" "<<b<<" "<<c<<" "<<d<<"\n";
        }
    }
    std::cerr<<"checked_range "<<limit<<" max_a "<<max_a<<" targets "<<visited<<"\n";
}
