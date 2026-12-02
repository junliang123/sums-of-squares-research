#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <unordered_map>
#include <utility>
#include <vector>

using Z = std::int64_t;
struct Pair { Z a,b; };
struct Target { Z a,b,c,d; };
bool dominates(Pair x,Pair y) {
    Z a=y.a-x.a,b=y.b-x.b;
    return a>=0 && a*a>=3*b*b;
}
void insert_front(std::vector<Pair>& v,Pair p) {
    for(auto x:v) if(dominates(x,p)) return;
    v.erase(std::remove_if(v.begin(),v.end(),[&](Pair x){return dominates(p,x);}),v.end());
    v.push_back(p);
}
using Key=std::pair<int,int>;
struct Hash {
    size_t operator()(Key k)const{
        return static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.first))*0x9e3779b97f4a7c15ULL + static_cast<std::uint32_t>(k.second);
    }
};
using Table=std::unordered_map<Key,std::vector<Pair>,Hash>;

Z isqrt(Z n) { Z k=0; while((k+1)*(k+1)<=n) ++k; return k; }
Table single_squares(Z max_a) {
    Table result;
    Z t=2*max_a;
    for(Z a=0;a*a<=t;++a)
    for(Z b=-isqrt(t/3);b<=isqrt(t/3);++b) {
        if(a*a+3*b*b>t) continue;
        for(Z c=-isqrt(t/11);c<=isqrt(t/11);++c) {
            if(11*c*c+a*a+3*b*b>t || (b-c)%2) continue;
            for(Z d=-isqrt(t/33);d<=isqrt(t/33);++d) {
                Z h=a*a+3*b*b+11*c*c+33*d*d;
                if(h>t || (a-d)%2) continue;
                insert_front(result[{int(a*c+3*b*d),int(a*d+b*c)}],
                             {h/2,a*b+11*c*d});
            }
        }
    }
    return result;
}
int main() {
    std::unordered_map<Key,std::vector<Target>,Hash> by_cross;
    Z a,b,c,d,max_a=0;
    while(std::cin>>a>>b>>c>>d) {
        by_cross[{int(c),int(d)}].push_back({a,b,c,d});
        max_a=std::max(max_a,a);
    }
    auto singles=single_squares(max_a);
    Z solved=0,unsolved=0;
    for(const auto& group:by_cross) {
        auto [c0,d0]=group.first;
        std::vector<Pair> front;
        for(const auto& item:singles) {
            auto [c1,d1]=item.first;
            Key other={c0-c1,d0-d1};
            if(other<item.first) continue;
            auto it=singles.find(other);
            if(it==singles.end()) continue;
            for(auto x:item.second) for(auto y:it->second) {
                if(x.a+y.a<=max_a) insert_front(front,{x.a+y.a,x.b+y.b});
            }
        }
        for(auto z:group.second) {
            bool success=std::any_of(front.begin(),front.end(),[&](Pair x){
                return (z.a-x.a)%2==0 && (z.b-x.b)%4==0 && dominates(x,{z.a,z.b});
            });
            if(success) ++solved;
            else { ++unsolved; std::cout<<z.a<<" "<<z.b<<" "<<z.c<<" "<<z.d<<"\n"; }
        }
    }
    std::cerr<<"solved "<<solved<<" unresolved "<<unsolved<<"\n";
}
