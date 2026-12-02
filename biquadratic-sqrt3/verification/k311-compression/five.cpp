#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <unordered_set>
#include <vector>
using Z=std::int64_t;
using V=std::array<int,4>;
struct Hash {
    size_t operator()(V v) const {
        std::uint64_t h=0;
        for(int x:v) h=h*1000003+std::uint32_t(x);
        return size_t(h^(h>>31));
    }
};
V minus_v(V v,V w) { for(int i=0;i<4;++i) v[i]-=w[i]; return v; }
V plus_v(V v,V w) { for(int i=0;i<4;++i) v[i]+=w[i]; return v; }
bool positive_or_zero(V v) {
    auto [a,b,c,d]=v;
    if(a==0) return b==0 && c==0 && d==0;
    if(a<0 || Z(a)*a<=3*Z(b)*b) return false;
    Z p=Z(a)*a+3*Z(b)*b-11*Z(c)*c-33*Z(d)*d;
    Z q=2*(Z(a)*b-11*Z(c)*d);
    return p>0 && __int128_t(p)*p>3*__int128_t(q)*q;
}
std::vector<V> squares(int max_a) {
    std::set<V> all;
    int t=2*max_a;
    for(int a=0;a*a<=t;++a)
    for(int b=-max_a; b<=max_a;++b) {
        if(a*a+3*b*b>t) continue;
        for(int c=-max_a; c<=max_a;++c) {
            int h=a*a+3*b*b+11*c*c;
            if(h>t || (b-c)%2) continue;
            for(int d=a%2;33*d*d+h<=t;d+=2)
            for(int s:{d,-d}) {
                all.insert({(h+33*s*s)/2,a*b+11*c*s,a*c+3*b*s,a*s+b*c});
            }
        }
    }
    return {all.begin(),all.end()};
}
int length_bound(V target, const std::vector<V>& all) {
    std::vector<V> roots;
    for(V q:all) {
        if(q[0]>target[0]) break;
        if(positive_or_zero(minus_v(target,q))) roots.push_back(q);
    }
    std::unordered_set<V,Hash> pairs;
    for(size_t j=0;j<roots.size();++j)
    for(size_t i=0;i<=j;++i) {
        V sum=plus_v(roots[i],roots[j]);
        if(positive_or_zero(minus_v(target,sum))) pairs.insert(sum);
    }
    for(auto x:roots) {
        V rem=minus_v(target,x);
        for(const V& pair:pairs) {
            V other=minus_v(rem,pair);
            if(pairs.count(other)) return x[0]?5:4;
        }
    }
    return 0;
}
int main() {
    std::vector<V> targets;
    int max_a=0;
    V v;
    while(std::cin>>v[0]>>v[1]>>v[2]>>v[3]) {
        targets.push_back(v);
        max_a=std::max(max_a,v[0]);
    }
    auto all=squares(max_a);
    Z four=0,five=0,unresolved=0;
    for(V target:targets) {
        int bound=length_bound(target,all);
        if(bound==4) ++four;
        else if(bound==5) ++five;
        else {
            ++unresolved;
            for(int i=0;i<4;++i) std::cout<<(i?" ":"")<<target[i];
            std::cout<<"\n";
        }
    }
    std::cerr<<"four "<<four<<" five "<<five<<" unresolved "<<unresolved<<"\n";
}
