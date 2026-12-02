/* Count the ordered four-square representations of t^2 for each given t.
   Coordinates throughout are radical half-numerators for 1, sqrt(3),
   sqrt(s), sqrt(3s). Default s=13, optionally compile for s=10 or 14. */
#include <array>
#include <cassert>
#include <limits>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>

using Vec = std::array<int,4>;
using Wide = std::int64_t;
#if defined(FIELD_K314)
constexpr int s=14;
#elif defined(FIELD_K310)
constexpr int s=10;
#else
constexpr int s=13;
#endif
static bool integral(const Vec& v) {
    if constexpr (s!=13) return v[0]%2==0 && v[1]%2==0 && (v[2]-v[3])%2==0;
    return (v[0]-v[2])%2==0 && (v[1]-v[3])%2==0;
}
static bool even_norm(const Vec& v) {
    const Wide a=v[0], b=v[1], c=v[2], d=v[3];
    const Wide p=a*a+3*b*b-s*c*c-3*s*d*d, q=2*(a*b-s*c*d);
    return (p*p-3*q*q)%32==0;
}
struct Hash {
    std::size_t operator()(const Vec& v) const {
        std::size_t h=0;
        for (auto x:v) h=h*1000003u+static_cast<unsigned>(x);
        return h;
    }
};
static Vec square(const Vec& v) {
    const auto [a,b,c,d]=v;
    const int z = a*a+3*b*b+s*c*c+3*s*d*d;
    assert(z%2==0);
    return {z/2,a*b+s*c*d,a*c+3*b*d,a*d+b*c};
}
static Vec difference(const Vec& u,const Vec& v) {
    return {u[0]-v[0],u[1]-v[1],u[2]-v[2],u[3]-v[3]};
}
static bool nonnegative(const Vec& v) {
    const Wide a=v[0], b=v[1], c=v[2], d=v[3];
    if (a<=0) return v==Vec{};
    if (a*a<=3*b*b) return false;
    const Wide p=a*a+3*b*b-s*c*c-3*s*d*d, q=2*(a*b-s*c*d);
    return p>0 && (__int128)p*p>(__int128)3*q*q;
}
static Wide number(const Vec& t) {
    const Vec target=square(t);
    const int budget=2*target[0];
    std::vector<std::pair<Vec,int>> squares;
    Vec bounds{};
    const Vec weights{1,3,s,3*s};
    const bool ideal_constrained = (s!=13 && even_norm(t));
    for (int i=0;i<4;++i) {
        while (weights[i]*(bounds[i]+1)*(bounds[i]+1)<=budget) ++bounds[i];
    }
    for (int a=0; a<=bounds[0]; ++a) {
        for (int b=-bounds[1]; b<=bounds[1];++b) {
            for (int c=-bounds[2]; c<=bounds[2];++c) {
                for (int d=-bounds[3]; d<=bounds[3];++d) {
                    const Vec v{a,b,c,d};
                    if (v<Vec{} || !integral(v) || (ideal_constrained && !even_norm(v))) continue;
                    const auto y=square(v);
                    if (y[0]<=target[0] && nonnegative(difference(target,y)))
                        squares.emplace_back(y,v==Vec{}?1:2);
                }
            }
        }
    }
    std::unordered_map<Vec,Wide,Hash> pairs;
    for (int i=0; i<(int)squares.size(); ++i) {
        const auto &x=squares[i].first;
        for (int j=0;j<=i;++j) {
            const auto &y=squares[j].first;
            const Vec z={x[0]+y[0],x[1]+y[1],x[2]+y[2],x[3]+y[3]};
            if (nonnegative(difference(target,z)))
                pairs[z]+=squares[i].second*squares[j].second*(i==j?1:2);
        }
    }
    Wide total=0;
    for (const auto& [z,count]:pairs) {
        const auto match=pairs.find(difference(target,z));
        if (match!=pairs.end()) {
            assert(count<=(std::numeric_limits<Wide>::max()-total)/match->second);
            total+=count*match->second;
        }
    }
    return total;
}
int main() {
    Vec t;
    while(std::cin>>t[0]>>t[1]>>t[2]>>t[3]) {
        std::cout<<number(t)<<'\n';
    }
}
