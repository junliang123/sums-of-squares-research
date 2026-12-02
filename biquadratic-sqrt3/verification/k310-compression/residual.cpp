#include "field.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>

using V = std::array<int,4>;
struct RootSquare { V root,value; };
using Z = std::int64_t;

V square(V x) {
    auto [a,b,c,d]=x;
    return {(a*a+3*b*b+field_s*c*c+(3*field_s)*d*d)/2,a*b+field_s*c*d,a*c+3*b*d,a*d+b*c};
}
V subtract(V a,V b) {
    for(int i=0;i<4;++i) a[i]-=b[i];
    return a;
}
std::vector<RootSquare> build_squares(int max_a) {
    std::map<V,V> known;
    int budget=2*max_a;
    for(int a=0;a*a<=budget;a+=2)
    for(int b=0;3*b*b+a*a<=budget;b+=2)
    for(int c=0;field_s*c*c+3*b*b+a*a<=budget;++c)
    for(int d=c%2;(3*field_s)*d*d+field_s*c*c+3*b*b+a*a<=budget;d+=2)
    for(int bs:{b,-b}) for(int cs:{c,-c}) for(int ds:{d,-d}) {
        V root={a,bs,cs,ds};
        known.emplace(square(root),root);
    }
    std::vector<RootSquare> squares;
    for(auto [value,root]:known) squares.push_back({root,value});
    return squares;
}

int main() {
    V t;
    int max_a=0;
    std::vector<V> targets;
    while(std::cin>>t[0]>>t[1]>>t[2]>>t[3]) {
        max_a=std::max(max_a,t[0]);
        targets.push_back(t);
    }
    auto all=build_squares(max_a);
    int range_c=max_a/3+2, range_d=max_a/5+2, width_d=2*range_d+1;
    std::vector<std::vector<int>> groups((2*range_c+1)*width_d);
    auto group=[&](int c,int d)->std::vector<int>&{return groups[(c+range_c)*width_d+d+range_d];};
    std::vector<int> rational_subfield, auxiliary;
    for(int i=0;i<int(all.size());++i) {
        auto [a,b,c,d]=all[i].value;
        group(c,d).push_back(i);
        if(all[i].root[2]==0 && all[i].root[3]==0) rational_subfield.push_back(i);
        if(c!=0 || d!=0) auxiliary.push_back(i);
    }
    // A positive-or-zero subfield residual is (A+B sqrt(3))/2.
    // Store every pair of subfield squares up to the same trace budget.
    int range_b=max_a, width_b=2*range_b+1;
    std::vector<std::array<int,2>> pairs((max_a+1)*width_b,{-1,-1});
    for(int i:rational_subfield) for(int j:rational_subfield) {
        if(j>i) break;
        int A=all[i].value[0]+all[j].value[0];
        if(A>max_a) continue;
        int B=all[i].value[1]+all[j].value[1];
        pairs[A*width_b+B+range_b]={i,j};
    }
    int done=0;
    auto try_target=[&](V target, std::array<int,5>& result) {
        for(int k:auxiliary) {
            V reduced=subtract(target,all[k].value);
            if(reduced[0]<0) break;
            for(int i=0;i<int(all.size());++i) {
                auto [a,b,c,d]=subtract(reduced,all[i].value);
                if(a<0) break;
                if(std::abs(c)>range_c || std::abs(d)>range_d) continue;
                for(int j:group(c,d)) {
                    int A=a-all[j].value[0];
                    if(A<0) break;
                    int B=b-all[j].value[1];
                    if(std::abs(B)>range_b) continue;
                    const auto& match=pairs[A*width_b+B+range_b];
                    if(match[0]>=0) {
                        result={k,i,j,match[0],match[1]};
                        return true;
                    }
                }
            }
        }
        return false;
    };
    for(V target:targets) {
        std::array<int,5> witness;
        if(!try_target(target,witness)) {
            std::cerr<<"unresolved";
            for(int n:target) std::cerr<<" "<<n;
            std::cerr<<"\n";
            return 1;
        }
        for(int n:target) std::cout<<n<<" ";
        for(int idx:witness) for(int n:all[idx].root) std::cout<<n<<" ";
        std::cout<<"\n";
        ++done;
    }
    std::cerr<<"witnesses "<<done<<"\n";
}
