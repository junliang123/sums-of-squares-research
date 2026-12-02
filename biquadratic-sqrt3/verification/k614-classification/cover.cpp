#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>

using Z = std::int64_t;
using I = __int128_t;
using V = std::array<int,4>;
using Point = std::array<int,2>;

// All coordinates represent half numerators in the radical basis.
V square(V root) {
    auto [a,b,c,d] = root;
    assert((a-d)%2==0 && (b-c)%2==0);
    return {(a*a+6*b*b+14*c*c+21*d*d)/2, a*b+7*c*d, a*c+3*b*d, a*d+2*b*c};
}

std::vector<V> squares(int max_a) {
    std::set<V> out;
    int budget=2*max_a;
    for(int a=0;a*a<=budget;++a)
    for(int b=0;6*b*b+a*a<=budget;++b) {
        for(int c=b%2;a*a+6*b*b+14*c*c<=budget;c+=2)
        for(int d=a%2;a*a+6*b*b+14*c*c+21*d*d<=budget;d+=2)
        for(int signed_b : {b,-b}) for(int signed_c : {c,-c}) for(int signed_d : {d,-d})
            out.insert(square({a,signed_b,signed_c,signed_d}));
    }
    return {out.begin(),out.end()};
}

bool dominates(Point x, Point y) {
    Z a=y[0]-x[0], b=y[1]-x[1];
    return a>=0 && a*a>=6*b*b;
}

void insert_minimal(std::vector<Point>& front, Point p) {
    for(auto f:front) if(dominates(f,p)) return;
    front.erase(std::remove_if(front.begin(),front.end(),[&](Point f){return dominates(p,f);}),front.end());
    front.push_back(p);
}

// A nonpositive value denotes a point outside the positive cone.
I norm16(int a,int b,int c,int d) {
    if(a<=0 || Z(a)*a<=6*Z(b)*b) return 0;
    Z p=Z(a)*a+6*Z(b)*b-14*Z(c)*c-21*Z(d)*d;
    Z q=2*(Z(a)*b-7*Z(c)*d);
    return p>0 ? I(p)*p-6*I(q)*q : 0;
}
Z ceil_div(Z x,Z y) {return x>=0?(x+y-1)/y:x/y;}

struct Column { int b, first, last; };
// Encode the three-square values A+B sqrt(6) in half-numerators.
std::vector<unsigned char> three_squares(int limit) {
    const int stride=2*limit+1;
    auto index=[&](int a,int b) { return a*stride+b+limit; };
    std::vector<Point> singles;
    for(int p=0;2*p*p<=limit;++p) {
        for(int q=0;2*p*p+12*q*q<=limit;++q) {
            int a=2*p*p+12*q*q, b=4*p*q;
            singles.push_back({a,b});
            if(b) singles.push_back({a,-b});
        }
    }
    std::sort(singles.begin(),singles.end());
    std::vector<unsigned char> pairs((limit+1)*stride),three(pairs.size());
    std::vector<Point> distinct;
    for(auto [a,b]:singles) for(auto [h,j]:singles) {
        if(a+h>limit) break;
        int at=index(a+h,b+j);
        if(!pairs[at]) { pairs[at]=1; distinct.push_back({a+h,b+j}); }
    }
    for(auto [a,b]:distinct) for(auto [h,j]:singles) {
        if(a+h>limit) break;
        three[index(a+h,b+j)]=1;
    }
    return three;
}
int main(int argc,char** argv) {
    if(argc!=3) return 2;
    Z limit=std::stoll(argv[1]);
    if(limit<=0 || limit>2000000000LL) throw std::runtime_error("norm limit out of range");
    int max_a=0;
    while(I(max_a+1)*(max_a+1)*(max_a+1)*(max_a+1)<=I(limit)*16*1764) ++max_a;
    int count;
    if(!(std::cin>>count) || count<=0) return 2;
    std::vector<std::array<Z,4>> walls;
    for(int k=0;k<count;++k) {
        V u;
        for(int& coord:u) if(!(std::cin>>coord)) return 2;
        V v=square(u);
        assert(v[0]>2);
        walls.push_back({v[0]-2,6*v[1],14*v[2],21*v[3]});
    }
    auto all=squares(max_a);
    const auto three=three_squares(max_a);
    const int stride=2*max_a+1;
    int cross_c=max_a/3+2, cross_d=max_a/4+2;
    int width=2*cross_d+1;
    std::vector<std::vector<Point>> singles((2*cross_c+1)*width);
    auto at=[&](int c,int d)->std::vector<Point>& {return singles[(c+cross_c)*width+d+cross_d];};
    std::vector<Point> occupied;
    for(auto [a,b,c,d]:all) {
        if(at(c,d).empty()) occupied.push_back({c,d});
        insert_minimal(at(c,d),{a,b});
    }
    Z total=0, two_plus_three=0, columns=0;
    // Difference rows record counts and coordinate sums at every height.
    std::vector<std::array<Z,4>> census(max_a+3);
    for(int c=0;14*Z(c)*c<=Z(max_a)*max_a;c+=2)
    for(int d=-cross_d;d<=cross_d;++d) {
        if(21*Z(d)*d>Z(max_a)*max_a) continue;
        std::vector<Column> ranges;
        for(int b=c%4;6*Z(b)*b<=Z(max_a)*max_a;b+=4) {
            Z low=501;
            for(auto [w,x,y,z]:walls) {
                low=std::max(low,ceil_div(-b*x-c*y-d*z,w));
                if(low>max_a) break;
            }
            if((low-d)%2) ++low;
            if(low>max_a) continue;
            // The cube and unit walls used here already cut out a strictly
            // positive polytope, but handling the cone explicitly also works.
            while(low<=max_a && norm16(int(low),b,c,d)<=0) low+=2;
            if(low>max_a || norm16(int(low),b,c,d)>16*I(limit)) continue;
            int left=0,right=(max_a-int(low))/2+1;
            while(left+1<right) {
                int mid=(left+right)/2;
                if(norm16(int(low)+2*mid,b,c,d)<=16*I(limit)) left=mid;
                else right=mid;
            }
            ranges.push_back({b,int(low),int(low)+2*left});
        }
        if(ranges.empty()) continue;
        std::vector<Point> front;
        for(auto [cc,dd]:occupied) {
            int oc=c-cc, od=d-dd;
            if(oc<cc || (oc==cc && od<dd) || std::abs(oc)>cross_c || std::abs(od)>cross_d) continue;
            for(auto first:at(cc,dd)) for(auto other:at(oc,od))
                if(first[0]+other[0]<=max_a)
                    insert_minimal(front,{first[0]+other[0],first[1]+other[1]});
        }
        for(auto [b,first,last]:ranges) {
            ++columns;
            total+=(last-first)/2+1;
            std::array<Z,4> contribution={1,b,c,d};
            for(int k=0;k<4;++k) {
                census[first][k]+=contribution[k];
                census[last+2][k]-=contribution[k];
            }
            int low=first;
            for(;low<=last;low+=2) {
                bool covered=false;
                for(auto [a0,b0]:front) {
                    assert((b-b0)%4==0 && (low-a0)%2==0);
                    if(low>=a0 && std::abs(b-b0)<=max_a && three[(low-a0)*stride+b-b0+max_a]) { covered=true; break; }
                }
                if(covered) { ++two_plus_three; continue; }
                std::cout<<low<<' '<<b<<' '<<c<<' '<<d<<'\n';
            }
        }
    }
    std::ofstream heights(argv[2]);
    if(!heights) return 2;
    Z sum=0;
    for(int a=501;a<=max_a;++a) {
        heights<<a;
        for(int k=0;k<4;++k) {
            census[a][k]+=census[a-2][k];
            heights<<" "<<census[a][k];
        }
        heights<<"\n";
        sum+=census[a][0];
    }
    assert(sum==total);
    std::cerr<<"max_a "<<max_a<<" columns "<<columns<<" candidates "<<total
             <<" two_plus_three "<<two_plus_three<<" left "<<total-two_plus_three<<"\n";
}
