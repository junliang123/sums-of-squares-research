#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Mask = unsigned int;
constexpr int cap = 7000000;

long long mod_power(int x,int exponent,int p) {
    long long power = 1, base = x % p;
    while (exponent) {
        if (exponent & 1) power = power*base % p;
        base = base*base % p;
        exponent >>= 1;
    }
    return power;
}

// Assign every prime below length now, including all singleton-intersection choices.
// Only primes >=length are admitted as one-position fillers at the leaf.
struct Cover {
    int length;
    std::vector<int> primes;
    int best = cap+1;
    void visit(unsigned i, Mask todo, int price) {
        if (!todo) {best=std::min(best,price); return;}
        int p=primes.at(i);
        if (p>=length) {
            for (;todo;todo&=todo-1) {
                p=primes.at(i++);
                if (price>(best-1)/p) return;
                price*=p;
            }
            best=std::min(best,price);
            return;
        }
        if (price<=(best-1)/p) {
            for (int r=0;r<p;r++) {
                Mask mask=0;
                for (int j=r;j<length;j+=p) mask |= 1U<<j;
                if (todo&mask) visit(i+1,todo&~mask,price*p);
            }
        }
        visit(i+1,todo,price);
    }
};

int periodic_gap(int radical, const std::vector<int>& double_primes, unsigned i,
                 std::vector<int>& extra) {
    if (i<double_primes.size()) {
        int result=0;
        for (int r=1;r<double_primes[i];r++) {
            extra[i]=r;
            result=std::max(result,periodic_gap(radical,double_primes,i+1,extra));
        }
        return result;
    }
    int blocked=0, highest=0;
    for (int j=0;j<2*radical;j++) {
        bool ok=std::gcd(j,radical)==1;
        for (unsigned k=0;ok && k<extra.size();k++) ok=j%double_primes[k]!=extra[k];
        blocked=ok ? 0 : blocked+1;
        highest=std::max(highest,blocked);
    }
    return highest+1;
}

int main() {
    std::vector<int> primes;
    for (int p=3;p<1500;p+=2) {
        bool prime=true;
        for (int j=3;j*j<=p;j+=2) if(p%j==0){prime=false;break;}
        if(prime) primes.push_back(p);
    }
    int ycases=0,tcases=0;
    char kind;
    while (std::cin>>kind) {
        if(kind=='Y') {
            int d,n;std::cin>>d>>n;
            std::vector<int> eligible;
            for(int p:primes) if(mod_power(d,(p-1)/2,p)==p-1) eligible.push_back(p);
            // Integer-square d has no anisotropic odd prime.
            for (int len=1;len<=n;len++) {
                int reported;std::cin>>reported;
                if(eligible.empty()) {assert(n==1 && reported==cap+1); continue;}
                assert(eligible.size()>std::size_t(n+10));
                Cover problem{len,eligible};
                problem.visit(0,(1U<<len)-1,1);
                assert(reported<=problem.best);
                ycases++;
            }
        } else {
            assert(kind=='T');
            int radical,k,reported;std::cin>>radical>>k>>reported;
            std::vector<int> pp(k),extra(k);for(int& p:pp)std::cin>>p;
            assert(periodic_gap(radical,pp,0,extra)==reported);
            tcases++;
        }
    }
    std::cout<<ycases<<" "<<tcases<<"\n";
}
