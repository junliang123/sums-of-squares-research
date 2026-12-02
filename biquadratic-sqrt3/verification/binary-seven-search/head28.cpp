#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using Z=std::int64_t;
using I=__int128_t;
constexpr int a=28,h=3;
constexpr Z norm_a=676;

int isqrt(int n) {int r=static_cast<int>(std::sqrt(n));while((r+1)*(r+1)<=n)++r;while(r*r>n)--r;return r;}
int nearest(Z m,Z n) {return int(m>=0?(m+n/2)/n:-((-m+n/2)/n));}
int valuation(Z& value,int p) {int v=0;while(value%p==0){value/=p;++v;}return v;}
int power_mod(Z a,int e,int p) {Z r=1;a=(a%p+p)%p;while(e){if(e&1)r=r*a%p;a=a*a%p;e/=2;}return int(r);}
bool minus_det_square(Z g,int p) {
    Z n=-g;int k=valuation(n,p);
    return k%2==0 && (p==2?(n%8+8)%8==1:power_mod(n,(p-1)/2,p)==1);
}
int hilbert(Z x,Z y,int p) {
    int a=valuation(x,p), b=valuation(y,p);
    if(p==2){
        int u=(x%8+8)%8,v=(y%8+8)%8;
        return 1-2*((((u-1)/2)*((v-1)/2)+a*((v*v-1)/8)+b*((u*u-1)/8))%2);
    }
    int parity=a*b*((p-1)/2)+a*(power_mod(y,(p-1)/2,p)!=1)+b*(power_mod(x,(p-1)/2,p)!=1);
    return 1-2*(parity%2);
}

bool local_ok(Z g,int p,int x,int d,Z head3) {
    if(!minus_det_square(g,p))return true;
    std::array<Z,4> diag={x,Z(x)*d,d*head3,head3*g};
    int hasse=1;
    for(int i=0;i<4;++i)for(int j=0;j<i;++j)hasse*=hilbert(diag[i],diag[j],p);
    return hasse==hilbert(g,-1,p);
}
bool embeds(Z g,int x,int d,Z aa,Z bb,Z cc) {
    if(x==1){while(g%4==0)g/=4;return g%8!=7;} // The leading binary block is I2 over Q.
    if(!local_ok(g,2,x,d,aa))return false;
    // Away from d the upper binary block has rank 2. The whole matrix
    // has rank >=3 if any entry of its Schur complement is a unit.
    Z possible=std::gcd(g,Z(d)*std::gcd(aa,std::gcd(std::abs(bb),cc)));
    while(possible%2==0)possible/=2;
    for(int p=3;Z(p)*p<=possible;p+=2)if(possible%p==0){
        if(!local_ok(g,p,x,d,aa))return false;
        while(possible%p==0)possible/=p;
    }
    return possible==1 || local_ok(g,int(possible),x,d,aa);
}

struct Witness {int method,x,y,j,t;};
// method 1: rank-four lift, 2: singular positive semidefinite lift.
Witness test_pair(int x,int j,int t,int c,int e,int u,int v,int window,bool& has_lift) {
    int p=a-3*x,d=p*x-h*h;
    Z l=u-3*j,m=v-t;
    if(d==0){
        // x=9,p=1,h=3, so the second head vector is three times the first.
        if(t!=3*l || j!=3*m)return {};
        for(int y=0;y<=c/3;++y){
            Z aa=c-3*y-l*l,cc=y-m*m,bb=e-l*m;
            if(aa>=0 && cc>=0 && aa*cc>=bb*bb)return {2,x,y,j,t};
        }
        return {};
    }
    Z P=x*l*l-2*h*l*t+Z(p)*t*t;
    Z Q=x*m*m-2*h*m*j+Z(p)*j*j;
    Z R=x*l*m-h*(l*j+m*t)+Z(p)*t*j;
    Z bb=Z(d)*e-R;
    int center=nearest(Z(d)*c+3*Q-P,6*d);
    int max_step=window<0?std::max(std::abs(center),std::abs(c/3-center)):window;
    for(int step=0;step<=max_step;++step)for(int sign:{1,-1}){
        if(step==0 && sign<0)continue;
        int y=center+sign*step;
        if(y<0 || y>c/3)continue;
        Z aa=Z(d)*(c-3*y)-P,cc=Z(d)*y-Q;
        if(aa<0 || cc<0)continue;
        Z delta=aa*cc-bb*bb;
        if(delta<0)continue;
        has_lift=true;
        if(delta==0)return {2,x,y,j,t};
        assert(delta%d==0 && aa>0);
        if(embeds(delta/d,x,d,aa,bb,cc))return {1,x,y,j,t};
    }
    return {};
}

Witness classify(int c,int e,int u,int v) {
    bool has_lift=false;
    int b0=28*u-18*v,b1=28*v-6*u;
    for(int radius:{1,-1})for(int x=1;x<=9;++x){
        int z0=nearest(x*b0+h*b1,norm_a), t0=nearest(h*b0+3*x*b1,norm_a);
        int bj=isqrt(x*(c/3)), bt=isqrt(x*c);
        int lo_j=radius<0?-bj:std::max(-bj,z0-radius);
        int hi_j=radius<0?bj:std::min(bj,z0+radius);
        int lo_t=radius<0?-bt:std::max(-bt,t0-radius);
        int hi_t=radius<0?bt:std::min(bt,t0+radius);
        for(int j=lo_j;j<=hi_j;++j)for(int t=lo_t;t<=hi_t;++t){
            auto w=test_pair(x,j,t,c,e,u,v,radius<0?-1:2,has_lift);
            if(w.method)return w;
        }
    }
    return {has_lift?7:0,0,0,0,0};
}
int main() {
    std::vector<Z> by_x(10),by_method(8);
    Z targets=0, residues=0;
    for(int u=-23;u<=23;++u)for(int v=-17;v<=17;++v){
        int b0=28*u-18*v,b1=28*v-6*u;
        if(b0< -338 || b0>=338 || b1< -338 || b1>=338)continue;
        ++residues;
        for(int c=1;c<=450;++c)for(int e=-c/3;e<=c/3;++e){
            Z d=28*c+36*e-u*u-3*v*v;
            Z f=56*e+6*c-2*u*v;
            Z nd=d*d-3*f*f;
            if(d<=0 || nd<=0 || nd>=58*58*norm_a)continue;
            // (28-6r)^2=892-336r.
            Z U=892*d-1008*f,V=892*f-336*d;
            if(2*std::abs(V)>U)continue;
            ++targets;
            auto w=classify(c,e,u,v);
            ++by_method[w.method];++by_x[w.x];
            std::cout<<u<<' '<<v<<' '<<c<<' '<<e<<' '<<w.method<<' '<<w.x<<' '<<w.y<<' '<<w.j<<' '<<w.t<<'\n';
        }
    }
    assert(residues==norm_a);
    std::cerr<<residues<<' '<<targets;
    for(Z n:by_method)std::cerr<<' '<<n;
    for(Z n:by_x)std::cerr<<' '<<n;
    std::cerr<<"\n";
}
