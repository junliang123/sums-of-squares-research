// Independent direct-matrix checks alongside every K-balanced uniform-cap ray.
#define VERIFY_RAYS
#define main unverified_main
#include "frontier.cpp"
#undef main
#ifdef NDEBUG
#error Certificate assertions must be enabled
#endif
using Matrix = std::array<std::array<I,4>,4>;
int uniform_cap;

I determinant3(const Matrix& g,int row,int col) {
    std::array<I,9> v{};
    int pos=0;
    for(int i=0;i<4;++i)if(i!=row)
        for(int j=0;j<4;++j)if(j!=col)v[pos++]=g[i][j];
    return v[0]*(v[4]*v[8]-v[5]*v[7])+v[1]*(v[5]*v[6]-v[3]*v[8])
          +v[2]*(v[3]*v[7]-v[4]*v[6]);
}
bool retained(int a,int h,const Target& f,int c){
    // Rebuild D=AC-B^2. The balanced K=D/A has numerator D times conjugate A.
    I n=a*a-12*h*h,d=I(a)*c+12*h*f.e-I(f.u)*f.u-3*I(f.v)*f.v;
    I b=2*(I(a)*f.e+h*c-I(f.u)*f.v),nd=d*d-3*b*b;
    if(d<=0 || 16*nd<n*n || nd>=I(uniform_cap)*uniform_cap*n)return false;
    if(a*d-6*h*b<2*std::abs(a*b-2*h*d))return false;
    for(int s=-1;s<=1;++s)for(int t=-1;t<=1;++t){
        int square=s*s+3*t*t,radical=2*s*t;
        I g=c+a*square+6*h*radical+2*(s*f.u+3*t*f.v);
        I r=2*f.e+a*radical+2*h*square+2*(s*f.v+t*f.u);
        if(g<=0 || g*g-3*r*r<n)return false;
    }
    return true;
}
void audit_ray(int a,int h,const Target& f,const Cert& w,int length){
    auto [u,v,c,e]=f;
    auto [x,y,z,t]=w;
    Matrix g={{{a-3*x,h,u-3*z,v-t},{h,x,t,z},{u-3*z,t,c-3*y,e},{v-t,z,e,y}}};
    I det=0,k=0;
    for(int j=0;j<4;++j){
        I minor=determinant3(g,2,j);
        k=std::gcd(k,minor);
        det+=(j%2?-1:1)*minor*g[2][j];
    }
    assert(g[0][0]>0 && g[0][0]*x>h*h && determinant3(g,3,3)>0 && det>0);
    assert(k>0 && (k&(k-1))==0);
    int input=(a&3)*64+(h&1)*32+(u&1)*16+(v&1)*8+(c&3)*2+(e&1);
    int output=(x&3)*16+(y&3)*4+(z&1)*2+(t&1);
    assert(seed[input][output]);
    assert(retained(a,h,f,c) && retained(a,h,f,c+4*(length-1)));
    assert(!retained(a,h,f,c-4) && !retained(a,h,f,c+4*length));
}
int main(int argc,char** argv){
    assert(argc==6 && std::string(argv[2])!="--head");
    uniform_cap=std::atoi(argv[4]);
    return unverified_main(argc,argv);
}
