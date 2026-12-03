// Independently verify the integer certificates while the finite search emits them.
#include <set>
#include <tuple>
#define VERIFY_RAYS
#define main frontier_standalone_main
#include "../binary-third-heads/frontier.cpp"
#undef main
#ifdef NDEBUG
#error "The certificate checks must remain enabled."
#endif

using Matrix = std::array<std::array<I,4>,4>;
Caps active_caps;
std::uint64_t target_sum=0;
std::ofstream witness_out;

I minor3(const Matrix& g, int row, int col) {
    int rows[3], cols[3], i=0, j=0;
    for(int k=0;k<4;++k) {
        if(k!=row)rows[i++]=k;
        if(k!=col)cols[j++]=k;
    }
    const auto &p=g[rows[0]], &q=g[rows[1]], &s=g[rows[2]];
    const int b=cols[0], c=cols[1], d=cols[2];
    return p[b]*(q[c]*s[d]-q[d]*s[c])
           -p[c]*(q[b]*s[d]-q[d]*s[b])+p[d]*(q[b]*s[c]-q[c]*s[b]);
}

bool candidate(int a,int h,const Target& f,int c) {
    const I u=f.u,v=f.v,e=f.e;
    const I n=I(a)*a-12LL*h*h;
    const int cap=active_caps[16*(u&1)+8*(v&1)+2*(c&3)+(e&1)];
    // D=AC-B^2 and H=D/A^2. Both checks are exact in Z[sqrt(3)].
    const I d=I(a)*c+12*h*e-u*u-3*v*v, b=2*(a*e+h*c-u*v);
    const I nd=d*d-3*b*b;
    if(d<=0 || 16*nd<n*n || nd>=I(cap)*cap*n)return false;
    const I r=I(a)*a+12LL*h*h, s=-4LL*a*h;
    if(d*r+3*b*s < 2*std::abs(d*s+b*r))return false;
    for(int i=-1;i<=1;++i)for(int j=-1;j<=1;++j) {
        const I k=i*i+3*j*j, l=2*i*j;
        const I aa=c+a*k+6*h*l+2*(u*i+3*v*j);
        const I bb=2*e+2*h*k+a*l+2*(u*j+v*i);
        if(aa<=0 || aa*aa-3*bb*bb<n)return false;
    }
    return true;
}

void audit_ray(int a,int h,const Target& f,const Cert& w,int size) {
    const auto [u,v,c,e]=f;
    const auto [x,y,z,t]=w;
    assert(a>0 && a<=298 && h>0 && 4*h<=a && std::abs(u)<375 && std::abs(v)<225);
    assert(c>0 && c<=810 && std::abs(e)<=240 && size>0 && size<=204 && c+4*(size-1)<=810);
    assert(x>=0 && 3*x<=a && y>=0 && 3*y<=c && std::abs(z)<=300 && std::abs(t)<=400);
    if(witness_out.is_open()){
        for(int k:{u,v,c,e,size,x,y,z,t}){
            assert(-32768<=k && k<32768);
            unsigned bits=unsigned(k)&65535;
            witness_out.put(char(bits&255));witness_out.put(char(bits>>8));
        }
        assert(witness_out);
    }
    const I n=I(a)*a-12LL*h*h;
    for(I j:{I(a)*u-6LL*h*v,I(a)*v-2LL*h*u})assert(-n<=2*j && 2*j<n);
    Matrix g={{{a-3*x,h,u-3*z,v-t},{h,x,t,z},{u-3*z,t,c-3*y,e},{v-t,z,e,y}}};
    assert(g[0][0]>0 && g[0][0]*g[1][1]>g[0][1]*g[0][1] && minor3(g,3,3)>0);
    I content=0, determinant=0;
    for(int j=0;j<4;++j) {
        const I minor=minor3(g,2,j);
        content=std::gcd(content,minor);
        determinant+=(j%2?-1:1)*g[2][j]*minor;
    }
    assert(determinant>0 && content>0 && (content&(content-1))==0);
    const int input=((((a%4*2+h%2)*2+(u&1))*2+(v&1))*4+(c&3))*2+(e&1);
    const int output=(((x%4)*4+(y%4))*2+(z&1))*2+(t&1);
    assert(seed[input][output]);
    for(int i=0;i<size;++i){
        std::uint64_t fingerprint=14695981039346656037ULL;
        for(int item:{a,h,u,v,c+4*i,e})fingerprint=(fingerprint^std::uint64_t(item))*1099511628211ULL;
        target_sum+=fingerprint;
    }
    // Check both included endpoints and the first excluded element on each side.
    assert(size>0 && candidate(a,h,f,c) && candidate(a,h,f,c+4*(size-1)));
    assert(!candidate(a,h,f,c-4) && !candidate(a,h,f,c+4*size));
}

int main(int argc,char** argv) {
    assert(argc==7);
    std::ifstream config(argv[5]);
    for(int& v:active_caps){config>>v;assert(config);}
    if(std::string(argv[2])=="--replay"){
        const int a=std::stoi(argv[3]), h=std::stoi(argv[4]);
        std::ifstream bits(argv[1],std::ios::binary);
        for(auto& row:seed)for(auto& v:row){int b=bits.get();assert(b==0 || b==1);v=b==1;}
        assert(bits.peek()==EOF);
        std::ifstream file(argv[6],std::ios::binary);
        assert(file);
        std::set<std::tuple<int,int,int,int>> seen;
        I count=0;
        while(file.peek()!=EOF){
            int k[9];
            for(int& value:k){
                int low=file.get(),high=file.get();assert(low!=EOF && high!=EOF);
                value=low+256*high;if(value>=32768)value-=65536;
            }
            const Target form={k[0],k[1],k[2],k[3]};
            const Cert lift={k[5],k[6],k[7],k[8]};
            assert(seen.emplace(form.u,form.v,form.e,form.c&3).second);
            audit_ray(a,h,form,lift,k[4]);count+=k[4];
        }
        std::cout<<seen.size()<<" "<<count<<" "<<target_sum<<"\n";
        return 0;
    }
    assert(std::string(argv[2])=="--head");
    witness_out.open(argv[6],std::ios::binary);assert(witness_out);
    const int status=frontier_standalone_main(6,argv);
    witness_out.close();assert(witness_out);
    std::cout<<"S "<<target_sum<<"\n";
    return status;
}
