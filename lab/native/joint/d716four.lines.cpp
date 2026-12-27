// d=7，j=1,6 的三项、四项构造。编号 9111 时省去模 5 记录。C++17，使用有符号 128 位整数。
#include "cones.hpp"
#include "direction.hpp"
vector<M> rotations3={
{V{1,-2,-2},V{2,-1,2},V{2,2,-1}},
{V{1,-2,2},V{2,-1,-2},V{2,2,1}},
{V{1,2,-2},V{2,-2,-1},V{2,1,2}},
{V{1,2,2},V{2,-2,1},V{2,1,-2}},
};
vector<M> rotations5={
{V{3,-4,0},V{0,0,5},V{4,3,0}},
{V{3,4,0},V{0,0,5},V{4,-3,0}},
{V{5,0,0},V{0,3,-4},V{0,4,3}},
{V{5,0,0},V{0,3,4},V{0,4,-3}},
{V{3,0,-4},V{0,5,0},V{4,0,3}},
{V{3,0,4},V{0,5,0},V{4,0,-3}},
};
vector<M> rotations7={
{V{3,-2,6},V{2,-6,-3},V{6,3,-2}},
{V{3,-2,-6},V{2,-6,3},V{6,3,2}},
{V{3,6,-2},V{2,-3,-6},V{6,-2,3}},
{V{3,6,2},V{2,-3,6},V{6,-2,-3}},
{V{3,-6,-2},V{2,3,-6},V{6,2,3}},
{V{3,-6,2},V{2,3,6},V{6,2,-3}},
{V{3,2,6},V{2,6,-3},V{6,-3,-2}},
{V{3,2,-6},V{2,6,3},V{6,-3,2}},
};
vector<M> starts;
V wt;
int target,den=1,coeff;
V q;
int K,ram,base,R=7;
vector<M> A5,A7;
Z Q(V x){Z u=0;for(int i=0;i<3;i++)u+=q[i]*x[i]*x[i];return u;}
V proj(V x,int d,int p){
    if(p==5&&ram==9)return V{};

    x=red(x,d);
    for(auto a:x)if(a%p)return red(scale(x,inv(int(a),d)),d);
    abort();
}
vector<M> A3;
vector<M> dirs(V u,int p){
    vector<M> out;
    for(auto const& B:p==3?A3:p==5?A5:A7)
        if(red(act(B,u),p)==V{})out.push_back(B);
    assert(out.size()==(p==ram?1:2));return out;
}
struct S{
    V r,u,v;
    bool operator<(S const& x)const{return tie(r,u,v)<tie(x.r,x.u,x.v);}
    bool operator==(S const& x)const{return r==x.r&&u==x.u&&v==x.v;}
    V& get(int p){return p==3?u:p==5?v:r;}
};
struct Hash{
    size_t operator()(S const& s)const{
        size_t a=0;
        for(auto v:{s.r,s.u,s.v})for(auto x:v)a=a*521+x;
        return a^(a>>27);
    }
};
using Set=unordered_set<S,Hash>;
vector<M> canonical[7][7][7];
void initialize(){
    for(auto A:{A3,A5,A7})for(auto B:A){
        int p=(A.size()==6?5:A.size()==4?3:7);
        for(int i=0;i<3;i++){
            assert(Q(act(B,I[i]))==q[i]*p*p);
            for(int j=0;j<i;j++){
                V t=I[i];t[j]=1;
                assert(Q(act(B,t))==(q[i]+q[j])*p*p);
            }
            assert(B[i][0]%2==0||i==0);
        }
    }
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)for(int k=0;k<7;k++){
        V r{ i,j,k },mn{7,7,7};
        auto& L=canonical[i][j][k];
        for(int t=0;t<(wt[0]==wt[2]?6:2);t++)for(int u=0;u<8;u++){
            M G=I;
            if(t/2)swap(G[0],G[t/2]);if(t%2)swap(G[1],G[2]);
            for(int b=0;b<3;b++)if((u>>b)&1)G[b]=scale(G[b],-1);
            V w=red(act(G,r),7);
            if(w<mn){L.clear();mn=w;}
            if(w==mn)L.push_back(G);
        }
    }
}
pair<S,M> representative(S x,int d,int f,int h=0){
    if(h==0)h=R;
    auto& L=canonical[x.r[0]%7][x.r[1]%7][x.r[2]%7];
    pair<S,M> out;bool fresh=true;
    for(auto const& G:L){
        S y{red(act(G,x.r),h),proj(act(G,x.u),d,3),proj(act(G,x.v),f,5)};
        if(fresh||y<out.first){out={y,G};fresh=false;}
    }
    return out;
}
// 3 恰除范数时合并其唯一的 3 邻居。
M refl(V u){
    V a{1,1,1};
    for(int i=1;i<3;i++)if((u[0]-u[i])%3)a[i]=-1;
    assert((u[0]*u[1]*u[2])%3);
    M A=I;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)A[i][j]=3*A[i][j]-2*a[i]*a[j];
    return A;
}
S conjugate3(S x,M A,int h){
    x.r=red(scale(act(A,x.r),inv(3,h)),h);x.v=act(A,x.v);
    return x;
}
pair<S,M> canon(S x,int d,int f,int h=0){
    if(!h)h=R;
    auto a=representative(x,d,f,h);
    if(ram!=3)return a;
    M A=refl(x.u);
    auto b=representative(conjugate3(x,A,h),d,f,h);
    if(b.first<a.first)return {b.first,mul(b.second,A)};
    return a;
}
Set start(){
    Set out;
    for(int i=0;i<343;i++){
        V r{i%7,(i/7)%7,i/49};
        if((Q(r)-K)%7||r==V{})continue;
        for(int v=0;v<125;v++){
            V z{v%5,(v/5)%5,v/25};
            if(ram==9?v!=0:ram==5?v==0||Q(z)%5!=0:Q(z)%5!=1&&Q(z)%5!=4)continue;
            for(int j=0;j<27;j++){
                V u{j%3,(j/3)%3,j/9};
                if(ram==3?j!=0&&Q(u)%3==0:Q(u)%3==2)out.insert(canon({r,u,z},3,5).first);
            }
        }
    }
    return out;
}
S advance(S s,int d,int f,M B,int p){
    s.r=act(B,s.r);s.u=act(B,s.u);s.v=act(B,s.v);
    auto& a=s.get(p);a=divp(a,p);
    if(p!=7)s.r=scale(s.r,inv(p,R));
    s.r=red(s.r,R);
    return s;
}
vector<pair<S,M>> nexts(S s,int d,int f,int p,M B){
    S x=advance(s,d,f,B,p);
    V w{};
    for(auto v:tr(B))if(red(v,p)!=V{})w=v;
    assert(w!=V{});
    int h=p==3?d/3:p==5?f/5:R/7;
    vector<pair<S,M>> E;
    for(int i=0;i<p;i++){
        S y=x;auto& a=y.get(p);
        for(int j=0;j<3;j++)a[j]+=h*i*w[j];
        y.r=red(y.r,R);assert((Q(y.r)-K)%R==0);
        auto [z,G]=canon(y,d,f);
        E.push_back({z,mul(G,B)});
    }
    return E;
}
Set raiseLevel(Set const& old,int d,int f,int p){
    int d1=p==3?d*p:d,f1=p==5?f*p:f;
    Set out;
    for(S s:old){
        V v=s.get(p);
        int i=0;while(v[i]%p==0)i++;
        assert(p==7||v[i]==1);
        int h=p==3?d:p==5?f:R;
        for(int a=0;a<p;a++)for(int b=0;b<p;b++){
            S y=s;auto& z=y.get(p);
            z[(i+1)%3]+=a*h;z[(i+2)%3]+=b*h;
            if(p==7){while((Q(z)-K)%(R*7))z[i]+=R;assert(z[i]<R*7);}
            bool ok=true;
            for(auto& B:dirs(z,p))
                if(!old.count(canon(advance(y,d1,f1,B,p),d,f).first)){
                    ok=false;break;
                }
            if(ok)out.insert(canon(y,d1,f1,p==7?R*7:R).first);
        }
    }
    return out;
}


vector<M> masks[7][7][7];
void make_masks(){
    V w=wt;
    for(int i=0;i<343;i++){
        V r{i%7,(i/7)%7,i/49};
        if((Q(r)-K)%7||r==V{})continue;
        for(auto C:starts){
            V t=red(scale(act(C,r),inv(den,7)),7);
            for(int m=0;m<8;m++){
                V b{};M W=C;
                for(int j=0;j<3;j++){
                    int e=(m>>j)&1?-1:1;
                    b[j]=((4*t[j]*e)%7+7)%7;
                    W[j]=scale(W[j],e);
                }
                if(dot(b,w)%7!=1)continue;
                vector<int> a;
                for(int j=0;j<3;j++)for(int l=0;l<w[j];l++)a.push_back(b[j]);
                int c=49*int(a.size())-24;
                for(int j=0;j<int(a.size());j++)for(int l=0;l<j;l++)c-=8*(a[j]*a[l]%7);
                if(c==target){
                    int k=0;while(!t[k])k++;
                    for(int j=0;j<3;j++)if(!t[j])W[j]=W[k];
                    auto& Z=masks[r[0]][r[1]][r[2]];
                    if(find(Z.begin(),Z.end(),W)==Z.end())Z.push_back(W);
                }
            }
        }
    }
}
bool scan7(Region& P,M B,V r,int h){
    for(auto s:masks[r[0]%7][r[1]%7][r[2]%7]){
        subtract(P,mul(s,B));
        if(P.empty())return false;
    }
    if(h>7)for(auto& A:dirs(r,7)){
        M C=mul(A,B);
        bool skip=true;for(auto a:C)if(red(a,7)!=V{})skip=false;
        if(!skip&&!scan7(P,C,red(divp(act(A,r),7),h/7),h/7))return false;
    }
    return true;
}
bool scan5(Region& P,M B,V r,V v,int f){
    if(!scan7(P,B,r,R))return false;
    if(ram!=9&&f>1)for(auto& A:dirs(v,5)){
        M C=mul(A,B);
        bool skip=true;for(auto a:C)if(red(a,5)!=V{})skip=false;
        if(!skip&&!scan5(P,C,red(scale(act(A,r),inv(5,R)),R),divp(act(A,v),5),f/5))return false;
    }
    return true;
}
bool scan(Region& P,M B,V r,V u,V v,int d,int f,int last=-1){
    if(!scan5(P,B,r,v,f))return false;
    if(d>1)for(auto A:dirs(u,3)){
        M H=mul(A,B);bool skip=true;for(auto v:H)if(red(v,3)!=V{})skip=false;
        if(!skip&&!scan(P,H,red(scale(act(A,r),inv(3,R)),R),divp(act(A,u),3),red(act(A,v),f),d/3,f))
            return false;
    }
    return true;
}

Set trim(Set const& L,int d,int f){
    Set now=L;
    for(;;){
        Set out;
        for(S s:now){
            bool ok=true;
            for(int p:{3,5,7}){
                if(!ok)break;
                if(p!=base&&p!=7)continue;
                for(auto& B:dirs(s.get(p),p)){
                    bool some=false;
                    for(auto& e:nexts(s,d,f,p,B))if(now.count(e.first)){some=true;break;}
                    if(!some){ok=false;break;}
                }
            }
            if(ok)out.insert(s);
        }
        if(out.size()==now.size())return out;
        now=move(out);
    }
}
using P3=array<int,3>;
struct Face{P3 p,n;};
P3 tiny(V x){
    for(auto a:x)assert(abs(a)<1000000000LL);
    return {int(x[0]),int(x[1]),int(x[2])};
}
inline Z lowdot(P3 a,P3 b){return Z(a[0])*b[0]+Z(a[1])*b[1]+Z(a[2])*b[2];}
struct Cube{
    unsigned point;
    int len;
    int mask;
    int hint[6];
    bool active=true;
};
struct Arc{
    int st,mt;
};
struct Row{
    S s;
    int a,b;
    vector<Arc> E[6];
};
bool chk(Face const* X,int i,Face const* Y,int j){
    for(int a=0;a<i;a++){
        int b=0;for(;b<j;b++)if(lowdot(X[a].n,Y[b].p)>0)break;
        if(b==j)return false;
    }
    return true;
}
M dual(M T){

    return T;
}
P3 sendP(M const& A,const P3& x){
    V z{};
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)z[i]+=A[i][j]*x[j];
    return tiny(z);
}
int place(Face* y,int n,const Face* a,const M& H,const M& U){
    int pos[3]={0},neg[3]={0};
    for(int i=0;i<n;i++){
        P3 z=y[i].p=sendP(H,a[i].p);y[i].n=sendP(U,a[i].n);
        for(int j=0;j<3;j++){
            pos[j]|=z[j]>0;neg[j]|=z[j]<0;
        }
    }
    int mask=255;const int plus[3]={0x55,0x33,0x0f};
    for(int k=0;k<3;k++){
        if(!pos[k])mask&=255^plus[k];
        if(!neg[k])mask&=plus[k];
    }
    return mask;
}
using Mask=__uint128_t;
V line[12],pr[12];
M R11[12];
Mask through[12],allowed[4096],full=0,bit[12][12];
void init11(){
  int l=0;
  for(int i=0;i<3;i++)for(int s:{-1,1})for(int t:{-1,1}){
    V a{1,s,t};a[i]*=3;
    line[l]=a;pr[l]=proj(a,11,11);
    M B=I;for(int r=0;r<3;r++)for(int j=0;j<3;j++)B[r][j]=11*B[r][j]-2*a[r]*a[j];
    R11[l++]=B;
  }
  int n=0;
  for(int i=0;i<12;i++)for(int j=0;j<i;j++){
    Mask b=Mask(1)<<n++;
    bit[i][j]=bit[j][i]=b;through[i]|=b;through[j]|=b;full|=b;
    for(int k=0;k<4096;k++)if((k>>i&1)&&(k>>j&1))allowed[k]|=b;
  }
}
int which(V a){
    auto p=proj(a,11,11);for(int i=0;i<12;i++)if(pr[i]==p)return i;
    abort();
}
struct Move{
    Mask tab[9][256]{};
    Move(M T){
        int h[12];
        for(int i=0;i<12;i++)h[which(act(T,line[i]))]=i;
        int n=0;
        for(int i=0;i<12;i++)for(int j=0;j<i;j++){
            for(int b=0;b<256;b++)if((b>>(n%8))&1)tab[n/8][b]|=bit[h[i]][h[j]];
            n++;
        }
    }
    Mask operator()(Mask a)const{
        Mask r=0;
        for(int k=0;k<9;k++){r|=tab[k][int(a&255)];a>>=8;}
        return r;
    }
};
struct Item {int lo,hi;S s;};
struct Part {int start;int n,mask;};
struct Dest {int a[6];};
Set check11(Set const& L,int d,int f){
  vector<Item> row;vector<Face>P;vector<Part>C;
  unordered_map<S,int,Hash> index;
  P.reserve(5000000);C.reserve(1300000);
  for(auto s:L){
    Region X=octants(true);
    if(!scan(X,I,s.r,s.u,s.v,d,f))continue;
    int lo=C.size();
    for(auto& poly:X){
        OrientedCell c(poly);
        int oct=0;
        for(int j=0;j<3;j++)for(auto& y:c.poly)if(y[j]){if(y[j]<0)oct|=1<<j;break;}
        assert(c.poly.size()<128);
        C.push_back({int(P.size()),int(c.poly.size()),1<<oct});
        for(int i=0;i<int(c.poly.size());i++)P.push_back({tiny(c.poly[i]),tiny(c.ns[i])});
    }
    index[s]=int(row.size());row.push_back({lo,int(C.size()),s});
    if(C.size()>1230000||P.size()>4970000)exit(3);
  }
  cerr<<"cells "<<C.size()<<" points "<<P.size()<<endl;
  vector<M> mats;vector<Move> trans;
  map<M,int> mt;
  auto code=[&](M T){
    auto it=mt.find(T);if(it!=mt.end())return it->second;
    int i=mats.size();mats.push_back(T);trans.emplace_back(T);mt[T]=i;assert(i<1024);return i;
  };
  vector<Dest>E(C.size());
  vector<unsigned> dst;dst.reserve(49000000);
  Face Y[128];
  for(auto w:row){
    using A=tuple<int,M,int>;
    vector<A> route[5];int k=0;
    for(int p:{base,7})for(auto B:dirs(w.s.get(p),p)){
        for(auto& [z,T]:nexts(w.s,d,f,p,B)){
            auto it=index.find(z);if(it!=index.end())route[k].push_back({it->second,T,code(T)});
        }
        k++;
    }
    for(int j=0;j<12;j++){
        auto s=w.s;
        s.r=red(scale(act(R11[j],s.r),inv(11,R)),R);
        s.u=act(R11[j],s.u);s.v=act(R11[j],s.v);
        auto [z,G]=canon(s,d,f);
        auto it=index.find(z);if(it==index.end())continue;
        route[4].push_back({it->second,mul(G,R11[j]),16*j+which(act(G,line[j]))});
    }
    for(int i=w.lo;i<w.hi;i++){
        Part x=C[i];
        for(int k=0;k<5;k++){
            E[i].a[k]=dst.size();
            for(auto& [j,T,id]:route[k]){
                int mask=place(Y,x.n,P.data()+x.start,T,T);
                for(int t=row[j].lo;t<row[j].hi;t++){
                    auto v=C[t];if(!(v.mask&mask))continue;
                    auto Z=P.data()+v.start;
                    if(chk(Y,x.n,Z,v.n)&&chk(Z,v.n,Y,x.n)){
                        if(dst.size()>=48000000)exit(4);
                        dst.push_back((unsigned(t)<<10)|unsigned(id));
                    }
                }
            }
        }
        E[i].a[5]=dst.size();
    }
  }
  cerr<<"edges "<<dst.size()<<" tables "<<trans.size()<<endl;
  vector<Face>().swap(P);index.clear();index.rehash(0);
  vector<Mask> W(C.size(),full);
  vector<int> live;for(int i=0;i<int(C.size());i++)live.push_back(i);
  for(int r=0;;r++){
    int left=0;bool changed=false;
    for(int i:live){
        auto& a=E[i].a;int m=0;
        for(int h=a[4];h<a[5];h++){
            auto e=dst[h];if(W[e>>10]&through[e&15])m|=1<<((e>>4)&15);
        }
        Mask z=W[i]&allowed[m];
        for(int k=0;k<4&&z;k++){
            Mask y=0;
            for(int h=a[k];h<a[k+1];h++){
                auto e=dst[h];auto q=W[e>>10];if(!q)continue;
                if(q==full){y=full;break;}
                y|=trans[e&1023](q);
                if((y&z)==z)break;
            }
            z&=y;
        }
        if(z!=W[i])changed=true;
        W[i]=z;
        if(z)live[left++]=i;
    }
    live.resize(left);
    if(r%5==0||!changed)cerr<<"step "<<r<<" live "<<left<<endl;
    if(!changed)break;
  }
  Set out;long long total=0;
  for(auto& w:row){
    Mask z=0;for(int i=w.lo;i<w.hi;i++)z|=W[i];
    if(z){out.insert(w.s);total+=__builtin_popcountll(z)+__builtin_popcountll(z>>64);}
  }
  cerr<<"states "<<out.size()<<" pairs "<<total<<endl;
  return out;
}
int main(int argc,char** argv){
    assert(argc==4);
    int typ=atoi(argv[1]);ram=typ/1000;assert(ram==3||ram==5||ram==9);typ%=1000;base=ram==3?5:3;init11();assert(typ==111||typ==112);target=atoi(argv[2]);
    wt=V{typ/100,typ/10%10,typ%10};
    q=V{1,1,1}; A3=rotations3;A5=rotations5;A7=rotations7;
    if(typ==111){starts={I};coeff=1;}
    else{
        starts={{V{1,1,0},V{-1,1,0},V{0,0,1}},{V{1,0,1},V{-1,0,1},V{0,1,0}}};
        coeff=2;
    }
    for(auto T:starts){
        for(int j=0;j<3;j++){
            assert(dot(T[j],T[j])*wt[j]==den*den*coeff);
            for(int i=0;i<j;i++)assert(!dot(T[i],T[j]));
        }
    }
    K=(target*inv(coeff,7)%7+7)%7;initialize();make_masks();
    assert(K==0||(K%7+7)%7==3||(K%7+7)%7==5||(K%7+7)%7==6);
    int d=3,f=5;
    Set L=start();
    for(char c:string(argv[3])){
        if(c=='n')L=check11(L,d,f);
        if(c=='t')L=trim(L,d,f);
        if(c=='3'||c=='5'||c=='7'){
            int p=c-'0';assert(p==base||p==7);
            if(L.size()*p*p>430000)return 2;
            L=raiseLevel(L,d,f,p);
            if(p==3)d*=3;if(p==5)f*=5;if(p==7)R*=7;
        }
        cerr<<d<<" "<<f<<" "<<R<<" states "<<L.size()<<endl;
    }
    if(ram==3){Set T=L;for(auto s:L){auto b=representative(conjugate3(s,refl(s.u),R),d,f).first;assert(canon(b,d,f).first==s);T.insert(b);}L=move(T);}
    cout<<d<<" "<<f<<" "<<R<<" "<<L.size()<<"\n";
    for(auto& s:L){
        for(auto v:{s.r,s.u,s.v})for(auto x:v)cout<<x<<" ";
        cout<<"\n";
    }
}
