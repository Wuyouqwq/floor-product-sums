// d=7，j=2,5 的普通三平方。用三个局部方向筛选。C++17，使用有符号 128 位整数。
#include "cones.hpp"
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
int mode;
Z Q(V);
bool ram7(){return mode>=3&&mode<=8;}
bool sq7(){return mode==9;}
bool sq3(){return mode==11;}
V next7(V r,M const& B){
    assert(r!=V{});assert((Q(r)%7)==0);
    int j=0;while(!r[j])j++;
    Z w=(mode-2-Q(r)/7)*inv(2*r[j],7)%7;
    r[j]+=7*w;
    V v=red(divp(act(B,r),7),7);
    assert(v!=V{}&&Q(v)%7==0);
    return v;
}
V wt;
int target,den=1,coeff;
V q;
int K;
vector<M> A5,A7;
Z Q(V x){return dot(x,x);}
V proj(V x,int d,int p){
    if(sq3()&&p==3)return V{};
    x=red(x,d);
    for(auto a:x)if(a%p)return red(scale(x,inv(int(a),d)),d);
    abort();
}
vector<M> A3;
vector<M> dirs(V u,int p){
    vector<M> out;
    for(auto const& B:p==3?A3:p==5?A5:A7)
        if(red(act(B,u),p)==V{})out.push_back(B);
    assert(out.size()==(p==7&&ram7()?1:2));return out;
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
pair<S,M> canon(S x,int d,int f){
    auto& L=canonical[x.r[0]][x.r[1]][x.r[2]];
    pair<S,M> out;bool fresh=true;
    for(auto const& G:L){
        S y{red(act(G,x.r),7),proj(act(G,x.u),d,3),proj(act(G,x.v),f,5)};
        if(fresh||y<out.first){out={y,G};fresh=false;}
    }
    return out;
}
Set start(){
    Set out;
    for(int i=0;i<343;i++){
        V r{i%7,(i/7)%7,i/49};
        if((!sq7()&&(Q(r)-K)%7)||r==V{})continue;
        for(int v=0;v<125;v++){
            V z{v%5,(v/5)%5,v/25};
            if(Q(z)%5!=1&&Q(z)%5!=4)continue;
            for(int j=0;j<27;j++){
                V u{j%3,(j/3)%3,j/9};
                if(sq3()?(!j):Q(u)%3==2)out.insert(canon({r,u,z},3,5).first);
            }
        }
    }
    return out;
}
S advance(S s,int d,int f,M B,int p){
    s.r=act(B,s.r);s.u=act(B,s.u);s.v=act(B,s.v);
    auto& a=s.get(p);a=divp(a,p);
    if(p!=7)s.r=scale(s.r,inv(p,7));
    s.r=red(s.r,7);
    return s;
}
vector<pair<S,M>> nexts(S s,int d,int f,int p,M B){
    S x=advance(s,d,f,B,p);
    V w{};
    for(auto v:tr(B))if(red(v,p)!=V{})w=v;
    assert(w!=V{});
    int h=p==3?d/3:p==5?f/5:1;
    vector<pair<S,M>> E;
    for(int i=0;i<(p==7&&ram7()?1:p);i++){
        S y=x;auto& a=y.get(p);
        for(int j=0;j<3;j++)a[j]+=h*i*w[j];
        y.r=red(y.r,7);
        if(p==7&&ram7())y.r=next7(s.r,B);

        auto [z,G]=canon(y,d,f);
        for(auto& H:canonical[y.r[0]][y.r[1]][y.r[2]]){
            if(proj(act(H,y.u),d,3)!=z.u||proj(act(H,y.v),f,5)!=z.v)continue;
            E.push_back({z,mul(H,B)});
        }
    }
    return E;
}
Set raiseLevel(Set const& old,int d,int f,int p){
    int d1=p==3?d*p:d,f1=p==5?f*p:f;
    Set out;
    for(S s:old){
        V v=s.get(p);
        int i=0;while(v[i]%p==0)i++;
        assert(v[i]==1);
        int h=p==3?d:f;
        for(int a=0;a<p;a++)for(int b=0;b<p;b++){
            S y=s;auto& z=y.get(p);
            z[(i+1)%3]+=a*h;z[(i+2)%3]+=b*h;
            bool ok=true;
            for(auto& B:dirs(z,p))
                if(!old.count(canon(advance(y,d1,f1,B,p),d,f).first)){
                    ok=false;break;
                }
            if(ok)out.insert(canon(y,d1,f1).first);
        }
    }
    return out;
}


vector<M> masks[7][7][7];
void make_masks(){
    V w=wt;
    for(int i=0;i<343;i++){
        V r{i%7,(i/7)%7,i/49};
        if((Q(r)-K)%7)continue;
        for(auto C:starts){
            V t=red(scale(act(C,r),inv(den,7)),7);
            for(int m=0;m<8;m++){
                V b{};M W=C;
                for(int j=0;j<3;j++){
                    int e=(m>>j)&1?-1:1;
                    b[j]=((4*t[j]*e)%7+7)%7;
                    W[j]=scale(W[j],e);
                }
                if(dot(b,w)%7!=2)continue;
                vector<int> a;
                for(int j=0;j<3;j++)for(int l=0;l<w[j];l++)a.push_back(b[j]);
                int c=49*int(a.size())-40;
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
bool scan5(Region& P,M B,V r,V v,int f){
    for(auto s:masks[r[0]][r[1]][r[2]]){
        subtract(P,mul(s,B));
        if(P.empty())return false;
    }
    if(f>1)for(auto& A:dirs(v,5)){
        M C=mul(A,B);
        bool skip=true;for(auto a:C)if(red(a,5)!=V{})skip=false;
        if(!skip&&!scan5(P,C,red(scale(act(A,r),3),7),divp(act(A,v),5),f/5))return false;
    }
    return true;
}
bool scan(Region& P,M B,V r,V u,V v,int d,int f){
    if(!scan5(P,B,r,v,f))return false;
    if(d>1)for(auto A:dirs(u,3)){
        M H=mul(A,B);bool skip=true;for(auto v:H)if(red(v,3)!=V{})skip=false;
        if(!skip&&!scan(P,H,red(scale(act(A,r),5),7),divp(act(A,u),3),red(act(A,v),f),d/3,f))
            return false;
    }
    return true;
}
bool paired(Region& X,S const& s,int d,int f){
    if(sq3()){
        if(!scan5(X,I,s.r,s.v,f))return false;
        for(auto A:A3)if(!scan5(X,A,red(scale(act(A,s.r),5),7),red(act(A,s.v),f),f))return false;
        return true;
    }
    if(!sq7()&&!scan(X,I,s.r,s.u,s.v,d,f))return false;
    if(ram7()||sq7())for(auto& B:sq7()?A7:dirs(s.r,7)){
        V r=ram7()?next7(s.r,B):red(act(B,s.r),7);
        if(!scan(X,B,r,red(act(B,s.u),d),red(act(B,s.v),f),d,f))return false;
    }
    return true;
}
Set trim(Set const& L,int d,int f){
    Set now=L;
    for(;;){
        Set out;
        for(S s:now){
            bool ok=true;
            for(int p:{3,5,7}){if((sq7()&&p==7)||(sq3()&&p==3))continue;
                if(!ok)break;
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
Set narrow(const Set& L,int d,int f){
    vector<Face>P;
    vector<Cube>C;
    vector<Row>E;
    unordered_map<S,int,Hash> ids;
    C.reserve(L.size()*14);P.reserve(L.size()*55);
    for(auto& s:L){
        Region X=octants(true);paired(X,s,d,f);
        if(C.size()>1100000||P.size()>4800000)exit(5);
        int lo=C.size();
        for(auto& poly:X){
            Cell c(poly);
            int oct=0;
            for(int j=0;j<3;j++)for(auto& y:c.poly)if(y[j]){if(y[j]<0)oct|=1<<j;break;}
            Cube cell{unsigned(P.size()),int(c.poly.size()),1<<oct,{-1,-1,-1,-1,-1,-1}};
            assert(cell.len<128);
            C.push_back(cell);
            for(int i=0;i<cell.len;i++)P.push_back({tiny(c.poly[i]),tiny(c.ns[i])});
        }
        ids[s]=E.size();E.push_back({s,lo,int(C.size())});
    }
    cerr<<" cells "<<C.size()<<" pts "<<P.size()<<" "<<flush;
    int sides=0;
    vector<M> H,U;map<M,int> matrix;
    auto id=[&](M B){
        auto it=matrix.find(B);if(it!=matrix.end())return it->second;
        int j=H.size();matrix[B]=j;H.push_back(B);U.push_back(dual(B));return j;
    };
    for(auto& r:E){
        int k=0;
        for(int p:sq3()?vector<int>{5,7}:sq7()?vector<int>{3,5}:vector<int>{3,5,7})for(auto A:dirs(r.s.get(p),p)){
            auto& arcs=r.E[k++];
            for(auto& [z,T]:nexts(r.s,d,f,p,A)){
                auto it=ids.find(z);
                if(it!=ids.end())arcs.push_back({it->second,id(T)});
            }
        }
        sides=k;
    }
    vector<int> live;
    for(unsigned j=0;j<E.size();j++)live.push_back(j);
    Face transformed[128];

    while(true){
        int removed=0,keep=0;
        for(int j:live){
            Row& row=E[j];bool stays=false;
            for(int i=row.a;i<row.b;i++){
                Cube& x=C[i];if(!x.active)continue;
                for(int k=0;k<sides;k++){
                    int& h=x.hint[k];if(h>=0&&C[h].active)continue;
                    h=-1;
                    for(auto [z,t]:row.E[k]){
                        int mask=place(transformed,x.len,P.data()+x.point,H[t],U[t]);
                        for(int a=E[z].a;a<E[z].b;a++){
                            Cube const& y=C[a];if(!y.active||!(y.mask&mask))continue;
                            auto Y=P.data()+y.point;
                            if(chk(transformed,x.len,Y,y.len)&&chk(Y,y.len,transformed,x.len)){h=a;break;}
                        }
                        if(h>=0)break;
                    }
                    if(h<0){x.active=false;removed++;break;}
                }
                if(x.active)stays=true;
            }
            if(stays)live[keep++]=j;
        }
        live.resize(keep);
        if(!removed)break;
    }

    struct Slot{int start,size;};
    vector<array<Slot,6>> adj(C.size());
    vector<unsigned> dst;

    int s3=sq3()?0:2;
    int s5=s3+2;
    V first{0,s3,s5},last{s3,s5,sides};
    size_t ninside=0;
    for(int j:live)for(int i=E[j].a;i<E[j].b;i++)ninside+=C[i].active;
    dst.reserve(min(ninside*60,size_t(38000000)));
    for(int j:live){
        Row const& row=E[j];
        for(int i=row.a;i<row.b;i++){
           Cube const& x=C[i];if(!x.active)continue;
           for(int k=0;k<sides;k++){
             int st=dst.size();
             for(auto [z,t]:row.E[k]){
                int mask=place(transformed,x.len,P.data()+x.point,H[t],U[t]);
                for(int a=E[z].a;a<E[z].b;a++){
                    Cube const& y=C[a];
                    if(!y.active||!(y.mask&mask))continue;
                    const auto Y=P.data()+y.point;
                    if(chk(transformed,x.len,Y,y.len)&&chk(Y,y.len,transformed,x.len))dst.push_back((unsigned(a)<<10)|unsigned(t));
                }
             }
             if(dst.size()>36500000){cerr<<" edge budget "<<dst.size()<<endl;exit(4);}
             adj[i][k]={st,int(dst.size())-st};
           }
        }
    }
    cerr<<"live "<<ninside<<" edges "<<dst.size()<<" "<<flush;

    assert(H.size()<=1024&&C.size()<=4194303);
    auto arrive=[](unsigned x){return x>>10;};
    auto matrixid=[](unsigned x){return x&1023;};
    vector<int> rev;
    for(int i=0;i<int(H.size());i++)rev.push_back(id(tr(H[i])));
    assert(H.size()<=1024);
    int B0=H.size();
    vector<unsigned> label(B0*B0,0);
    for(int x=0;x<B0;x++)for(int k=0;k<B0;k++){
        M m=mul(H[x],H[k]);
        label[x*B0+k]=id(m);
    }
    vector<int> tag(C.size(),0);
    auto product=[&](unsigned left,unsigned right){return int(label[B0*matrixid(left)+matrixid(right)]);};
    auto touch=[&](int a,int b,int t){
        Cube const& x=C[a];Cube const& y=C[b];
        if(!(place(transformed,x.len,P.data()+x.point,H[t],U[t])&y.mask))return false;
        auto Y=P.data()+y.point;
        return chk(transformed,x.len,Y,y.len)&&chk(Y,y.len,transformed,x.len);
    };

    for(auto& r:E)for(auto& a:r.E)vector<Arc>().swap(a);
    vector<char> alive(C.size());
    for(int i=0;i<int(C.size());i++)alive[i]=C[i].active;

    vector<unsigned> marks(alive.size(),0);unsigned tick=0;
    int rounds=0;

    struct Way{int next,t; unsigned xu,yz;};
    vector<Way> ways;ways.reserve(4096);
    vector<array<unsigned,4>> cache(min(dst.size(),size_t(21200000)));
    const unsigned dead=~0u;
    // 每条边、每个下一方向，记住它最近一次通过检验的那三条边。
    // 只存相对槽号，各邻接段的起点和长度不变，删边仅作标记。
    auto locate=[&](int i,int k,int a){
        return adj[i][first[k]+(a>>9)].start+(a&511);
    };
    while(true){
        int n=0;bool changed=false;
        for(int j:live){
            bool any=false;
            for(int i=E[j].a;i<E[j].b;i++){
                if(!alive[i])continue;
                for(int p=0;p<3&&alive[i];p++)for(int q=0;q<3&&alive[i];q++)if(q!=p&&first[q]<last[q]&&first[p]<last[p]){
                    bool prepared=false;
                    auto prepare=[&](){
                        if(prepared)return;
                        prepared=true;
                        if(!++tick){fill(marks.begin(),marks.end(),0);++tick;}
                        ways.clear();for(int a=first[q];a<last[q];a++){
                            Slot w=adj[i][a];
                            for(int offset=0;offset<w.size;offset++){
                                int at=w.start+offset;
                                auto ay=dst[at];if(ay==dead)continue;
                                int y=arrive(ay);if(!alive[y])continue;
                                for(int b=first[p];b<last[p];b++){
                                    Slot u=adj[y][b];
                                    for(int l=0;l<u.size;l++){
                                        auto yz=dst[u.start+l];if(yz==dead)continue;
                                        unsigned z=arrive(yz);if(!alive[z])continue;
                                        int t=product(yz,ay);
                                        unsigned code=(offset>511||l>511)?0u:
                                            (1u<<29)|(unsigned(a-first[q])<<18)|(unsigned(offset)<<9)
                                            |(unsigned(b-first[p])<<28)|(unsigned(l)<<19);
                                        ways.push_back({marks[z]==tick?tag[z]:-1,t,ay,code});
                                        tag[z]=int(ways.size())-1;marks[z]=tick;
                                    }
                                }
                            }
                        }
                    };
                    for(int a=first[p];a<last[p];a++){
                        Slot w=adj[i][a];int count=0;
                        for(int idx=0;idx<w.size;idx++){
                            int at=w.start+idx;
                            auto xy=dst[at];if(xy==dead)continue;
                            int y=arrive(xy);if(!alive[y]){dst[at]=dead;changed=true;continue;}
                            bool ok=false;
                            unsigned back=(unsigned(i)<<10)|unsigned(rev[matrixid(xy)]);
                            for(int c=first[p];c<last[p]&&!ok;c++){
                                Slot a=adj[y][c];
                                ok=find(dst.begin()+a.start,dst.begin()+a.start+a.size,back)!=dst.begin()+a.start+a.size;
                            }
                            if(!ok){dst[at]=dead;changed=true;continue;}
                            for(int b=first[q];b<last[q];b++){
                                Slot u=adj[y][b];int l=0;
                                int slot=b-(b<first[p]?0:last[p]-first[p]);
                                unsigned temp=0;
                                unsigned& memo=(at<int(cache.size()))?cache[at][slot]:temp;
                                if(memo){
                                    auto yz=dst[u.start+(memo&511)];
                                    auto xu=dst[locate(i,q,(memo>>9)&1023)];
                                    if(yz!=dead&&xu!=dead&&alive[arrive(yz)]&&alive[arrive(xu)]
                                         &&dst[locate(arrive(xu),p,(memo>>19)&1023)]!=dead)continue;
                                }
                                prepare();
                                for(;l<u.size;l++){
                                    auto yz=dst[u.start+l];if(yz==dead)continue;
                                    unsigned z=arrive(yz);
                                    if(!alive[z]||marks[z]!=tick)continue;
                                    int t=product(yz,xy);
                                    bool found=false,checked=false;
                                    for(int k=tag[z];k>=0;k=ways[k].next){
                                        auto [next,r,xu,code]=ways[k];if(r!=t)continue;
                                        if(!checked&&!touch(i,z,t))break;
                                        checked=true;
                                        if(touch(y,arrive(xu),product(xu,back))){
                                            found=true;memo=code&&l<=511?(code|unsigned(l)):0u;break;
                                        }
                                    }
                                    if(found)break;
                                }
                                if(l==u.size){ok=false;break;}
                            }
                            if(ok)count++;
                            else {dst[at]=dead;changed=true;}
                        }
                        if(!count){alive[i]=0;changed=true;break;}
                    }
                }
                if(alive[i])any=true;
            }
            if(any)live[n++]=j;
        }
        live.resize(n);rounds++;cerr<<n<<" "<<flush;
        if(!changed)break;
    }
    Set R;
    for(int i:live)R.insert(E[i].s);
    cerr<<"active "<<count(alive.begin(),alive.end(),char(1))<<" loops "<<rounds;
    return R;
}
int main(int argc,char** argv){
    assert(argc==4);
    int typ=atoi(argv[1]);mode=typ/1000;typ%=1000;target=atoi(argv[2]);
    assert(mode==0||ram7()||sq7()||sq3());
    wt=V{typ/100,typ/10%10,typ%10};
    q=V{1,1,1}; A3=rotations3;A5=rotations5;A7=rotations7;
    coeff=1;
    if(typ==111)starts={I};
    else if(typ==112){
        starts={{V{1,1,0},V{-1,1,0},V{0,0,1}},{V{1,0,1},V{-1,0,1},V{0,1,0}}};
        coeff=2;
    }else abort();
    for(auto T:starts){
        for(int j=0;j<3;j++){
            assert(dot(T[j],T[j])*wt[j]==den*den*coeff);
            for(int i=0;i<j;i++)assert(!dot(T[i],T[j]));
        }
    }
    K=target*inv(coeff,7);initialize();make_masks();
    assert(ram7()||sq7()||(K%7+7)%7==3||(K%7+7)%7==5||(K%7+7)%7==6);
    auto& syms=canonical[0][0][0];
    for(const auto& P:{A3,A5,A7}){
        set<M> normalized;
        for(auto B:P)for(auto G:syms)normalized.insert(mul(G,B));
        for(auto B:P){
            assert(normalized.count(tr(B)));
            for(auto G:syms)assert(normalized.count(mul(B,G)));
        }
    }
    // 核验异素数分母的换序恒等式。矩阵按左乘规范化。
    for(const auto& P:{A3,A5,A7})for(const auto& R:{A3,A5,A7})if(P.size()!=R.size()){
        set<M> products;
        for(auto B:P)for(auto A:R)for(auto G:syms)products.insert(mul(G,mul(B,A)));
        for(auto B:P)for(auto A:R)for(auto G:syms)assert(products.count(mul(A,mul(G,B))));
    }
    int d=3,f=5;
    Set L=start();
    for(char c:string(argv[3])){
        if(L.size()>15000&&(c=='3'||c=='5')&&d*f>=225)return 3;
        if(c=='n'){if(L.size()>73500)return 2;L=narrow(L,d,f);}
        else{
            if(c=='3'||c=='5'){
                assert(c!='3'||!sq3());
                L=raiseLevel(L,d,f,c-'0');
                if(c=='3')d*=3;else f*=5;
            }
            cerr<<d<<" "<<f<<" start "<<L.size();
            Set B;
            for(auto w:L){
                Region P=octants(true);
                if(paired(P,w,d,f))B.insert(w);
            }
            cerr<<" legal "<<B.size();
            L=trim(B,d,f);
        }
        cerr<<" states "<<L.size()<<endl;
    }
    cout<<d<<" "<<f<<" "<<L.size()<<"\n";
    for(auto& s:L){
        for(auto v:{s.r,s.u,s.v})for(auto x:v)cout<<x<<" ";
        cout<<"\n";
    }
}
