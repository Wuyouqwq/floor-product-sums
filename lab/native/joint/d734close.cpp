// d=7，j=3,4 的普通三平方。用三个局部方向筛选。C++17，使用有符号 128 位整数。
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
vector<M> starts={
{V{1,-2,-1},V{1,1,-1},V{1,0,1}},
{V{1,-2,1},V{1,1,1},V{1,0,-1}},
{V{1,-1,-2},V{1,-1,1},V{1,1,0}},
{V{1,-1,2},V{1,-1,-1},V{1,1,0}},
{V{1,1,-2},V{1,1,1},V{1,-1,0}},
{V{1,1,2},V{1,1,-1},V{1,-1,0}},
{V{1,2,-1},V{1,-1,-1},V{1,0,1}},
{V{1,2,1},V{1,-1,1},V{1,0,-1}},
};
V wt;
int target,den=1,coeff;
V q;
int K;
vector<M> A5,A7;
Z Q(V x){Z u=0;for(int i=0;i<3;i++)u+=q[i]*x[i]*x[i];return u;}
V proj(V x,int d,int p){
    x=red(x,d);
    for(auto a:x)if(a%p)return red(scale(x,inv(int(a),d)),d);
    abort();
}
vector<M> A3;
vector<M> dirs(V u,int p){
    vector<M> out;
    for(auto const& B:p==3?A3:p==5?A5:A7)
        if(red(act(B,u),p)==V{})out.push_back(B);
    assert(out.size()==2);return out;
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
        if((Q(r)-K)%7)continue;
        for(int v=0;v<125;v++){
            V z{v%5,(v/5)%5,v/25};
            if(Q(z)%5!=1&&Q(z)%5!=4)continue;
            for(int j=0;j<27;j++){
                V u{j%3,(j/3)%3,j/9};
                if(Q(u)%3==2)out.insert(canon({r,u,z},3,5).first);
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
    for(int i=0;i<p;i++){
        S y=x;auto& a=y.get(p);
        for(int j=0;j<3;j++)a[j]+=h*i*w[j];
        y.r=red(y.r,7);
        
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
                if(dot(b,w)%7!=3)continue;
                vector<int> a;
                for(int j=0;j<3;j++)for(int l=0;l<w[j];l++)a.push_back(b[j]);
                int c=49*int(a.size())-48;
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
bool scan(Region& P,M B,V r,V u,V v,int d,int f,int last=-1){
    if(!scan5(P,B,r,v,f))return false;
    if(d>1)for(auto A:dirs(u,3)){
        M H=mul(A,B);bool skip=true;for(auto v:H)if(red(v,3)!=V{})skip=false;
        if(!skip&&!scan(P,H,red(scale(act(A,r),5),7),divp(act(A,u),3),red(act(A,v),f),d/3,f))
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
Set narrow(Set const& L,int d,int f){
    unordered_map<S,pair<int,int>,Hash> ids;
    vector<OrientedCell>C;
    for(auto s:L){
        Region P=octants(true);bool ok=scan(P,I,s.r,s.u,s.v,d,f);assert(ok);
        int lo=C.size();for(auto& c:P)C.emplace_back(c);ids[s]={lo,int(C.size())};
    }
    cerr<<" cells "<<C.size()<<flush;
    vector<array<vector<int>,6>> E(C.size());
    for(auto& st:ids){
        S s=st.first;int k=0;
        for(int p:{3,5,7})for(auto& B:dirs(s.get(p),p)){
            for(auto& [z,T]:nexts(s,d,f,p,B)){
                auto it=ids.find(z);if(it==ids.end())continue;
                for(int a=st.second.first;a<st.second.second;a++){
                    OrientedCell X(C[a],T,q);
                    for(int b=it->second.first;b<it->second.second;b++)
                        if(hit(X,C[b]))E[a][k].push_back(b);
                }
            }
            k++;
        }
    }
    vector<char> alive(C.size(),1);
    vector<Z> mark(C.size(),0);Z tick=0;
    int k=0;
    for(;;){
        bool change=false;
        for(int i=0;i<int(C.size());i++)if(alive[i]){
            for(auto& row:E[i]){
                auto k=row.size();
                row.erase(remove_if(row.begin(),row.end(),[&](int j){return !alive[j];}),row.end());
                if(k!=row.size())change=true;
                if(row.empty()){alive[i]=0;change=true;break;}
            }
            if(!alive[i])continue;
            for(int p=0;p<6;p+=2)for(int q=0;q<6;q+=2)if(p!=q){
                ++tick;
                for(int a=q;a<q+2;a++)for(int y:E[i][a])if(alive[y])
                    for(int b=p;b<p+2;b++)for(int z:E[y][b])mark[z]=tick;
                for(int a=p;a<p+2;a++){
                    auto& row=E[i][a];
                    auto last=remove_if(row.begin(),row.end(),[&](int y){
                        for(int b=q;b<q+2;b++)
                            if(none_of(E[y][b].begin(),E[y][b].end(),[&](int z){return mark[z]==tick&&alive[z];}))
                                return true;
                        return false;
                    });
                    if(last!=row.end()){row.erase(last,row.end());change=true;}
                    if(row.empty()){alive[i]=0;change=true;}
                }
            }
        }
        k++;
        if(!change)break;
    }
    Set R;
    for(auto& st:ids)for(int i=st.second.first;i<st.second.second;i++)if(alive[i]){
        R.insert(st.first);break;
    }
    cerr<<" active "<<count(alive.begin(),alive.end(),char(1))<<" loops "<<k;
    return R;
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
Set strong(const Set& L,int d,int f){
    vector<Face>P;
    vector<Cube>C;
    vector<Row>E;
    unordered_map<S,int,Hash> ids;
    C.reserve(L.size()*14);P.reserve(L.size()*55);
    for(auto& s:L){
        Region X=octants(true);scan(X,I,s.r,s.u,s.v,d,f);
        int lo=C.size();
        for(auto& poly:X){
            OrientedCell c(poly);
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
        for(int p:{3,5,7})for(auto A:dirs(r.s.get(p),p)){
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
    int loops=0;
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
        loops++;live.resize(keep);
        if(!removed)break;
    }

    struct Slot{int start,size;};
    vector<array<Slot,6>> adj(C.size());
    vector<unsigned> dst;
    bool use_5=sides>=5;
    V first{0,2,sides-2},last{2,sides-2,sides};
    size_t ninside=0;
    for(int j:live)for(int i=E[j].a;i<E[j].b;i++)ninside+=C[i].active;
    dst.reserve(ninside*60);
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
                    if(chk(transformed,x.len,Y,y.len)&&chk(Y,y.len,transformed,x.len))dst.push_back((unsigned(a)<<9)|unsigned(t));
                }
             }
             assert(dst.size()<2000000000);
             adj[i][k]={st,int(dst.size())-st};
           }
        }
    }
    cerr<<"live "<<ninside<<" edges "<<dst.size()<<" "<<flush;
    
    assert(H.size()<=512&&C.size()<=8388607);
    auto arrive=[](unsigned x){return x>>9;};
    auto matrixid=[](unsigned x){return x&511;};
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
    vector<array<unsigned,4>> hint(dst.size(),array<unsigned,4>{~0u,~0u,~0u,~0u});
    int rounds=0;
    while(true){
        int n=0;bool changed=false;
        for(int j:live){
            bool any=false;
            for(int i=E[j].a;i<E[j].b;i++){
                if(!alive[i])continue;
                for(int p=0;p<3&&alive[i];p++)for(int q=0;q<3&&alive[i];q++)if(q!=p&&first[q]<last[q]&&first[p]<last[p]){
                    if(!++tick){fill(marks.begin(),marks.end(),0);++tick;}
                    for(int a=first[q];a<last[q];a++){
                        Slot w=adj[i][a];
                        for(int offset=0;offset<w.size;offset++){
                            auto ay=dst[w.start+offset];int y=arrive(ay);if(!alive[y])continue;
                            for(int b=first[p];b<last[p];b++){
                                Slot u=adj[y][b];
                                for(int l=0;l<u.size;l++){
                                    auto yz=dst[u.start+l];unsigned z=arrive(yz);
                                    int t=product(yz,ay);
                                    if(marks[z]!=tick)tag[z]=t;
                                    else if(tag[z]!=t)tag[z]=-1;
                                    marks[z]=tick;
                                }
                            }
                        }
                    }
                    for(int a=first[p];a<last[p];a++){
                        Slot& w=adj[i][a];int count=0;
                        for(int idx=0;idx<w.size;idx++){
                            auto xy=dst[w.start+idx];int y=arrive(xy);if(!alive[y])continue;
                            bool ok=true;
                            for(int b=first[q];b<last[q];b++){
                                Slot u=adj[y][b];int l=0;
                                unsigned& memo=hint[w.start+idx][b-2*(b>first[p])];
                                if(memo!=~0u && alive[arrive(memo)] && marks[arrive(memo)]==tick &&
                                   (tag[arrive(memo)]==-1||tag[arrive(memo)]==product(memo,xy)) &&
                                   find(dst.begin()+u.start,dst.begin()+u.start+u.size,memo)!=dst.begin()+u.start+u.size)continue;
                                for(;l<u.size;l++){
                                    auto yz=dst[u.start+l];unsigned z=arrive(yz);
                                    if(!alive[z]||marks[z]!=tick)continue;
                                    int t=product(yz,xy);
                                    if((tag[z]==-1||tag[z]==t)&&touch(i,z,t)){memo=yz;break;}
                                }
                                if(l==u.size){ok=false;break;}
                            }
                            if(ok){hint[w.start+count]=hint[w.start+idx];dst[w.start+count++]=xy;}
                        }
                        if(count<w.size)changed=true;
                        w.size=count;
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
    int typ=atoi(argv[1]);target=atoi(argv[2]);
    wt=V{typ/100,typ/10%10,typ%10};
    q=V{1,1,1}; A3=rotations3;A5=rotations5;A7=rotations7;
    coeff=1;
    if(typ==123)coeff=6;
    else if(typ==111||typ==222){starts={I};coeff=typ==111?1:2;}
    else if(typ==112||typ==224){
        starts={{V{1,1,0},V{-1,1,0},V{0,0,1}},{V{1,0,1},V{-1,0,1},V{0,1,0}}};
        coeff=typ==112?2:4;
    }else if(typ==114){
        starts={{V{0,2,0},V{0,0,2},V{1,0,0}}};den=2;
    }else if(typ==122){
        starts={{V{2,0,0},V{0,1,1},V{0,1,-1}}};den=2;
    }else abort();
    for(auto T:starts){
        for(int j=0;j<3;j++){
            assert(dot(T[j],T[j])*wt[j]==den*den*coeff);
            for(int i=0;i<j;i++)assert(!dot(T[i],T[j]));
        }
    }
    K=target*inv(coeff,7);initialize();make_masks();
    assert((K%7+7)%7==3||(K%7+7)%7==5||(K%7+7)%7==6);
    auto& syms=canonical[0][0][0];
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
        if(c=='n'||c=='s'){if(L.size()>90000)return 2;L=c=='s'?strong(L,d,f):narrow(L,d,f);}
        else{
            if(c=='3'||c=='5'){
                L=raiseLevel(L,d,f,c-'0');
                if(c=='3')d*=3;else f*=5;
            }
            cerr<<d<<" "<<f<<" start "<<L.size();
            Set B;
            for(auto w:L){
                Region P=octants(true);
                if(scan(P,I,w.r,w.u,w.v,d,f))B.insert(w);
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
