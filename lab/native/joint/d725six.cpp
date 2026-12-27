// d=7 的加权三平方。用三个局部方向筛选。C++17，使用有符号 128 位整数。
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
vector<M> moves_113[2]={
{
{V{4,3,0},V{3,-4,0},V{0,0,-5}},
{V{4,-3,0},V{3,4,0},V{0,0,-5}},
{V{3,2,6},V{2,3,-6},V{-2,2,1}},
{V{3,2,-6},V{2,3,6},V{-2,2,-1}},
{V{3,-2,6},V{2,-3,-6},V{-2,-2,1}},
{V{3,-2,-6},V{2,-3,6},V{-2,-2,-1}},
},
{
{V{7,0,0},V{0,1,12},V{0,-4,1}},
{V{7,0,0},V{0,1,-12},V{0,-4,-1}},
{V{6,1,6},V{1,6,-6},V{-2,2,5}},
{V{6,1,-6},V{1,6,6},V{-2,2,-5}},
{V{6,-1,6},V{1,-6,-6},V{-2,-2,5}},
{V{6,-1,-6},V{1,-6,6},V{-2,-2,-5}},
{V{1,0,12},V{0,7,0},V{-4,0,1}},
{V{1,0,-12},V{0,7,0},V{-4,0,-1}},
},
};
int form,c,K,p0;
V weights,q;
vector<M> starts,A0,A5,A7;
Z Q(V x){Z u=0;for(int i=0;i<3;i++)u+=q[i]*x[i]*x[i];return u;}
V proj(V x,int d,int p){
    x=red(x,d);
    for(auto a:x)if(a%p)return red(scale(x,inv(int(a),d)),d);
    abort();
}
M flip(V x,int t){
    int a=t,b=2;
    int s=(x[a]-x[b])%4 ? 1:-1;
    M B=I;
    for(auto& v:B)v=scale(v,2);
    B[a][a]=1;B[a][b]=3*s;B[b][a]=1;B[b][b]=-s;
    return B;
}

vector<M> dirs(V u,int p){
    if(p==2)return {flip(u,0),flip(u,1)};
    vector<M> out;
    for(auto const& B:p==3?A0:p==5?A5:A7)
        if(red(act(B,u),p)==V{})out.push_back(B);
    assert(out.size()==2);return out;
}
struct S{
    V r,u,v;
    bool operator<(S const& x)const{return tie(r,u,v)<tie(x.r,x.u,x.v);}
    bool operator==(S const& x)const{return r==x.r&&u==x.u&&v==x.v;}
    V& get(int p){return p==p0?u:p==5?v:r;}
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

vector<M> perms;
void initialize(){
    for(int t=0;t<2;t++)for(int s=0;s<8;s++){
        M G=I;
        int k=(form==113?0:1);
        if(t)swap(G[k],G[k+1]);
        for(int b=0;b<3;b++)if((s>>b)&1)G[b]=scale(G[b],-1);
        perms.push_back(G);
    }
    for(auto A:{A0,A5,A7})for(auto B:A){
        int p=(A.size()==6?5:A.size()==4?p0:7);
        for(int i=0;i<3;i++){
            assert(Q(act(B,I[i]))==q[i]*p*p);
            for(int j=0;j<i;j++){
                V t=I[i];t[j]=1;
                assert(Q(act(B,t))==(q[i]+q[j])*p*p);
            }
            if(p!=2){
                assert(dot(B[i],V{1,1,1})%2!=0);
                if(p0==3)assert(B[i][0]%2==0||i==0);
            }
        }
    }
    // 两条不同素数的路径交换，只把最左边一个带号置换归一化。
    auto classes=[](const vector<M>& A,const vector<M>& B,bool insert){
        set<M> reps;
        for(auto a:A)for(auto b:B)for(auto g:perms){
            M z=mul(a,mul(g,b)),mn=z;
            for(auto h:perms)mn=min(mn,mul(h,z));
            reps.insert(mn);
            if(!insert)break;
        }
        return reps;
    };
    vector<vector<M>> groups{A0,A5,A7};
    const vector<M> unit{I};
    for(auto& A:groups)assert(classes(A,unit,false)==classes(A,unit,true));
    for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){
        auto& A=groups[i];auto& B=groups[j];
        auto R=classes(A,B,false);
        assert(R.size()==A.size()*B.size());
        assert(R==classes(A,B,true)&&R==classes(B,A,false)&&R==classes(B,A,true));
    }
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)for(int k=0;k<7;k++){
        V r{i,j,k},mn{7,7,7};
        auto& L=canonical[i][j][k];
        for(auto G:perms){
            V x=red(act(G,r),7);
            if(x<mn){L.clear();mn=x;}
            if(x==mn)L.push_back(G);
        }
    }
}
pair<S,M> canon(S x,int d,int f){
    auto& L=canonical[x.r[0]][x.r[1]][x.r[2]];
    pair<S,M> out;bool fresh=true;
    for(auto const& G:L){
        S y{red(act(G,x.r),7),proj(act(G,x.u),d,p0),proj(act(G,x.v),f,5)};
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

            int t=Q(z)*q[1]*q[2]%5;
            if(t!=1&&t!=4)continue;
            if(p0==2){
                for(int a:{1,3})for(int b:{1,3})
                    out.insert(canon({r,{1,a,b},z},4,5).first);
            }else for(int j=0;j<27;j++){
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
    int h=p==p0?d/p0:p==5?f/5:1;
    vector<pair<S,M>> E;
    for(int i=0;i<p;i++){
        S y=x;auto& a=y.get(p);
        for(int j=0;j<3;j++)a[j]+=h*i*w[j];
        y.r=red(y.r,7);
        
        auto [z,G]=canon(y,d,f);
        for(auto& H:canonical[y.r[0]][y.r[1]][y.r[2]]){
            if(proj(act(H,y.u),d,p0)!=z.u||proj(act(H,y.v),f,5)!=z.v)continue;
            E.push_back({z,mul(H,B)});
        }
    }
    return E;
}
Set raiseLevel(Set const& old,int d,int f,int p){
    int d1=p==p0?d*p:d,f1=p==5?f*p:f;
    Set out;
    for(S s:old){
        V v=s.get(p);
        int i=0;while(v[i]%p==0)i++;
        assert(v[i]==1);
        int h=p==p0?d:f;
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
    V w=weights;
    for(int i=0;i<343;i++){
        V r{i%7,(i/7)%7,i/49};
        if((Q(r)-K)%7)continue;
        for(auto C:starts){
            V t=red(scale(act(C,r),1),7);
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
                int val=49*int(a.size())-40;
                for(int j=0;j<int(a.size());j++)for(int l=0;l<j;l++)val-=8*(a[j]*a[l]%7);
                if(c==val){
                    int id=0;
                    while(id<3&&!t[id])id++;
                    assert(id<3);
                    for(int b=0;b<3;b++)if(!t[b])W[b]=W[id];
                    auto& z=masks[r[0]][r[1]][r[2]];
                    if(find(z.begin(),z.end(),W)==z.end())z.push_back(W);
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
    if(d>4-p0)for(auto A:dirs(u,p0)){
        M H=mul(A,B);bool skip=true;for(auto v:H)if(red(v,p0)!=V{})skip=false;
        if(!skip&&!scan(P,H,red(scale(act(A,r),inv(p0,7)),7),divp(act(A,u),p0),red(act(A,v),f),d/p0,f))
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
            for(int p:{p0,5,7}){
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
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)T[i][j]*=q[i]*(3/q[j]);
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
Set quick(const Set& L,int d,int f){
    vector<Face>P;
    vector<Cube>C;
    vector<Row>E;
    unordered_map<S,int,Hash> ids;
    C.reserve(L.size()*14);P.reserve(L.size()*55);
    for(auto& s:L){
        Region X=octants(true);scan(X,I,s.r,s.u,s.v,d,f);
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
        for(int p:{p0,5,7})for(auto A:dirs(r.s.get(p),p)){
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
    bool strong=(form==112&&d==27);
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
                                    int t=strong?product(yz,ay):0;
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
                                for(;l<u.size;l++){
                                    auto yz=dst[u.start+l];unsigned z=arrive(yz);
                                    if(!alive[z]||marks[z]!=tick)continue;
                                    if(!strong)break;
                                    int t=product(yz,xy);
                                    if((tag[z]==-1||tag[z]==t)&&touch(i,z,t))break;
                                }
                                if(l==u.size){ok=false;break;}
                            }
                            if(ok)dst[w.start+count++]=xy;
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
        live.resize(n);rounds++;
        if(!changed)break;
    }
    Set R;
    for(int i:live)R.insert(E[i].s);
    cerr<<"active "<<count(alive.begin(),alive.end(),char(1))<<" loops "<<rounds;
    return R;
}

int main(int argc,char** argv){
    assert(argc==3);
    form=atoi(argv[1]);c=atoi(argv[2]);
    weights={form/100,form/10%10,form%10};
    int div=1;
    if(form==113){
        q=weights;p0=2;
        A5=moves_113[0];
        A7=moves_113[1];
        starts={I};
        for(int t=0;t<2;t++)for(int a:{1,3})A0.push_back(flip(V{1,1,a},t));
    }else{
        q={1,1,1};p0=3;
        A0=rotations3;A5=rotations5;A7=rotations7;
        if(form==111||form==222){starts={I};div=form/111;}
        else if(form==112){
            starts={{V{1,1,0},V{1,-1,0},V{0,0,1}},
                    {V{1,0,1},V{1,0,-1},V{0,1,0}}};
            div=2;
        }else if(form==123){
            starts={
{V{1,-2,-1},V{1,1,-1},V{1,0,1}},
{V{1,-2,1},V{1,1,1},V{1,0,-1}},
{V{1,-1,-2},V{1,-1,1},V{1,1,0}},
{V{1,-1,2},V{1,-1,-1},V{1,1,0}},
{V{1,1,-2},V{1,1,1},V{1,-1,0}},
{V{1,1,2},V{1,1,-1},V{1,-1,0}},
{V{1,2,-1},V{1,-1,-1},V{1,0,1}},
{V{1,2,1},V{1,-1,1},V{1,0,-1}},
};
            div=6;
        }else abort();
        for(auto T:starts)for(int k=0;k<3;k++){
            assert(dot(T[k],T[k])*weights[k]==div);
            for(int j=0;j<k;j++)assert(!dot(T[k],T[j]));
        }
    }
    K=(c*inv(div,7)%7+7)%7;
    int s=(7-K*q[1]*q[2]%7)%7;
    assert(s==1||s==2||s==4);
    initialize();make_masks();
    int d=p0==2?4:3, f=5;
    Set L=start();
    string plan=p0==2?"125n2n2n2n2n2n":"133n3n3n3nX";
    for(char command:plan){
        if(command=='n')L=quick(L,d,f);
        else{
            if(command!='1'){
                int p=command=='X'?p0:command-'0';
                L=raiseLevel(L,d,f,p);
                if(p==p0)d*=p;else f*=5;
            }
            if(command!='X'){
                Set B;
                for(auto w:L){
                    Region P=octants(true);
                    if(scan(P,I,w.r,w.u,w.v,d,f))B.insert(w);
                }
                L=move(B);
            }
            L=trim(L,d,f);
        }
        cerr<<" ("<<d<<","<<f<<") states "<<L.size()<<endl;
    }
    cout<<d<<" "<<f<<" "<<L.size()<<"\n";
    for(auto& s:L){
        for(auto v:{s.r,s.u,s.v})for(auto x:v)cout<<x<<" ";
        cout<<"\n";
    }
}
