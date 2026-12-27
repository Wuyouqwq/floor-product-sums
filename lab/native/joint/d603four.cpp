// d=6，余数 0、3 的四分子构造。C++17，使用有符号 128 位整数。
#include "cones.hpp"
// 601 是 A，611/612/613 是 F，603/605/619 是 K。模数依次为 3、q、可选的 r。
constexpr int p0=3;
int mode,q,r;
bool F(){return mode==611||mode==612||mode==613;}
bool extra(){return mode!=603&&mode!=601;}
bool ram(int p){return ((F()||mode==605)&&p==5)||(mode==612&&p==19);}
const vector<int>& widths(){
    static const vector<int> list=F()?vector<int>{3}:vector<int>{3,q};
    return list;
}
int mark(int k,M B){
    if(k<0)return -1;for(int i=0;i<3;i++)if(B[i][k]%2)return i;abort();
}
// 每条零范数直线选一个长度平方为 p 或 2p 的整数代表。
vector<M> reflect(int p){
    vector<M> L;
    auto put=[&](V u){
        M B;assert(dot(u,u)==p||dot(u,u)==2*p);
        for(int a=0;a<3;a++)for(int b=0;b<3;b++)B[a][b]=p*(a==b)-(2*p/dot(u,u))*u[a]*u[b];
        L.push_back(B);
    };
    for(int i=0;i<3;i++)for(int j:{1,-1})for(int k:{1,-1}){
        if(p==3){if(!i)put({1,j,k});}
        if(p==5&&k==1){V u={};u[(i+1)%3]=1;u[(i+2)%3]=2*j;put(u);}
        if(p==7&&i<2)put({1,(2+i)*j,(3-i)*k});
        if(p==19){
            V u={3,3*j,3*k};u[i]/=3;put(u);
            if(i<2)put({2,(3+2*i)*j,(5-2*i)*k});
        }
    }
    assert(int(L.size())==p+1);return L;
}
// 各组反射分别对应本原零范数直线。
vector<M> AFirst,AQ,AR;
vector<int> dirs(V u,int p){
    vector<int> out;int i=0;
    for(auto& B:(p==p0?AFirst:p==q?AQ:AR)){
        if(red(act(B,u),p)==V{})out.push_back(i);
        i++;
    }
    assert(out.size()==(ram(p)?1:2));
    return out;
}
struct State{
    V u,v;int pin=-1;V w{};
    bool operator==(State const& a)const{return u==a.u&&v==a.v&&w==a.w&&pin==a.pin;}
    bool operator<(State const& a)const{return tie(v,u,w,pin)<tie(a.v,a.u,a.w,a.pin);}
};
struct Hash{
    size_t operator()(State const& w)const{
        uint64_t a=w.pin+4;
        for(auto v:{w.u,w.v,w.w})for(auto x:v)a=a*100003+x;
        return a^(a>>33);
    }
};
using Set=unordered_set<State,Hash>;
// 模 3 的标签固定符号，另两处可独立整体变号。保留真实坐标所用的矩阵。
pair<State,M> canon(State w,int m,int n){
    pair<State,M> out;
    for(int t:{1,-1})for(int d:{1,-1}){
        if(d<0&&!extra())continue;
        V u=red(w.u,m),v=red(scale(w.v,t),n),l=red(scale(w.w,d),r);
        for(int i=0;i<3;i++){if(u[i]>m/2)u[i]-=m;if(v[i]>n/2)v[i]-=n;if(l[i]>r/2)l[i]-=r;}
        array<array<int,6>,3> K;
        for(int i=0;i<3;i++){
            int s=(v[i]<0||(v[i]==0&&(u[i]<0||(u[i]==0&&l[i]<0))))?-1:1;
            K[i]={int(v[i]*s),int(u[i]*s),int(l[i]*s),int(w.pin==i),i,s};
        }
        sort(K.begin(),K.end());
        State z;M G;
        for(int i=0;i<3;i++){auto [a,b,h,c,j,s]=K[i];z.w[i]=h;z.v[i]=a;z.u[i]=b;if(c)z.pin=i;G[i]=scale(I[j],s);}
        if((t==1&&d==1)||z<out.first)out={z,G};
    }
    return out;
}
vector<V> lift(V u,int m,int p,int target){
    int i=0;while(u[i]%p==0)i++;
    int b=1;while((2*u[i]*b-1)%p)b++;
    vector<V> out;
    for(int a=0;a<p;a++)for(int c=0;c<p;c++){
        V v=u;v[(i+1)%3]+=a*m;v[(i+2)%3]+=c*m;
        v[i]+=m*((target-dot(v,v))/m*b%p);
        out.push_back(v);
    }
    return out;
}
Set start(int pin){
    Set L;
    for(int a=0;a<p0*p0*p0;a++)for(int b=0;b<q*q*q;b++){
        V u={a%p0,a/p0%p0,a/p0/p0},v={b%q,b/q%q,b/q/q};
        if(dot(u,u)%p0==p0-1&&v!=V{}&&dot(v,v)%q==(F()?0:q-1)){
            if(!extra())L.insert(canon({u,v,pin},3,q).first);
            else for(int k=1;k<r*r*r;k++){
                V w={k%r,k/r%r,k/r/r};
                if(dot(w,w)%r==(ram(r)?0:r-1))L.insert(canon({u,v,pin,w},3,q).first);
            }
        }
    }
    return L;
}
pair<State,M> nextKey(State w,int m,int n,int p,int i);
// 最高位的两自由参数全部枚举，反射后必须能回到上一层。
Set raiseLevel(Set const& L,int m,int n,int p){
    Set out;
    for(auto& w:L)for(V v:(p==p0?lift(w.u,m,p0,p0-1):lift(w.v,n,q,q-1))){
        State z=w;if(p==p0)z.u=v;else z.v=v;
        int a=p==p0?m*p0:m,b=p==q?n*q:n;
        auto k=canon(z,a,b).first;
        bool ok=true;
        for(int i:dirs(p==p0?k.u:k.v,p))if(!L.count(nextKey(k,a,b,p,i).first)){ok=false;break;}
        if(ok)out.insert(k);
        assert(out.size()<115000);
    }
    return out;
}
pair<State,M> nextKey(State w,int m,int n,int p,int i){
    M B=(p==p0? AFirst:AQ)[i];
    w.pin=mark(w.pin,B);if(extra())w.w=red(scale(act(B,w.w),inv(p,r)),r);
    V u=act(B,w.u),v=act(B,w.v);
    w.u=p==p0?divp(u,p0):scale(u,inv(q,m));
    w.v=p==q?divp(v,q):scale(v,inv(p0,n));
    auto [z,G]=canon(w,p==p0?m/p0:m,p==q?n/q:n);
    return {z,mul(G,B)};
}
// 每个多边形的顶点为有向本原整数射线。

// 两个模 3 单位根按目标余数定向，余下一根记 Z。
bool checkQ(Region& P,M const& B,V u,V v,int pin,int n,int last=-1){
    V a=red(u,3);
    int k=mark(pin,B),z=0;
    {
        while(a[z])z++;
        int x=(z+1)%3,y=(z+2)%3;if(k==y)swap(x,y);
        V X=scale(B[x],a[x]==1?1:-1), Y=scale(B[y],a[y]==1?1:-1),Z=B[z];
        auto add=[](V a,V b,int t){for(int i=0;i<3;i++)a[i]+=b[i]*t;return a;};
        if(F()||(mode==601&&k!=z))for(int s:{1,-1})subtract(P,{scale(X,-s),scale(Y,s),scale(Y,s)});
        else if(k!=z)for(int s:{1,-1})subtract(P,{scale(X,-s),add(scale(Y,s),Z,1),add(scale(Y,s),Z,-1)});
    }
    if(P.empty())return false;
    if(n>1)for(int i:dirs(v,q))if(i!=last)
        if(!checkQ(P,mul(AQ[i],B),red(scale(act(AQ[i],u),q),3),
                  divp(act(AQ[i],v),q),pin,n/q,i))return false;
    return true;
}
bool checkFirst(Region& P,M const& B,V u,V v,int pin,int m,int n,int last=-1){
    if(!checkQ(P,B,red(u,3),v,pin,n))return false;
    if(m>3)for(int i:dirs(u,p0))if(i!=last)
        if(!checkFirst(P,mul(AFirst[i],B),divp(act(AFirst[i],u),p0),
            red(scale(act(AFirst[i],v),inv(p0,n)),n),pin,m/p0,n,
            i))return false;
    return true;
}
// 一步降一位，模素数的列空间只有一个自由数位。
vector<pair<State,M>> forward(State w,int m,int n,int p,int i){
    assert(p==p0||p==q);
    M B=(p==p0?AFirst:AQ)[i];
    w.pin=mark(w.pin,B);if(extra())w.w=red(scale(act(B,w.w),inv(p,r)),r);
    V u=act(B,w.u),v=act(B,w.v);
    w.u=p==p0?divp(u,p0):scale(u,inv(p,m));
    w.v=p==q?divp(v,q):scale(v,inv(p,n));
    V line=B[0];for(auto x:B)if(red(x,p)!=V{})line=x;
    int h=(p==p0?m:n)/p;
    vector<pair<State,M>> outs;
    for(int a=0;a<p;a++){
        State S=w;
        for(int j=0;j<3;j++)(p==p0?S.u:S.v)[j]+=a*line[j]*h;
        auto [z,G]=canon(S,m,n);
        outs.push_back({z,mul(G,B)});
    }
    return outs;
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
    int hint[4];
    bool active=true;
};
struct Arc{
    int st,mt;
};
struct Row{
    State s;
    int a,b;
    vector<Arc> E[4];
};
bool chk(Face const* X,int i,Face const* Y,int j){
    for(int a=0;a<i;a++){
        int b=0;for(;b<j;b++)if(lowdot(X[a].n,Y[b].p)>0)break;
        if(b==j)return false;
    }
    return true;
}

P3 sendP(M const& A,const P3& x){
    V z{};
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)z[i]+=A[i][j]*x[j];
    return tiny(z);
}
int place(Face* y,int n,const Face* a,const M& H){
    int pos[3]={0},neg[3]={0};
    for(int i=0;i<n;i++){
        P3 z=y[i].p=sendP(H,a[i].p);y[i].n=sendP(H,a[i].n);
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
Set packed(Set L,int m,int n){
    vector<Face>P;
    vector<Cube>C;
    vector<Row>E;
    unordered_map<State,int,Hash> ids;
    C.reserve(L.size()*5);P.reserve(L.size()*22);
    for(auto& s:L){
        Region X=octants(true);checkFirst(X,I,s.u,s.v,s.pin,m,n);
        if(extra()&&!X.empty())for(int i:dirs(s.w,r)){
            M B=AR[i];if(!checkFirst(X,B,red(scale(act(B,s.u),inv(r,m)),m),
                                       red(scale(act(B,s.v),inv(r,n)),n),s.pin,m,n))break;
        }
        int lo=C.size();
        for(auto& poly:X){
            Cell c(poly);
            int oct=0;
            for(int j=0;j<3;j++)for(auto& y:c.poly)if(y[j]){if(y[j]<0)oct|=1<<j;break;}
            Cube cell{unsigned(P.size()),int(c.poly.size()),1<<oct,{-1,-1,-1,-1}};
            assert(cell.len<128);
            C.push_back(cell);
            for(int i=0;i<cell.len;i++)P.push_back({tiny(c.poly[i]),tiny(c.ns[i])});
        }
        ids[s]=E.size();E.push_back({s,lo,int(C.size())});
    }
    cerr<<" cells "<<C.size()<<" pts "<<P.size()<<" "<<flush;
    int sides=0;
    vector<M> H;map<M,int> matrix;
    auto id=[&](M B){
        auto it=matrix.find(B);if(it!=matrix.end())return it->second;
        int j=H.size();matrix[B]=j;H.push_back(B);return j;
    };
    // 平局时保留所有能到同一规范状态的带号置换。
    vector<vector<M>> ties(E.size());
    for(int i=0;i<(int)E.size();i++){
        auto w=E[i].s;M G=I;
        do{
          for(int k=0;k<8;k++){
            M T=G;
            for(int b=0;b<3;b++)if((1<<b)&k)T[b]=scale(T[b],-1);
            if(mark(w.pin,T)!=w.pin || act(T,w.u)!=w.u)continue;
            if(act(T,w.w)!=w.w&&act(T,w.w)!=scale(w.w,-1))continue;
            if(act(T,w.v)==w.v||act(T,w.v)==scale(w.v,-1))ties[i].push_back(T);
          }
        }while(prev_permutation(G.begin(),G.end()));
        assert(!ties[i].empty());
    }
    for(auto& r:E){
        int k=0;
        for(int p:widths())for(int i:dirs(p==p0?r.s.u:r.s.v,p)){
            auto& arcs=r.E[k++];
            for(auto& [z,T]:forward(r.s,m,n,p,i)){
                auto it=ids.find(z);
                if(it!=ids.end()){
                    for(auto& G:ties[it->second])arcs.push_back({it->second,id(mul(G,T))});
                }
            }
        }
        sides=k;
    }
    L.clear();L.rehash(0);ids.clear();ids.rehash(0);ties.clear();ties.shrink_to_fit();vector<int> live;
    for(unsigned j=0;j<E.size();j++)live.push_back(j);
    // 先要求每个动作至少有一个与之同向相交的候选块。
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
                        int mask=place(transformed,x.len,P.data()+x.point,H[t]);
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
    vector<array<Slot,4>> adj(C.size());
    vector<unsigned> dst;
    const int first[2]={0,2},last[2]={2,4};
    size_t ninside=0;
    for(int j:live)for(int i=E[j].a;i<E[j].b;i++)ninside+=C[i].active;
    dst.reserve(ninside*16);
    for(int j:live){
        Row const& row=E[j];
        for(int i=row.a;i<row.b;i++){
           Cube const& x=C[i];if(!x.active)continue;
           for(int k=0;k<sides;k++){
             int st=dst.size();
             for(auto [z,t]:row.E[k]){
                int mask=place(transformed,x.len,P.data()+x.point,H[t]);
                for(int a=E[z].a;a<E[z].b;a++){
                    Cube const& y=C[a];
                    if(!y.active||!(y.mask&mask))continue;
                    const auto Y=P.data()+y.point;
                    if(chk(transformed,x.len,Y,y.len)&&chk(Y,y.len,transformed,x.len))dst.push_back((unsigned(a)<<11)|unsigned(t));
                }
             }
             assert(dst.size()<2000000000);
             adj[i][k]={st,int(dst.size())-st};
           }
        }
    }
    cerr<<"live "<<ninside<<" edges "<<dst.size()<<" "<<flush;
    
    assert(H.size()<=2048&&C.size()<=2097151);
    auto arrive=[](unsigned x){return x>>11;};
    auto matrixid=[](unsigned x){return x&2047;};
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
        if(!(place(transformed,x.len,P.data()+x.point,H[t])&y.mask))return false;
        auto Y=P.data()+y.point;
        return chk(transformed,x.len,Y,y.len)&&chk(Y,y.len,transformed,x.len);
    };

    for(auto& r:E)for(auto& a:r.E)vector<Arc>().swap(a);
    vector<char> alive(C.size());
    for(int i=0;i<int(C.size());i++)alive[i]=C[i].active;
    
    // 按 q 后 p 的次序标记终点。再检验每条 p 边能否接上两个 q 方向。
    vector<unsigned> marks(alive.size(),0);unsigned tick=0;
    int rounds=0;
    while(true){
        int n=0;bool changed=false;
        for(int j:live){
            bool any=false;
            for(int i=E[j].a;i<E[j].b;i++){
                if(!alive[i])continue;
                for(int p=0;p<2&&sides==4&&alive[i];p++){
                    int q=1-p;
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
                                for(;l<u.size;l++){
                                    auto yz=dst[u.start+l];unsigned z=arrive(yz);
                                    if(!alive[z]||marks[z]!=tick)continue;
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
    cerr<<" live="<<R.size()<<endl;return R;
}

// 后续升幂只保留余数，不再切割方向。
Set slim(Set L,int m,int n){
  while(true){
    bool change=false;
    for(auto a=L.begin();a!=L.end();){
      bool ok=true;State w=*a;
      for(int p:widths())if(ok)for(int i:dirs(p==p0?w.u:w.v,p)){
        bool any=false;
        for(auto& [z,T]:forward(w,m,n,p,i))if(L.count(z)){any=true;break;}
        if(!any){ok=false;break;}
      }
      if(!ok){change=true;a=L.erase(a);}else a++;
    }
    if(!change)break;
  }
  cerr<<"live="<<L.size()<<endl;
  return L;
}
void graphOut(Set const& L,int m,int n){
    unordered_map<State,int,Hash> ids;
    for(auto w:L)ids.emplace(w,ids.size());
    for(auto w:L){
        cout<<ids.at(w);
        for(int p:widths())for(int i:dirs(p==p0?w.u:w.v,p)){
            cout<<" |";
            for(auto& [z,M]:forward(w,m,n,p,i))if(L.count(z)){
                cout<<" "<<ids.at(z);
                for(auto v:M)for(auto x:v)cout<<" "<<x;
            }
        }
        cout<<endl;
    }
}

// 从初始状态开始，不从任何旧文件读取数据。
int main(int argc,char** argv){
    assert(argc==4);
    mode=stoi(argv[1]);q=stoi(argv[2]);assert(q==5||q==7);
    assert(mode==601||mode==603||mode==605||F()||mode==619);
    assert(q==(mode==619||mode==605?7:5));
    r=mode==605?5:mode==613?7:19;AR=reflect(r);
    AFirst=reflect(p0); AQ=reflect(q);
    int m=p0,n=q; Set L=start(F()?-1:0);
    string pattern=argv[3];
    for(char c:pattern){
        if(c!='1'){
            int p=c=='x'?3:c=='y'?q:c-'0';assert(p==p0||(!F()&&p==q));
            L=raiseLevel(L,m,n,p);
            (p==p0?m:n)*=p;
        }
        cerr<<"stage "<<m<<" "<<n<<" "<<L.size()<<endl;
        assert(L.size()<115000);
        L=(c=='x'||c=='y'?slim:packed)(move(L),m,n);
    }
    assert(L.size()<10000);
    graphOut(L,m,n);
}
