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
bool scaled;int mode,model,goal;V wt;
V q;
int K,H=7;
vector<M> A5,A7;
Z Q(V x){Z u=0;for(int i=0;i<3;i++)u+=q[i]*x[i]*x[i];return u;}
V proj(V x,int d,int p){
    if((scaled&&p==5)||(mode==3&&p==3))return V{};
    x=red(x,d);
    for(auto a:x)if(a%p)return red(scale(x,inv(int(a),d)),d);
    abort();
}
vector<M> A3;
vector<M> dirs(V u,int p){
    vector<M> out;
    for(auto const& B:p==3?A3:p==5?A5:A7)
        if(red(act(B,u),p)==V{})out.push_back(B);
    assert(out.size()==(p==5?(scaled?6:mode==1?1:2):(p==3&&mode==3?4:2)));return out;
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
        for(int t=0;t<(model==111?6:2);t++)for(int u=0;u<8;u++){
            M G=I;
            if(t%2)swap(G[1],G[2]);if(t/2)swap(G[0],G[t/2]);
            for(int b=0;b<3;b++)if((u>>b)&1)G[b]=scale(G[b],-1);
            V w=red(act(G,r),7);
            if(w<mn){L.clear();mn=w;}
            if(w==mn)L.push_back(G);
        }
    }
}
pair<S,M> representative(S x,int d,int f,int h=0){
    if(h==0)h=H;
    auto& L=canonical[x.r[0]%7][x.r[1]%7][x.r[2]%7];
    pair<S,M> out;bool fresh=true;
    for(auto const& G:L){
        S y{red(act(G,x.r),h),proj(act(G,x.u),d,3),proj(act(G,x.v),f,5)};
        if(fresh||y<out.first){out={y,G};fresh=false;}
    }
    return out;
}
// 5 恰除范数时，唯一的 5 邻居与本点合并记录。
bool merged(){return mode==1;}
M ramified(V v){
    M R=I;
    for(int i=0;i<3;i++)if(v[i]%5==0){
        int a=(i+1)%3,b=(i+2)%3;
        int s=(v[b]-2*v[a])%5==0?1:-1;
        assert((v[b]-2*s*v[a])%5==0);
        R[i][i]=5;R[a][a]=3;R[b][b]=-3;
        R[a][b]=R[b][a]=-4*s;
        return R;
    }
    abort();
}
S companion(S x,M R,int h){
    x.r=red(scale(act(R,x.r),inv(5,h)),h);
    x.u=act(R,x.u);
    return x;
}
pair<S,M> canon(S x,int d,int f,int h=0){
    if(!h)h=H;
    auto A=representative(x,d,f,h);
    if(!merged())return A;
    assert(f==5);
    auto R=ramified(x.v);
    auto B=representative(companion(x,R,h),d,f,h);
    if(B.first<A.first){
        B.second=mul(B.second,R);
        return B;
    }
    return A;
}
Set start(){
    Set out;
    for(int i=0;i<343;i++){
        V r{i%7,(i/7)%7,i/49};
        if((Q(r)-K)%7)continue;
        for(int v=0;v<125;v++){
            V z{v%5,(v/5)%5,v/25};
            if(scaled?v!=0:mode==1?(!v||Q(z)%5):(Q(z)%5!=1&&Q(z)%5!=4))continue;
            for(int j=0;j<27;j++){
                V u{j%3,(j/3)%3,j/9};
                if(mode==3?j==0:Q(u)%3==2)out.insert(canon({r,u,z},3,5).first);
            }
        }
    }
    return out;
}
S advance(S s,int d,int f,M B,int p){
    s.r=act(B,s.r);s.u=act(B,s.u);s.v=act(B,s.v);
    auto& a=s.get(p);a=divp(a,p);
    if(p!=7)s.r=scale(s.r,inv(p,H));
    s.r=red(s.r,H);
    return s;
}
vector<pair<S,M>> nexts(S s,int d,int f,int p,M B){
    S x=advance(s,d,f,B,p);
    V w{};
    for(auto v:tr(B))if(red(v,p)!=V{})w=v;
    assert(w!=V{});
    int h=p==3?d/3:p==5?f/5:H/7;
    vector<pair<S,M>> E;
    for(int i=0;i<p;i++){
        S y=x;auto& a=y.get(p);
        for(int j=0;j<3;j++)a[j]+=h*i*w[j];
        y.r=red(y.r,H);assert((Q(y.r)-K)%H==0);
        if(p==5&&mode==1&&(red(y.v,5)==V{} || Q(y.v)%5))continue;
        auto [z,G]=canon(y,d,f);
        auto step=make_pair(z,mul(G,B));
        if(p!=5||mode!=1||find(E.begin(),E.end(),step)==E.end())E.push_back(step);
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
        int h=p==3?d:p==5?f:H;
        for(int a=0;a<p;a++)for(int b=0;b<p;b++){
            S y=s;auto& z=y.get(p);
            z[(i+1)%3]+=a*h;z[(i+2)%3]+=b*h;
            if(p==7){while((Q(z)-K)%(H*7))z[i]+=H;assert(z[i]<H*7);}
            bool ok=true;
            for(auto& B:dirs(z,p))
                if(!old.count(canon(advance(y,d1,f1,B,p),d,f).first)){
                    ok=false;break;
                }
            if(ok)out.insert(canon(y,d1,f1,p==7?H*7:H).first);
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
            V t=red(act(C,r),7);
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
                if(c==goal){
                    vector<V> rows;
                    for(int j=0;j<3;j++)if(t[j])rows.push_back(W[j]);
                    assert(!rows.empty());W={rows[0],rows[1%rows.size()],rows[2%rows.size()]};
                    auto& z=masks[r[0]][r[1]][r[2]];
                    if(find(z.begin(),z.end(),W)==z.end())z.push_back(W);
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
    if(!scan7(P,B,r,H))return false;
    if(f>1)for(auto& A:dirs(v,5)){
        M C=mul(A,B);
        bool skip=true;for(auto a:C)if(red(a,5)!=V{})skip=false;
        if(!skip&&!scan5(P,C,red(scale(act(A,r),inv(5,H)),H),divp(act(A,v),5),f/5))return false;
    }
    return true;
}
bool scan(Region& P,M B,V r,V u,V v,int d,int f,int last=-1){
    if(!scan5(P,B,r,v,f))return false;
    if(d>1)for(auto A:dirs(u,3)){
        M W=mul(A,B);bool skip=true;for(auto v:W)if(red(v,3)!=V{})skip=false;
        if(!skip&&!scan(P,W,red(scale(act(A,r),inv(3,H)),H),divp(act(A,u),3),red(act(A,v),f),d/3,f))
            return false;
    }
    return true;
}
struct Fast{int x[3],n[3];};
struct Cells{int start,count;};
struct Range{int start,count;};
using VI=vector<int>;
int coeff(const vector<Fast>& F,Cells c,const int* n,int mask){
  int hit=0;
  for(int i=c.start;i<c.start+c.count;i++){
    const int* v=F[i].x;
    Z d=Z(n[0])*v[0]+Z(n[1])*v[1]+Z(n[2])*v[2];
    hit|=d>0?1:d<0?2:0;
    if((hit&mask)==mask)break;
  }
  return hit&mask;
}
// 双方边法向量均无严格分离才保留，仅检查严格正侧。
int sat(const vector<Fast>& F,Cells c,Cells d,M const& T,int mask){
  for(int i=c.start;i<c.start+c.count;i++){
    const int* n=F[i].n;
    int a[3];
    for(int j=0;j<3;j++)a[j]=T[j][0]*n[0]+T[j][1]*n[1]+T[j][2]*n[2];
    mask=coeff(F,d,a,mask);
    if(!mask)break;
  }
  return mask;
}
Set packed(Set L,int m,int n){
  vector<S> U(L.begin(),L.end());L.clear();L.rehash(0);
  unordered_map<S,int,Hash> pos;
  pos.reserve(U.size()*2);
  for(int i=0;i<(int)U.size();i++)pos[U[i]]=i;
  cerr<<"start "<<U.size()<<endl;
  vector<Cells> C;vector<Fast> F;vector<Range> W(U.size());
  C.reserve((mode==1?(goal==158?3:7):12)*U.size());F.reserve((mode==1?(goal==158?12:28):50)*U.size());
  for(int begin=0;begin<(int)U.size();begin+=12000){
    int end=min(begin+12000,(int)U.size());
    vector<vector<Cell>> blocks(end-begin);
    #pragma omp parallel for schedule(dynamic,200) num_threads(4)
    for(int i=begin;i<end;i++){
        auto w=U[i];Region P=octants(true);
        scan(P,I,w.r,w.u,w.v,m,n);
        for(auto& p:P)blocks[i-begin].emplace_back(p);
    }
    for(int i=begin;i<end;i++){
        W[i]={int(C.size()),int(blocks[i-begin].size())};
        for(auto& A:blocks[i-begin]){
            C.push_back({int(F.size()),int(A.poly.size())});
            for(int k=0;k<(int)A.poly.size();k++){
                Fast a;
                for(int j=0;j<3;j++){
                   assert(abs(A.poly[k][j])<(1LL<<30)&&abs(A.ns[k][j])<(1LL<<22));
                   a.x[j]=A.poly[k][j];a.n[j]=A.ns[k][j];
                }
                F.push_back(a);
            }
        }
    }
    if(!(begin%600000))cerr<<"cells "<<end<<" "<<C.size()<<" "<<F.size()<<endl;
  }
  cerr<<"cells "<<C.size()<<" points "<<F.size()<<endl;
  // 搭建相容多边形图。每个目标编号同时记录六个必有动作中的哪一个。
  vector<int> dst;vector<Range> E(C.size());
  dst.reserve(C.size()*(mode==1?22:42));
  for(int begin=0;begin<(int)U.size();begin+=12000){
    int end=min(begin+12000,(int)U.size());
    int a=W[begin].start,b=W[end-1].start+W[end-1].count;
    vector<VI> tmp(b-a);
    #pragma omp parallel for schedule(dynamic,200) num_threads(4)
    for(int k=begin;k<end;k++){
        S w=U[k];int d=0;
        for(int p:{3,5,7})if(mode==0||(mode==3?p!=3:p!=5))for(auto const& A:dirs(w.get(p),p)){
            for(auto& [z,T]:nexts(w,m,n,p,A)){
                auto t=pos.find(z);if(t==pos.end())continue;
                auto h=W[t->second];auto TT=tr(T);
                
                for(int x=W[k].start;x<W[k].start+W[k].count;x++)
                  for(int y=h.start;y<h.start+h.count;y++)
                    if(int mask=sat(F,C[x],C[y],T,1))
                      if(sat(F,C[y],C[x],TT,mask))tmp[x-a].push_back(8*y+d);
            }
            d++;
        }
    }
    for(int i=a;i<b;i++){
        E[i]={int(dst.size()),int(tmp[i-a].size())};
        dst.insert(dst.end(),tmp[i-a].begin(),tmp[i-a].end());
    }
  }
  cerr<<"edges "<<dst.size()<<endl;
  F.clear();F.shrink_to_fit();pos.clear();pos.rehash(0);
  vector<char> alive(C.size(),1);
  for(;;){
    bool change=false;
    for(int i=0;i<(int)C.size();i++)if(alive[i]){
      int mask=0;
      for(int j=E[i].start;j<E[i].start+E[i].count;j++){
        int r=dst[j];
        if(alive[r/8])mask|=1<<(r%8);
      }
      if(mask!=(mode==0?63:15)){alive[i]=0;change=true;}
    }
    if(!change)break;
  }
  Set R;
  for(int i=0;i<(int)U.size();i++){
    auto w=W[i];for(int j=w.start;j<w.start+w.count;j++)if(alive[j]){R.insert(U[i]);break;}
  }
  cerr<<"live="<<count(alive.begin(),alive.end(),char(1))<<" states="<<R.size()<<endl;
  return R;
}


int main(int argc,char** argv){
    assert(argc==4);
    mode=atoi(argv[1])%10;model=atoi(argv[1])/10;goal=atoi(argv[2]);scaled=mode==5;
    assert(mode==0||mode==1||mode==3||mode==5);
    q=V{1,1,1};A3=rotations3;A5=rotations5;A7=rotations7;
    int s;
    if(model==123){s=6;wt={1,2,3};}
    else if(model==112){
        s=2;wt={1,1,2};
        starts={{V{1,1,0},V{-1,1,0},V{0,0,1}},
                {V{1,0,1},V{-1,0,1},V{0,1,0}}};
    }
    else{assert(model==111);s=1;wt={1,1,1};starts={I};}
    for(auto T:starts)for(int j=0;j<3;j++){
        assert(dot(T[j],T[j])*wt[j]==s);
        assert((model==123?T[j][0]:T[j][1]+T[j][2]+(model==111?T[j][0]:0))%2);
        for(int i=0;i<j;i++)assert(!dot(T[i],T[j]));
    }
    K=(goal*inv(s,7)%7+7)%7;initialize();make_masks();
    int d=3,f=5;
    Set L=start();
    for(char c:string(argv[3])){
        if(c=='n')L=packed(move(L),d,f);
        else{
            if(c=='3'||c=='5'||c=='7'){
                assert(c!='3'||mode!=3);
                L=raiseLevel(L,d,f,c-'0');
                if(c=='3')d*=3;else if(c=='5')f*=5;else H*=7;
            }
            cerr<<d<<" "<<f<<" "<<H<<" start "<<L.size();

        }
        cerr<<" states "<<L.size()<<endl;
    }
    if(merged()){
        Set U=L;
        for(auto x:L){
            S y=companion(x,ramified(x.v),H);
            auto z=representative(y,d,f).first;
            assert(canon(z,d,f).first==x);
            U.insert(z);
        }
        L=move(U);
    }
    cout<<d<<" "<<f<<" "<<H<<" "<<L.size()<<"\n";
    for(auto& s:L){
        for(auto v:{s.r,s.u,s.v})for(auto x:v)cout<<x<<" ";
        cout<<"\n";
    }
}
