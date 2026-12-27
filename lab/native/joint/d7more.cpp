// d=7 的加权三平方。用三个局部方向筛选。C++17，使用有符号 128 位整数。
#include "cones.hpp"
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
vector<M> moves_133[2]={
{
{V{5,0,0},V{0,4,3},V{0,-3,4}},
{V{5,0,0},V{0,4,-3},V{0,-3,-4}},
{V{1,6,6},V{2,2,-3},V{-2,3,-2}},
{V{1,6,-6},V{2,2,3},V{-2,3,2}},
{V{1,-6,6},V{2,3,2},V{-2,2,3}},
{V{1,-6,-6},V{2,3,-2},V{-2,2,-3}},
},
{
{V{5,6,6},V{2,1,-6},V{-2,6,-1}},
{V{5,6,-6},V{2,1,6},V{-2,6,1}},
{V{5,-6,6},V{2,6,1},V{-2,1,6}},
{V{5,-6,-6},V{2,6,-1},V{-2,1,-6}},
{V{1,12,0},V{4,-1,0},V{0,0,-7}},
{V{1,0,12},V{4,0,-1},V{0,-7,0}},
{V{1,0,-12},V{4,0,1},V{0,-7,0}},
{V{1,-12,0},V{4,1,0},V{0,0,-7}},
},
};
V q;
int K;
vector<M> A5,A7;
Z Q(V x){Z u=0;for(int i=0;i<3;i++)u+=q[i]*x[i]*x[i];return u;}
V proj(V x,int d,int p){
    x=red(x,d);
    for(auto a:x)if(a%p)return red(scale(x,inv(int(a),d)),d);
    abort();
}
M flip(V x,int t){
    int a=q[1]==1?t:0,b=q[1]==1?2:t+1;
    int s=(x[a]-x[b])%4 ? 1:-1;
    M B=I;
    for(auto& v:B)v=scale(v,2);
    B[a][a]=1;B[a][b]=3*s;B[b][a]=1;B[b][b]=-s;
    return B;
}
vector<M> dirs(V u,int p){
    vector<M> out;
    if(p==2)return {flip(u,0),flip(u,1)};
    for(auto const& B:p==5?A5:A7)
        if(red(act(B,u),p)==V{})out.push_back(B);
    assert(out.size()==2);return out;
}
struct S{
    V r,u,v;
    bool operator<(S const& x)const{return tie(r,u,v)<tie(x.r,x.u,x.v);}
    bool operator==(S const& x)const{return r==x.r&&u==x.u&&v==x.v;}
    V& get(int p){return p==2?u:p==5?v:r;}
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
    for(auto A:{A5,A7})for(auto B:A){
        int p=(A.size()==6?5:7);
        for(int i=0;i<3;i++){
            assert(Q(act(B,I[i]))==q[i]*p*p);
            for(int j=0;j<i;j++){
                V t=I[i];t[j]=1;
                assert(Q(act(B,t))==(q[i]+q[j])*p*p);
            }
            assert(dot(B[i],V{1,1,1})%2!=0);
        }
    }
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)for(int k=0;k<7;k++){
        V r{ i,j,k },mn{7,7,7};
        auto& L=canonical[i][j][k];
        for(int t=0;t<2;t++)for(int u=0;u<8;u++){
            M G=I;
            if(t)swap(G[q[1]==1?0:1],G[q[1]==1?1:2]);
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
        S y{red(act(G,x.r),7),proj(act(G,x.u),d,2),proj(act(G,x.v),f,5)};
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
            int g=(Q(z)*q[1]*3)%5;
            if(g!=1&&g!=4)continue;
            for(int a:{1,3})for(int b:{1,3})
                out.insert(canon({r,{1,a,b},z},4,5).first);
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
    int h=p==2?d/2:p==5?f/5:1;
    vector<pair<S,M>> E;
    for(int i=0;i<p;i++){
        S y=x;auto& a=y.get(p);
        for(int j=0;j<3;j++)a[j]+=h*i*w[j];
        y.r=red(y.r,7);
        auto [z,G]=canon(y,d,f);
        E.push_back({z,mul(G,B)});
    }
    return E;
}
Set raiseLevel(Set const& old,int d,int f,int p){
    int d1=p==2?d*p:d,f1=p==5?f*p:f;
    Set out;
    for(S s:old){
        V v=s.get(p);
        int i=0;while(v[i]%p==0)i++;
        assert(v[i]==1);
        int h=p==2?d:f;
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


vector<V> masks[7][7][7];
void make_masks(){
    for(int i=0;i<343;i++){
        V r{i%7,(i/7)%7,i/49};
        if((Q(r)-K)%7)continue;
        for(int m=0;m<8;m++){
            V t=r,s{};
            for(int j=0;j<3;j++)if(t[j]){
                s[j]=(m>>j)&1?-1:1;
                t[j]=(4*t[j]*s[j]+28)%7;
            }
            if(dot(t,q)%7!=1)continue;
            vector<int> b;
            for(int j=0;j<3;j++)for(int a=0;a<q[j];a++)b.push_back(t[j]);
            int c=49*int(b.size())-24;
            for(int a=0;a<int(b.size());a++)for(int j=0;j<a;j++)c-=8*(b[a]*b[j]%7);
            auto& z=masks[r[0]][r[1]][r[2]];
            if(c==K&&find(z.begin(),z.end(),s)==z.end())z.push_back(s);
        }
    }
}
bool scan5(Region& P,M B,V r,V v,int f){
    for(auto s:masks[r[0]][r[1]][r[2]]){
        M C;
        int k=0;
        for(int i=0;i<3;i++)if(s[i])C[k++]=scale(B[i],s[i]);
        assert(k);
        for(int i=k;i<3;i++)C[i]=C[0];
        subtract(P,C);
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
    if(d>2)for(int j=0;j<2;j++)if(j!=last){
        M A=flip(u,j);
        if(!scan(P,mul(A,B),red(scale(act(A,r),4),7),divp(act(A,u),2),red(act(A,v),f),d/2,f,j))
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
  C.reserve(12*U.size());F.reserve(50*U.size());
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
  dst.reserve(C.size()*42);
  for(int begin=0;begin<(int)U.size();begin+=12000){
    int end=min(begin+12000,(int)U.size());
    int a=W[begin].start,b=W[end-1].start+W[end-1].count;
    vector<VI> tmp(b-a);
    #pragma omp parallel for schedule(dynamic,200) num_threads(4)
    for(int k=begin;k<end;k++){
        S w=U[k];int d=0;
        for(int p:{2,5,7})for(auto const& A:dirs(w.get(p),p)){
            for(auto& [z,T]:nexts(w,m,n,p,A)){
                auto t=pos.find(z);if(t==pos.end())continue;
                auto h=W[t->second];auto TT=tr(T);
                for(int i=0;i<3;i++)for(int j=0;j<3;j++)T[i][j]*=q[i]*(3/q[j]);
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
      if(mask!=63){alive[i]=0;change=true;}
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
    bool a=atoi(argv[1])==113;
    q=a?V{1,1,3}:V{1,3,3};
    A5=a?moves_113[0]:moves_133[0];
    A7=a?moves_113[1]:moves_133[1];
    K=atoi(argv[2]);initialize();make_masks();
    int d=4,f=5;
    Set L=start();
    for(char c:string(argv[3])){
        if(c=='n')L=packed(move(L),d,f);
        else{
            if(c=='2'||c=='5'){
                L=raiseLevel(L,d,f,c-'0');
                if(c=='2')d*=2;else f*=5;
            }
            cerr<<d<<" "<<f<<" start "<<L.size();

        }
        cerr<<" states "<<L.size()<<endl;
    }
    cout<<d<<" "<<f<<" "<<L.size()<<"\n";
    for(auto& s:L){
        for(auto v:{s.r,s.u,s.v})for(auto x:v)cout<<x<<" ";
        cout<<"\n";
    }
}
