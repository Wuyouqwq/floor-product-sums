// 分母 5 余 2、3 的四项构造。C++17，单线程。
#include "cones.hpp"


struct Fast{int x[3];short n[3];};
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
// 双方边法向量均无严格分离才保留，只取同向交集。
int sat(const vector<Fast>& F,Cells c,Cells d,M const& T,int mask){
  for(int i=c.start;i<c.start+c.count;i++){
    const short* n=F[i].n;
    int a[3];
    for(int j=0;j<3;j++)a[j]=T[j][0]*n[0]+T[j][1]*n[1]+T[j][2]*n[2];
    mask=coeff(F,d,a,mask);
    if(!mask)break;
  }
  return mask;
}

namespace Alpha {
// 甲图。3、5 作转移，7 只作辅助反射。
constexpr int P0=7,Q0=3;
vector<M> reflect(int p){
    vector<M> L;
    for(int a=-4;a<=4;a++)for(int b=-4;b<=4;b++)for(int c=-4;c<=4;c++){
        V u={a,b,c};
        if(dot(u,u)!=(p==7?14:p))continue;
        if(find_if(L.begin(),L.end(),[&](M const& B){return red(act(B,u),p)==V{};})!=L.end())continue;
        M B;
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)B[i][j]=p*(i==j)-(p==7?1:2)*u[i]*u[j];
        if(find(L.begin(),L.end(),B)==L.end())L.push_back(B);
    }
    assert(L.size()==p+1);
    return L;
}
vector<M> Afirst,A5=reflect(5);
vector<M> Alast;
vector<int> dirs(V u,int p){
    vector<int> out;int i=0;
    for(auto& B:(p==Q0?Afirst:p==5?A5:Alast)){
        if(red(act(B,u),p)==V{})out.push_back(i);
        i++;
    }
    assert(out.size()==(p==7?1:2));
    return out;
}
struct State{
    V u,v,w;
    bool operator==(State const& a)const{return u==a.u&&v==a.v&&w==a.w;}
    bool operator<(State const& a)const{return tie(v,u,w)<tie(a.v,a.u,a.w);}
};
struct Hash{
    size_t operator()(State const& w)const{
        uint64_t a=3;
        for(auto v:{w.u,w.v,w.w})for(auto x:v)a=a*100003+x;
        return a^(a>>33);
    }
};
using Set=unordered_set<State,Hash>;
// u 可整体取反，v 与真实方向一致，w 只记录直线。若前两组标签已定下符号和次序，w 可直接将首坐标化为 1。
pair<State,M> canon(State w,int m,int n){
    pair<State,M> out;
    V r=red(w.w,7),v=red(w.v,n),u=red(w.u,m);
    bool simple=true;
    for(int i=0;i<3;i++){
        if(u[i]>m/2)u[i]-=m;if(v[i]>n/2)v[i]-=n;
        if(v[i]==0&&u[i]==0)simple=false;
        for(int j=0;j<i;j++)if(abs(v[i])==abs(v[j])&&abs(u[i])==abs(u[j]))simple=false;
    }
    constexpr int inv7[]={0,1,4,5,2,3,6};
    for(int t:{1,-1})for(int c=1;c<=(simple?1:6);c++){
        array<array<int,5>,3> K;
        for(int i=0;i<3;i++){
            int b=r[i]*c%7;if(b>3)b-=7;
            int s=(v[i]<0||(v[i]==0&&(u[i]*t<0||(u[i]==0&&b<0))))?-1:1;
            K[i]={int(v[i]*s),int(t*u[i]*s),b*s,i,s};
        }
        sort(K.begin(),K.end());
        State z;M G;
        for(int i=0;i<3;i++){auto [a,b,r7,j,s]=K[i];z.w[i]=r7;z.v[i]=a;z.u[i]=b;G[i]=scale(I[j],s);}
        z.w=red(scale(z.w,inv7[red(z.w,7)[0]]),7);
        if((t==1&&c==1)||z<out.first)out={z,G};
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
Set start(){
    Set L;
    for(int a=0;a<Q0*Q0*Q0;a++)for(int b=0;b<125;b++){
        V u={a%Q0,a/Q0%Q0,a/(Q0*Q0)},v={b%5,b/5%5,b/25};
        if(dot(u,u)%Q0==Q0-1&&dot(v,v)%5==1)for(int k=0;k<P0*P0*P0;k++){
        V w={k%P0,k/P0%P0,k/(P0*P0)};
        if(k&&dot(w,w)%P0==0&&w[0]==1){L.insert(canon({u,v,w},Q0,5).first);}}
    }
    return L;
}
pair<State,M> nextKey(State w,int m,int n,int p,int i);
Set raiseLevel(Set const& L,int m,int n,int p){
    Set out;
    for(auto& w:L)for(V v:(p==Q0?lift(w.u,m,Q0,Q0-1):lift(w.v,n,5,1))){
        State z=w;if(p==Q0)z.u=v;else z.v=v;
        int a=p==Q0?m*Q0:m,b=p==5?n*5:n;
        auto k=canon(z,a,b).first;
        bool ok=true;
        for(int i:dirs(p==Q0?k.u:k.v,p))if(!L.count(nextKey(k,a,b,p,i).first)){ok=false;break;}
        if(ok)out.insert(k);if(out.size()>1900000)return out;
    }
    return out;
}
pair<State,M> nextKey(State w,int m,int n,int p,int i){
    M B=(p==Q0?Afirst:p==5?A5:Alast)[i];
    V u=act(B,w.u),v=act(B,w.v);
    w.u=p==Q0?divp(u,Q0):scale(u,inv(p,m));
    w.v=p==5?divp(v,5):scale(v,inv(p,n));
    w.w=scale(act(B,w.w),inv(p,P0));
    auto [z,G]=canon(w,p==Q0?m/Q0:m,p==5?n/5:n);
    return {z,mul(G,B)};
}
// 分母 5 最多一步，分母 3 最多五步。更高次幂只用来限定边的目标。
bool check5(Region& P,M const& B,V v,int n,int last=-1){
    V a=red(v,5);
    if(a[0]&&a[1]&&a[2]){
        M T;
        int i=0;
        for(int k=0;k<3;k++){
            V t=B[k];
            if(a[k]>=3)t=scale(t,-1);
            int idx=(a[k]==1||a[k]==4)?i++:2;
            T[idx]=t;
        }
        assert(i==2);
        subtract(P,T);
        if(P.empty())return false;
    }
    if(n>5)for(int i:dirs(v,5))if(i!=last)
        if(!check5(P,mul(A5[i],B),divp(act(A5[i],v),5),n/5,i))return false;
    return true;
}
// 以每个首素数的路径终点为中心，检查两侧的分母 5 路径。
bool checkFirst(Region& P,M const& B,V u,V v,int m,int n,int last=-1){
    if(!check5(P,B,v,min(n,25)))return false;
    m=min(m,243);
    if(m>1)for(int i:dirs(u,Q0))if(i!=last)
        if(!checkFirst(P,mul(Afirst[i],B),divp(act(Afirst[i],u),Q0),
            red(scale(act(Afirst[i],v),inv(Q0,n)),n),m/Q0,n,i))return false;
    return true;
}
// 一步降一位，模素数的列空间只有一个自由数位。
vector<pair<State,M>> forward(State w,int m,int n,int p,int i){
    M B=(p==Q0?Afirst:p==5?A5:Alast)[i];
    V u=act(B,w.u),v=act(B,w.v);
    w.u=p==Q0?divp(u,Q0):scale(u,inv(p,m));
    w.v=p==5?divp(v,5):scale(v,inv(p,n));
    w.w=p==P0?divp(act(B,w.w),P0):scale(act(B,w.w),inv(p,P0));
    V line=B[0];for(auto x:B)if(red(x,p)!=V{})line=x;
    int h=(p==Q0?m:p==5?n:P0)/p;
    vector<pair<State,M>> outs;
    for(int a=0;a<p;a++){
        State S=w;
        for(int j=0;j<3;j++)(p==Q0?S.u:p==5?S.v:S.w)[j]+=a*line[j]*h;
        auto [z,G]=canon(S,m,n);
        outs.push_back({z,mul(G,B)});
    }
    return outs;
}
// 当模 7 的向量归零时原直线仍与之正交，配对不要求对方本原。
pair<State,M> flip7(State w,int m,int n){
    M H=Alast.at(dirs(w.w,7)[0]);
    w.u=scale(act(H,w.u),inv(7,m)); w.v=scale(act(H,w.v),inv(7,n));
    auto [y,G]=canon(w,m,n);
    return {y,mul(G,H)};
}
using Key=uint64_t;
Key encode(State w,int m,int n){
    Key k=w.w[1]*7+w.w[2];assert(w.w[0]==1);
    for(int j=0;j<3;j++)k=(k*m+(w.u[j]+m)%m)*n+w.v[j];
    return k;
}
State decode(Key k,int m,int n){
    State w;w.w[0]=1;
    for(int i=2;i>=0;i--){w.v[i]=k%n;k/=n;w.u[i]=k%m;k/=m;if(w.u[i]>m/2)w.u[i]-=m;}
    w.w[1]=k/7;w.w[2]=k%7;return w;
}
Set packed(Set L,int m,int n){
  vector<Key> S; S.reserve(L.size()/2+1); for(auto const& a:L){auto f=flip7(a,m,n).first;assert(flip7(f,m,n).first==a);if(!(f<a))S.push_back(encode(a,m,n));}L.clear();L.rehash(0);
  unordered_map<Key,int> pos;
  pos.reserve(S.size()*2);
  for(int i=0;i<(int)S.size();i++)pos[S[i]]=i;
  cerr<<"start "<<S.size()<<endl;
  vector<Cells> C;vector<Fast> F;vector<Range> W(S.size());
  if(S.size()>90000){C.reserve(2600000);F.reserve(10700000);}else{C.reserve(2*S.size());F.reserve(7*S.size());}
  for(int begin=0;begin<(int)S.size();begin+=12000){
    int end=min(begin+12000,(int)S.size());
    vector<vector<Cell>> blocks(end-begin);

    for(int i=begin;i<end;i++){
        auto w=decode(S[i],m,n);Region P=octants(true);
        if(checkFirst(P,I,w.u,w.v,m,n))for(int j:dirs(w.w,P0)){
            M T=Alast[j];
            if(!checkFirst(P,T,red(scale(act(T,w.u),inv(P0,m)),m),red(scale(act(T,w.v),inv(P0,n)),n),m,n))break;
        }
        for(auto& p:P)blocks[i-begin].emplace_back(p);
    }
    for(int i=begin;i<end;i++){
        W[i]={int(C.size()),int(blocks[i-begin].size())};
        for(auto& A:blocks[i-begin]){
            if(F.size()+A.poly.size()>10600000||C.size()>2550000)exit(3);
            C.push_back({int(F.size()),int(A.poly.size())});
            for(int k=0;k<(int)A.poly.size();k++){
                Fast a;
                for(int j=0;j<3;j++){
                   assert(abs(A.poly[k][j])<(1LL<<31)&&abs(A.ns[k][j])<(1LL<<15));
                   a.x[j]=A.poly[k][j];a.n[j]=A.ns[k][j];
                }
                F.push_back(a);
            }
        }
    }
    if(F.size()>10600000||C.size()>2550000)exit(3);
    if(!(begin%120000))cerr<<"cells "<<end<<" "<<C.size()<<" "<<F.size()<<endl;
  }
  cerr<<"cells "<<C.size()<<" points "<<F.size()<<endl;
  // 搭建相容多边形图。每个目标编号同时记录四个必有动作中的哪一个。
  vector<int> dst;vector<Range> E(C.size());
  if(C.size()>900000)dst.reserve(25000000);else dst.reserve(C.size()*P0);
  for(int begin=0;begin<(int)S.size();begin+=12000){
    int end=min(begin+12000,(int)S.size());
    int a=W[begin].start,b=W[end-1].start+W[end-1].count;
    vector<VI> tmp(b-a);

    for(int k=begin;k<end;k++){
        State w=decode(S[k],m,n);int d=0;
        for(int p:{Q0,5})for(int i:dirs(p==Q0?w.u:p==5?w.v:w.w,p)){
            for(auto& [z,T]:forward(w,m,n,p,i)){
                auto t=pos.find(encode(z,m,n));
                if(t==pos.end()){auto [zz,G]=flip7(z,m,n);t=pos.find(encode(zz,m,n));if(t==pos.end())continue;T=mul(G,T);}
                auto h=W[t->second];auto TT=tr(T);
                for(int x=W[k].start;x<W[k].start+W[k].count;x++)
                  for(int y=h.start;y<h.start+h.count;y++)
                    if(int mask=sat(F,C[x],C[y],T,1))
                      if(sat(F,C[y],C[x],TT,mask))tmp[x-a].push_back(4*y+d);
            }
            d++;
        }
    }
    for(int i=a;i<b;i++){
        E[i]={int(dst.size()),int(tmp[i-a].size())};
        if(dst.size()+tmp[i-a].size()>25000000)exit(3);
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
        if(alive[r/4])mask|=1<<(r%4);
      }
      if(mask!=15){alive[i]=0;change=true;}
    }
    if(!change)break;
  }
  E.clear();E.shrink_to_fit();dst.clear();dst.shrink_to_fit();
  Set R;
  for(int i=0;i<(int)S.size();i++){
    auto w=W[i];for(int j=w.start;j<w.start+w.count;j++)if(alive[j]){auto q=decode(S[i],m,n);R.insert(q);R.insert(flip7(q,m,n).first);break;}
  }
  cerr<<"live="<<count(alive.begin(),alive.end(),char(1))<<" states="<<R.size()<<endl;
  return R;
}

void graphOut(Set const& L,int m,int n){
    unordered_map<State,int,Hash> ids;
    for(auto w:L)ids.emplace(w,ids.size());
    for(auto w:L){
        cout<<ids.at(w);
        for(int p:{Q0,5})for(int i:dirs(p==Q0?w.u:p==5?w.v:w.w,p)){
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
int solve(){
    Afirst=reflect(Q0);Alast=reflect(P0);
    int m=3,n=5;Set L=start();
    string pattern="13533353";
    for(char c:pattern){
        if(c!='1'){
            int p=c-'0';
            L=raiseLevel(L,m,n,p);
            (p==Q0?m:n)*=p;
        }
        cerr<<"stage "<<m<<" "<<n<<" "<<L.size()<<endl;
        if(L.size()>1900000)return 2;
        L=packed(move(L),m,n);
    }

    if(L.size()>50000)return 2;
    graphOut(L,m,n);return 0;
}





}
namespace Beta {
// 乙图。3、7 作转移，11 只作辅助反射。
vector<M> reflect(int p){
    vector<M> L;
    for(int i=0;i<3;i++)for(int j:{1,-1})for(int k:{1,-1}){
        V u={1,j,k};
        if(p==3){if(i)continue;}
        else if(p==7){if(i==2)continue;u={1,(2+i)*j,(3-i)*k};}
        else{assert(p==11);u[i]*=3;}
        M B;
        for(int a=0;a<3;a++)for(int b=0;b<3;b++)B[a][b]=p*(a==b)-(p==7?1:2)*u[a]*u[b];
        L.push_back(B);
    }
    return L;
}
// 4、8、12 个反射分别对应本原零范数直线。
const vector<M> A3=reflect(3),A11=reflect(11),A7=reflect(7);
vector<int> dirs(V u,int p){
    vector<int> out;int i=0;
    for(auto& B:(p==3?A3:p==7?A7:A11)){
        if(red(act(B,u),p)==V{})out.push_back(i);
        i++;
    }
    assert(out.size()==(p==11?1:2));
    return out;
}
int prop(int pin,M const& B){
    for(int i=0;i<3;i++)if(B[i][pin]%2)return i;
    abort();
}
V project(V l){
    for(int i=0;i<3;i++)if(l[i]%11)return red(scale(l,inv(int(red(l,11)[i]),11)),11);
    abort();
}
struct State{
    V u,v,w,l;int pin=0;
    bool operator==(State const& a)const{return u==a.u&&v==a.v&&w==a.w&&l==a.l&&pin==a.pin;}
    bool operator<(State const& a)const{return tie(v,u,w,l,pin)<tie(a.v,a.u,a.w,a.l,a.pin);}
};
struct Hash{
    size_t operator()(State const& w)const{
        uint64_t a=3+w.pin;
        for(auto v:{w.u,w.v,w.w,w.l})for(auto x:v)a=a*100003+x;
        return a^(a>>33);
    }
};
using Set=unordered_set<State,Hash>;
// 带号置换把 v 化到 (0,1,2)。l 的首坐标化为 1，再用零余数坐标的符号让 l[1] 在 1 到 5。
V orient(V v,int m){
    v=red(v,m);
    for(auto t:v)if(t)return t*2<m?v:red(scale(v,-1),m);
    abort();
}
pair<State,M> canon(State w,int m,int n){
    M G{};V v=red(w.v,5);assert(n==5);
    for(int i=0;i<3;i++)G[min(v[i],5-v[i])][i]=v[i]<=2?1:-1;
    V l=project(act(G,w.l));
    assert(l[0]==1&&l[1]&&l[2]);
    if(l[1]>=6){G[0]=scale(G[0],-1);l=project(act(G,w.l));}
    assert(red(act(G,w.v),5)==(V{0,1,2}));
    return {{orient(act(G,w.u),m),{0,1,2},orient(act(G,w.w),7),l,prop(w.pin,G)},G};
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
Set start(){
    Set L;
    vector<V> extra;
    for(int k=0;k<1331;k++){
        V l={k%11,k/11%11,k/121};
        if(k&&dot(l,l)%11==0&&l==project(l))extra.push_back(l);
    }
    // 对 5 的非零零范数向量，已可先用带号置换把它固定到 (0,1,2)。
    for(int a=0;a<27;a++)for(int b:{55}){
        V u={a%3,a/3%3,a/9},v={b%5,b/5%5,b/25};
        if(dot(u,u)%3==2&&b&&dot(v,v)%5==0)for(int k=0;k<343;k++){
        V w={k%7,k/7%7,k/49};
        if(dot(w,w)%7==6)for(auto l:extra)for(int pin=0;pin<3;pin++)L.insert(canon({u,v,w,l,pin},3,5).first);}
    }
    return L;
}
pair<State,M> nextKey(State w,int m,int n,int p,int i);
Set raiseLevel(Set const& L,int m,int n,int p){
    assert(p==3);
    Set out;
    for(auto& w:L)for(V v:lift(w.u,m,3,2)){
        State z=w;z.u=v;
        int a=m*3,b=n;
        auto k=canon(z,a,b).first;
        bool ok=true;
        for(int i:dirs(k.u,p))if(!L.count(nextKey(k,a,b,p,i).first)){ok=false;break;}
        if(ok)out.insert(k);
    }
    return out;
}
pair<State,M> nextKey(State w,int m,int n,int p,int i){
    M B=(p==3?A3:p==7?A7:A11)[i];
    w.pin=prop(w.pin,B);
    V u=act(B,w.u),v=act(B,w.v);
    w.l=p==11?divp(act(B,w.l),11):scale(act(B,w.l),inv(p,11));
    w.u=p==3?divp(u,3):scale(u,inv(p,m));
    w.v=scale(v,inv(p,n));
    w.w=scale(act(B,w.w),inv(p,7));
    auto [z,G]=canon(w,m/3,n);
    return {z,mul(G,B)};
}
// 模 5 的标签为 0、±1、±2。两个非零项应取正号，零余数的绝对值应小于与它配对的项。
bool check3(Region& P,M const& B,V u,V v,int m,int pin,int last=-1){
    V a=red(v,5);
    int z=0;while(z<3&&a[z]!=0)z++;
    assert(z<3);
    for(int c=0;c<3;c++)if(c!=z&&c!=prop(pin,B)){
        int t=3-z-c;
        M T;
        for(int i=0;i<3;i++){
            T[0][i]=(a[t]<3?1:-1)*B[t][i]+B[z][i];
            T[1][i]=(a[t]<3?1:-1)*B[t][i]-B[z][i];
            T[2][i]=(a[c]<3?1:-1)*B[c][i];
        }
        subtract(P,T);
        if(P.empty())return false;
    }
    if(m>1)for(int i:dirs(u,3))if(i!=last)
        if(!check3(P,mul(A3[i],B),divp(act(A3[i],u),3),
            red(scale(act(A3[i],v),2),5),m/3,pin,i))return false;
    return true;
}
// 一步降一位，模素数的列空间只有一个自由数位。
vector<pair<State,M>> forward(State w,int m,int n,int p,int i){
    M B=(p==3?A3:p==7?A7:A11)[i];
    w.pin=prop(w.pin,B);
    V u=act(B,w.u),v=act(B,w.v);
    w.l=p==11?divp(act(B,w.l),11):scale(act(B,w.l),inv(p,11));
    w.u=p==3?divp(u,3):scale(u,inv(p,m));
    w.v=scale(v,inv(p,n));
    w.w=p==7?divp(act(B,w.w),7):scale(act(B,w.w),inv(p,7));
    V line=B[0];for(auto x:B)if(red(x,p)!=V{})line=x;
    int h=p==3?m/3:1;
    vector<pair<State,M>> outs;
    for(int a=0;a<p;a++){
        State S=w;
        for(int j=0;j<3;j++)(p==3?S.u:p==7?S.w:S.l)[j]+=a*line[j]*h;
        auto [z,G]=canon(S,m,n);
        outs.push_back({z,mul(G,B)});
    }
    return outs;
}
Set packed(Set L,int m,int n){
  vector<State> S(L.begin(),L.end());L.clear();L.rehash(0);
  unordered_map<State,int,Hash> pos;
  pos.reserve(S.size()*2);
  for(int i=0;i<(int)S.size();i++)pos[S[i]]=i;
  cerr<<"start "<<S.size()<<endl;
  vector<Cells> C;vector<Fast> F;vector<Range> W(S.size());
  C.reserve(2*S.size());F.reserve(7*S.size());
  for(int begin=0;begin<(int)S.size();begin+=12000){
    int end=min(begin+12000,(int)S.size());
    vector<vector<Cell>> blocks(end-begin);
    for(int i=begin;i<end;i++){
        auto w=S[i];Region P=octants(true);
        auto check7=[&](M H,V u,V v,V z){
            if(!check3(P,H,u,v,m,w.pin))return false;
            for(int j:dirs(z,7)){
                M T=A7[j];
                if(!check3(P,mul(T,H),red(scale(act(T,u),inv(7,m)),m),red(scale(act(T,v),3),5),m,w.pin))return false;
            }
            return true;
        };
        if(check7(I,w.u,w.v,w.w))for(int j:dirs(w.l,11)){
            M T=A11[j];
            if(!check7(T,red(scale(act(T,w.u),inv(11,m)),m),red(act(T,w.v),5),act(T,w.w)))break;
        }
        for(auto& p:P)blocks[i-begin].emplace_back(p);
    }
    for(int i=begin;i<end;i++){
        W[i]={int(C.size()),int(blocks[i-begin].size())};
        for(auto& A:blocks[i-begin]){
            C.push_back({int(F.size()),int(A.poly.size())});
            for(int k=0;k<(int)A.poly.size();k++){
                Fast a;
                for(int j=0;j<3;j++){
                   assert(abs(A.poly[k][j])<(1LL<<30)&&abs(A.ns[k][j])<(1LL<<15));
                   a.x[j]=A.poly[k][j];a.n[j]=A.ns[k][j];
                }
                F.push_back(a);
            }
        }
    }
    if(F.size()>6500000||C.size()>1500000)exit(3);
    if(!(begin%600000))cerr<<"cells "<<end<<" "<<C.size()<<" "<<F.size()<<endl;
  }
  cerr<<"cells "<<C.size()<<" points "<<F.size()<<endl;
  // 搭建相容多边形图。每个目标编号同时记录四个必有动作中的哪一个。
  vector<int> dst;vector<Range> E(C.size());
  dst.reserve(C.size()*16);
  for(int begin=0;begin<(int)S.size();begin+=12000){
    int end=min(begin+12000,(int)S.size());
    int a=W[begin].start,b=W[end-1].start+W[end-1].count;
    vector<VI> tmp(b-a);
    for(int k=begin;k<end;k++){
        State w=S[k];int d=0;
        for(int p:{3,7})for(int i:dirs(p==3?w.u:p==7?w.w:w.l,p)){
            for(auto& [z,T]:forward(w,m,n,p,i)){
                auto t=pos.find(z);if(t==pos.end())continue;
                auto h=W[t->second];auto TT=tr(T);
                for(int x=W[k].start;x<W[k].start+W[k].count;x++)
                  for(int y=h.start;y<h.start+h.count;y++)
                    if(int mask=sat(F,C[x],C[y],T,1))
                      if(sat(F,C[y],C[x],TT,mask))tmp[x-a].push_back(4*y+d);
            }
            d++;
        }
    }
    for(int i=a;i<b;i++){
        E[i]={int(dst.size()),int(tmp[i-a].size())};
        dst.insert(dst.end(),tmp[i-a].begin(),tmp[i-a].end());
        if(dst.size()>42000000)exit(3);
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
        if(alive[r/4])mask|=1<<(r%4);
      }
      if(mask!=15){alive[i]=0;change=true;}
    }
    if(!change)break;
  }
  Set R;
  for(int i=0;i<(int)S.size();i++){
    auto w=W[i];for(int j=w.start;j<w.start+w.count;j++)if(alive[j]){R.insert(S[i]);break;}
  }
  cerr<<"live="<<count(alive.begin(),alive.end(),char(1))<<" states="<<R.size()<<endl;
  return R;
}

void graphOut(Set const& L,int m,int n){
    unordered_map<State,int,Hash> ids;
    for(auto w:L)ids.emplace(w,ids.size());
    for(auto w:L){
        cout<<ids.at(w);
        for(int p:{3,7})for(int i:dirs(p==3?w.u:p==7?w.w:w.l,p)){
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
int solve(){
    int m=3,n=5;Set L=start();assert(L.size()==3024);
    string pattern="13333";
    for(char c:pattern){
        if(c!='1'){
            int p=c-'0';if(L.size()*p*p>400000)return 2;
            L=raiseLevel(L,m,n,p);
            m*=p;
        }
        cerr<<"stage "<<m<<" "<<n<<" "<<L.size()<<endl;
        if(L.size()>400000)return 2;
        L=packed(move(L),m,n);
    }

    if(L.size()>50000)return 2;
    graphOut(L,m,n);return 0;
}



}
int main(int argc,char** argv){
    assert(argc==2);
    string mode=argv[1];assert(mode=="A"||mode=="B");
    return mode=="A"?Alpha::solve():Beta::solve();
}
