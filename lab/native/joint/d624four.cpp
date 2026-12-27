// d=6，余数 2、4 的四分子构造。C++17，使用有符号 128 位整数。
#include "cones.hpp"
int mode,q,p0;
bool inert(){return mode==114;}
bool split5(){return mode==17;}
int cnt(){return split5()?6:4;}
vector<int> widths(){return split5()?vector<int>{3,q,5}:vector<int>{p0,q};}
bool extra(){return mode==17||inert();}
int mark(int k,M B){
    if(k<0)return -1;for(int i=0;i<3;i++)if(B[i][k]%2)return i;abort();
}
vector<M> reflect(int p){
    vector<M> L;
    for(int i=0;i<3;i++)for(int j:{1,-1})for(int k:{1,-1}){
        V u={1,j,k};
        if(p==3){if(i)continue;}
        else if(p==7){if(i==2)continue;u={1,(2+i)*j,(3-i)*k};}
        else{if(k<0)continue;u[i]=0;u[(i+1)%3]=1;u[(i+2)%3]=2*j;}
        M B;
        for(int a=0;a<3;a++)for(int b=0;b<3;b++)B[a][b]=p*(a==b)-(p==7?1:2)*u[a]*u[b];
        L.push_back(B);
    }
    return L;
}
// 各组反射分别对应本原零范数直线。
vector<M> AFirst,AQ,H5=reflect(5);
vector<int> dirs(V u,int p){
    vector<int> out;int i=0;
    for(auto& B:(p==p0?AFirst:p==q?AQ:H5)){
        if(red(act(B,u),p)==V{})out.push_back(i);
        i++;
    }
    assert(out.size()==2);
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
        V u=red(scale(w.u,inert()?d:1),m),v=red(scale(w.v,t),n),l=inert()?red(w.w,3):red(scale(w.w,d),5);
        for(int i=0;i<3;i++){if(u[i]>m/2)u[i]-=m;if(v[i]>n/2)v[i]-=n;if(l[i]>(inert()?1:2))l[i]-=(inert()?3:5);}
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
        if(dot(u,u)%p0==p0-1&&dot(v,v)%q==q-1){
            if(!extra())L.insert(canon({u,v,pin},3,q).first);
            else if(inert()){
                for(int i=0;i<3;i++)for(int j:{1,-1})L.insert(canon({u,v,pin,scale(I[i],j)},p0,q).first);
            }else for(int k=1;k<125;k++){
                V w={k%5,k/5%5,k/25};
                if(dot(w,w)%5==1)L.insert(canon({u,v,pin,w},3,q).first);
            }
        }
    }
    return L;
}
pair<State,M> nextKey(State w,int m,int n,int p,int i);
Set raiseLevel(Set const& L,int m,int n,int p){
    Set out;
    for(auto& w:L)for(V v:(p==p0?lift(w.u,m,p0,p0-1):lift(w.v,n,q,q-1))){
        State z=w;if(p==p0)z.u=v;else z.v=v;
        int a=p==p0?m*p0:m,b=p==q?n*q:n;
        auto k=canon(z,a,b).first;
        bool ok=true;
        for(int i:dirs(p==p0?k.u:k.v,p))if(!L.count(nextKey(k,a,b,p,i).first)){ok=false;break;}
        if(ok)out.insert(k);assert(out.size()<175000);
    }
    return out;
}
pair<State,M> nextKey(State w,int m,int n,int p,int i){
    M B=(p==p0? AFirst:AQ)[i];
    w.pin=mark(w.pin,B);if(inert())w.w=red(scale(act(B,w.w),p),3);else if(extra())w.w=red(scale(act(B,w.w),inv(p,5)),5);
    V u=act(B,w.u),v=act(B,w.v);
    w.u=p==p0?divp(u,p0):scale(u,inv(q,m));
    w.v=p==q?divp(v,q):scale(v,inv(p0,n));
    auto [z,G]=canon(w,p==p0?m/p0:m,p==q?n/q:n);
    return {z,mul(G,B)};
}

// 两个模 3 单位根按目标余数定向，余下一根记 Z。
bool checkQ(Region& P,M const& B,V u,V v,int pin,int n,int last=-1){
    V a=red(u,3);
    int k=mark(pin,B),z=0;
    if(inert()){
        int i=0;while(!a[i])i++;
        V A=scale(B[i],a[i]==1?1:-1);
        M U={A,A,A};
        if(i!=k)for(int j=0;j<3;j++){
            U[1][j]+=B[k][j];U[2][j]-=B[k][j];
        }
        subtract(P,U);
    }else{
        while(a[z])z++;
        int x=(z+1)%3,y=(z+2)%3;if(k==y)swap(x,y);
        V X=scale(B[x],a[x]==1?1:-1), Y=scale(B[y],a[y]==1?1:-1),Z=B[z];
        auto add=[](V a,V b,int t){for(int i=0;i<3;i++)a[i]+=b[i]*t;return a;};
        auto L=add(X,Y,1);
        auto gt=[&](V a,V b,V c){subtract(P,{a,add(b,c,-1),add(b,c,1)});};
        bool unit=k!=z;
        if(mode==11||(mode==17&&!unit))subtract(P,{X,Y,Y});
        if(mode==22||(mode==28&&unit)||(mode==8&&!unit))subtract(P,{L,L,L});
        if(mode==8)for(int s:{1,-1}){
            gt(X,scale(Z,s),Y);gt(Y,scale(Z,s),X);
        }
        if(mode==14){
            gt(X,Y,Z);gt(Y,X,Z);
            if(unit)for(int s:{1,-1})gt(scale(X,-1),scale(Z,s),Y);
        }
        if(mode==2)for(int s:{1,-1}){
            gt(Y,scale(Z,s),X);
            if(!unit)gt(X,scale(Z,s),Y);
        }
    }
    if(P.empty())return false;
    if(n>1)for(int i:dirs(v,q))if(i!=last)
        if(!checkQ(P,mul(AQ[i],B),red(scale(act(AQ[i],u),q),3),
                  divp(act(AQ[i],v),q),pin,n/q,i))return false;
    return true;
}
bool checkFirst(Region& P,M const& B,V u,V v,int pin,int m,int n,V w={},int last=-1){
    if(!checkQ(P,B,inert()?w:red(u,3),v,pin,n))return false;
    if(m>(inert()?1:3))for(int i:dirs(u,p0))if(i!=last)
        if(!checkFirst(P,mul(AFirst[i],B),divp(act(AFirst[i],u),p0),
            red(scale(act(AFirst[i],v),inv(p0,n)),n),pin,m/p0,n,
            red(scale(act(AFirst[i],w),p0),3),i))return false;
    return true;
}
// 一步降一位，模素数的列空间只有一个自由数位。
vector<pair<State,M>> forward(State w,int m,int n,int p,int i){
    assert(p==p0||p==q||p==5);
    M B=(p==p0?AFirst:p==q?AQ:H5)[i];
    w.pin=mark(w.pin,B);if(inert())w.w=red(scale(act(B,w.w),p),3);else if(extra())w.w=p==5?divp(act(B,w.w),5):red(scale(act(B,w.w),inv(p,5)),5);
    V u=act(B,w.u),v=act(B,w.v);
    w.u=p==p0?divp(u,p0):scale(u,inv(p,m));
    w.v=p==q?divp(v,q):scale(v,inv(p,n));
    V line=B[0];for(auto x:B)if(red(x,p)!=V{})line=x;
    int h=(p==p0?m:p==q?n:5)/p;
    vector<pair<State,M>> outs;
    for(int a=0;a<p;a++){
        State S=w;
        for(int j=0;j<3;j++)(p==p0?S.u:p==q?S.v:S.w)[j]+=a*line[j]*h;
        auto [z,G]=canon(S,m,n);
        outs.push_back({z,mul(G,B)});
    }
    return outs;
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
// 双方边法向量均无严格分离才保留，只留同向相交。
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
  vector<State> S(L.begin(),L.end());L.clear();L.rehash(0);
  unordered_map<State,int,Hash> pos;
  pos.reserve(S.size()*2);
  for(int i=0;i<(int)S.size();i++)pos[S[i]]=i;
  cerr<<"start "<<S.size()<<endl;
  vector<Cells> C;vector<Fast> F;vector<Range> W(S.size());
  C.reserve(2*S.size());F.reserve(7*S.size());
  for(int begin=0;begin<(int)S.size();begin+=3000){
    int end=min(begin+3000,(int)S.size());
    vector<vector<Cell>> blocks(end-begin);
    for(int i=begin;i<end;i++){
        auto w=S[i];Region P=octants(true);
        if(checkFirst(P,I,w.u,w.v,w.pin,m,n,w.w)&&mode==17){
            for(auto& H:H5)if(red(act(H,w.w),5)==V{}){
                if(!checkFirst(P,H,red(scale(act(H,w.u),inv(5,m)),m),
                           red(scale(act(H,w.v),inv(5,n)),n),w.pin,m,n))break;
            }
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
                   assert(abs(A.poly[k][j])<(1LL<<30)&&abs(A.ns[k][j])<(1LL<<25));
                   a.x[j]=A.poly[k][j];a.n[j]=A.ns[k][j];
                }
                F.push_back(a);
            }
        }
    }
    assert(F.size()<8000000);
    if(!(begin%600000))cerr<<"cells "<<end<<" "<<C.size()<<" "<<F.size()<<endl;
  }
  cerr<<"cells "<<C.size()<<" points "<<F.size()<<endl;
  // 搭建相容多边形图。每个目标编号同时记录各个必有动作中的哪一个。
  vector<int> dst;vector<Range> E(C.size());
  dst.reserve(C.size()*11);
  for(int begin=0;begin<(int)S.size();begin+=3000){
    int end=min(begin+3000,(int)S.size());
    int a=W[begin].start,b=W[end-1].start+W[end-1].count;
    vector<VI> tmp(b-a);
    for(int k=begin;k<end;k++){
        State w=S[k];int d=0;
        for(int p:widths())for(int i:dirs(p==p0?w.u:p==q?w.v:w.w,p)){
            for(auto& [z,T]:forward(w,m,n,p,i)){
                auto t=pos.find(z);if(t==pos.end())continue;
                auto h=W[t->second];auto TT=tr(T);
                for(int x=W[k].start;x<W[k].start+W[k].count;x++)
                  for(int y=h.start;y<h.start+h.count;y++)
                    if(int mask=sat(F,C[x],C[y],T,1))
                      if(sat(F,C[y],C[x],TT,mask))tmp[x-a].push_back(cnt()*y+d);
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
        if(alive[r/cnt()])mask|=1<<(r%cnt());
      }
      if(mask!=((1<<cnt())-1)){alive[i]=0;change=true;}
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
        for(int p:widths())for(int i:dirs(p==p0?w.u:p==q?w.v:w.w,p)){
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
    if(extra())assert(q==7);
    p0=inert()?5:3; AFirst=reflect(p0); AQ=reflect(q);
    int m=p0,n=q; Set L=start(mode==11||mode==22?-1:0);
    string pattern=argv[3];
    for(char c:pattern){
        if(c!='1'){
            int p=c-'0';assert(p==p0||p==q);
            L=raiseLevel(L,m,n,p);
            (p==p0?m:n)*=p;
        }
        cerr<<"stage "<<m<<" "<<n<<" "<<L.size()<<endl;
        assert(L.size()<175000);
        L=packed(move(L),m,n);
    }
    assert(!L.empty()&&L.size()<10000);
    graphOut(L,m,n);
}
