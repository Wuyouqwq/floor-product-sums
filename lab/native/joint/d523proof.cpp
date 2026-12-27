// d=5，三个素数的联合筛选。C++17，使用有符号 128 位整数。
#include "cones.hpp"

int mode,P0,Q0;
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
int prop(int pin,M const& B){
    if(pin<0)return -1;
    int i=0;while(i<3&&B[i][pin%3]%2==0)i++;
    if(i>=3)abort();
    return i;
}
vector<int> dirs(V u,int p){
    vector<int> out;int i=0;
    for(auto& B:(p==Q0?Afirst:p==5?A5:Alast)){
        if(red(act(B,u),p)==V{})out.push_back(i);
        i++;
    }
    assert(out.size()==2);
    return out;
}
struct State{
    V u,v;int pin=-1;V w{};
    bool operator==(State const& a)const{return u==a.u&&v==a.v&&pin==a.pin&&w==a.w;}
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
// 取带号置换和两个整体符号下的代表，保留实际坐标所用的矩阵。
pair<State,M> canon(State w,int m,int n){
    pair<State,M> out;
    for(int t:{1,-1})for(int b11:{1,-1}){
        V u=red(scale(w.u,t),m),v=red(w.v,n),r=red(scale(w.w,b11),P0);
        for(int i=0;i<3;i++){if(u[i]>m/2)u[i]-=m;if(v[i]>n/2)v[i]-=n;if(r[i]>P0/2)r[i]-=P0;}
        array<array<int,6>,3> K;
        for(int i=0;i<3;i++){
            int s=(v[i]<0||(v[i]==0&&(u[i]<0||(u[i]==0&&r[i]<0))))?-1:1;
            K[i]={int(v[i]*s),int(u[i]*s),int(r[i]*s),int(w.pin%3==i),i,s};
        }
        sort(K.begin(),K.end());
        State z;M G;
        for(int i=0;i<3;i++){auto [a,b,r11,c,j,s]=K[i];z.w[i]=r11;z.v[i]=a;z.u[i]=b;if(c)z.pin=i;G[i]=scale(I[j],s);}
        z.pin=prop(w.pin,G);
        if((t==1&&b11==1)||z<out.first)out={z,G};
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
    for(int a=0;a<Q0*Q0*Q0;a++)for(int b=0;b<125;b++){
        V u={a%Q0,a/Q0%Q0,a/(Q0*Q0)},v={b%5,b/5%5,b/25};
        if(dot(u,u)%Q0==Q0-1&&dot(v,v)%5==1)for(int k=0;k<P0*P0*P0;k++){
        V w={k%P0,k/P0%P0,k/(P0*P0)};
        if(dot(w,w)%P0==P0-1){L.insert(canon({u,v,pin,w},Q0,5).first);}}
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
        if(ok)out.insert(k);if(out.size()>1950000)return out;
    }
    return out;
}
pair<State,M> nextKey(State w,int m,int n,int p,int i){
    M B=(p==Q0?Afirst:p==5?A5:Alast)[i];
    w.pin=prop(w.pin,B);
    V u=act(B,w.u),v=act(B,w.v);
    w.u=p==Q0?divp(u,Q0):scale(u,inv(p,m));
    w.v=p==5?divp(v,5):scale(v,inv(p,n));
    w.w=scale(act(B,w.w),inv(p,P0));
    auto [z,G]=canon(w,p==Q0?m/Q0:m,p==5?n/5:n);
    return {z,mul(G,B)};
}

// 在分母 5 的两侧尽量延伸，留一位用于判定目标余数。
bool check5(Region& P,M const& B,V v,int pin,int n,int last=-1){
    V a=red(v,5);
    if(a[0]&&a[1]&&a[2]){
        M T;
        int i=0,q=-1,sig=prop(pin,B);
        for(int k=0;k<3;k++){
            V t=B[k];
            if(a[k]>=3)t=scale(t,-1);
            int idx=(a[k]==1||a[k]==4)?i++:2;
            T[idx]=t;
            if(k==sig)q=idx;
        }
        assert(i==2);
        if(mode==124){
            T[0]=scale(T[0],-1);subtract(P,T);
            T[0]=scale(T[0],-1);T[1]=scale(T[1],-1);subtract(P,T);
        }
        if(mode==112)subtract(P,T);
        auto forbid=[&](int u,int w,int sign){
            // A>Z、A>−Z、C>0。A,C 均以所需剩余类定向。
            int z=3-u-w;
            if(w==q)return;
            M X;
            for(int k=0;k<3;k++){
                X[0][k]=sign*T[u][k]+T[z][k];
                X[1][k]=sign*T[u][k]-T[z][k];
                X[2][k]=sign*T[w][k];
            }
            subtract(P,X);
        };

        if((mode==28||mode==52)&&q!=2){
            for(int k=0;k<3;k++)T[0][k]=(mode==28?-1:1)*(T[0][k]+T[1][k]);
            T[1]=T[0];subtract(P,T);
        }
        if(mode==68)for(int k=0;k<2;k++)forbid(2,k,1);
        
        if(mode==131&&q!=2){
            int h=1-q;
            M A;
            for(int k=0;k<3;k++){
                A[0][k]=T[h][k]+T[3-h-q][k];
                A[1][k]=T[h][k]-T[3-h-q][k];
                A[2][k]=T[q][k];
            }
            subtract(P,A);
        }
        if(P.empty())return false;
    }
    if(n>5)for(int i:dirs(v,5))if(i!=last)
        if(!check5(P,mul(A5[i],B),divp(act(A5[i],v),5),pin,n/5,i))return false;
    return true;
}
// 以每个首素数的路径终点为中心，检查两侧的分母 5 路径。
bool checkFirst(Region& P,M const& B,V u,V v,int pin,int m,int n,int last=-1){
    if(!check5(P,B,v,pin,n))return false;
    if(m>1)for(int i:dirs(u,Q0))if(i!=last)
        if(!checkFirst(P,mul(Afirst[i],B),divp(act(Afirst[i],u),Q0),
            red(scale(act(Afirst[i],v),inv(Q0,n)),n),pin,m/Q0,n,i))return false;
    return true;
}
// 一步降一位，模素数的列空间只有一个自由数位。
vector<pair<State,M>> forward(State w,int m,int n,int p,int i){
    M B=(p==Q0?Afirst:p==5?A5:Alast)[i];
    w.pin=prop(w.pin,B);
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
// 双方边法向量均无严格分离才保留，只取同向交集。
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
  for(int begin=0;begin<(int)S.size();begin+=12000){
    int end=min(begin+12000,(int)S.size());
    vector<vector<Cell>> blocks(end-begin);
    #pragma omp parallel for schedule(dynamic,200) num_threads(4)
    for(int i=begin;i<end;i++){
        auto w=S[i];Region P=octants(true);
        if(checkFirst(P,I,w.u,w.v,w.pin,m,n))for(int j:dirs(w.w,P0)){
            M T=Alast[j];
            if(!checkFirst(P,T,red(scale(act(T,w.u),inv(P0,m)),m),red(scale(act(T,w.v),inv(P0,n)),n),w.pin,m,n))break;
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
    if(!(begin%600000))cerr<<"cells "<<end<<" "<<C.size()<<" "<<F.size()<<endl;
  }
  cerr<<"cells "<<C.size()<<" points "<<F.size()<<endl;
  // 搭建相容多边形图。每个目标编号同时记录六个必有动作中的哪一个。
  vector<int> dst;vector<Range> E(C.size());
  dst.reserve(C.size()*P0);
  for(int begin=0;begin<(int)S.size();begin+=12000){
    int end=min(begin+12000,(int)S.size());
    int a=W[begin].start,b=W[end-1].start+W[end-1].count;
    vector<VI> tmp(b-a);
    #pragma omp parallel for schedule(dynamic,200) num_threads(4)
    for(int k=begin;k<end;k++){
        State w=S[k];int d=0;
        for(int p:{Q0,5,P0})for(int i:dirs(p==Q0?w.u:p==5?w.v:w.w,p)){
            for(auto& [z,T]:forward(w,m,n,p,i)){
                auto t=pos.find(z);if(t==pos.end())continue;
                auto h=W[t->second];auto TT=tr(T);
                for(int x=W[k].start;x<W[k].start+W[k].count;x++)
                  for(int y=h.start;y<h.start+h.count;y++)
                    if(int mask=sat(F,C[x],C[y],T,1))
                      if(sat(F,C[y],C[x],TT,mask))tmp[x-a].push_back(6*y+d);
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
        if(alive[r/6])mask|=1<<(r%6);
      }
      if(mask!=63){alive[i]=0;change=true;}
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
        for(int p:{Q0,5,P0})for(int i:dirs(p==Q0?w.u:p==5?w.v:w.w,p)){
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
    assert(argc==5);
    mode=stoi(argv[1]);
    Q0=stoi(argv[3]);P0=stoi(argv[4]);
    assert((Q0==3&&(P0==7||P0==11))||(Q0==7&&P0==11));
    Afirst=reflect(Q0);Alast=reflect(P0);
    int m=Q0,n=5;Set L=start(mode==112||mode==124?-1:0);
    string pattern=argv[2];
    for(char c:pattern){
        if(c!='1'){
            int p=c-'0';
            L=raiseLevel(L,m,n,p);
            (p==Q0?m:n)*=p;
        }
        cerr<<"stage "<<m<<" "<<n<<" "<<L.size()<<endl;
        if(L.size()>1950000)return 2;
        L=packed(move(L),m,n);
    }

    graphOut(L,m,n);
}
