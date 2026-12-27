// 分母 7，余数 2 和 5，四项。模 3、5、7、11 联合筛选。
#include "cones.hpp"
vector<M> reflect(int p){
    vector<M> L;
    for(int i=0;i<3;i++)for(int j:{1,-1})for(int k:{1,-1}){
        V u={1,j,k};
        if(p==3){if(i)continue;}
        else if(p==11){u[i]*=3;}
        else if(p==7){if(i==2)continue;u={1,(2+i)*j,(3-i)*k};}
        else{if(k<0)continue;u[i]=0;u[(i+1)%3]=1;u[(i+2)%3]=2*j;}
        M B;
        for(int a=0;a<3;a++)for(int b=0;b<3;b++)B[a][b]=p*(a==b)-(p==7?1:2)*u[a]*u[b];
        L.push_back(B);
    }
    return L;
}
// 4、6、8、12 个反射分别对应本原零范数直线。
const vector<M> A3=reflect(3),A5=reflect(5),A7=reflect(7),A11=reflect(11);
int ram=0,mode=0,g=7,b7=0; bool no3=false;
bool no5=false;
vector<int> primes;
vector<int> dirs(V u,int p){
    vector<int> out;int i=0;
    for(auto& B:(p==3?A3:p==5?A5:p==7?A7:A11)){
        if(red(act(B,u),p)==V{})out.push_back(i);
        i++;
    }
    assert(out.size()==(p==ram?1:2));
    return out;
}
struct State{
    V u,v;int pin=-1;V w{},l{};
    bool operator==(State const& a)const{return u==a.u&&v==a.v&&pin==a.pin&&w==a.w&&l==a.l;}
    bool operator<(State const& a)const{return tie(v,u,w,l,pin)<tie(a.v,a.u,a.w,a.l,a.pin);}
};
struct Hash{
    size_t operator()(State const& w)const{
        uint64_t a=w.pin+4;
        for(auto v:{w.u,w.v,w.w,w.l})for(auto x:v)a=a*100003+x;
        return a^(a>>33);
    }
};
using Set=unordered_set<State,Hash>;
// 取带号置换和各辅助标签整体符号下的代表，保留实际坐标所用的矩阵。

pair<State,M> canon(State w,int m,int n,int g){
    pair<State,M> out;
    for(int t:{1,-1})for(int b11:{1,-1})for(int l11:{1,-1}){
        if(b11<0&&no5)continue;
        V u=red(scale(w.u,t),m),v=red(w.v,g),r=red(scale(w.w,b11),n),l=red(scale(w.l,l11),11);
        for(int i=0;i<3;i++){if(u[i]>m/2)u[i]-=m;if(v[i]>g/2)v[i]-=g;if(r[i]>n/2)r[i]-=n;if(l[i]>5)l[i]-=11;}
        array<array<int,7>,3> K;
        for(int i=0;i<3;i++){
            int s=(v[i]<0||(v[i]==0&&(u[i]<0||(u[i]==0&&(r[i]<0||(r[i]==0&&l[i]<0))))))?-1:1;
            K[i]={int(v[i]*s),int(u[i]*s),int(r[i]*s),int(l[i]*s),int(w.pin==i),i,s};
        }
        sort(K.begin(),K.end());
        State z;M G;
        for(int i=0;i<3;i++){auto [a,b,r11,rq,c,j,s]=K[i];z.l[i]=rq;z.w[i]=r11;z.v[i]=a;z.u[i]=b;if(c)z.pin=i;G[i]=scale(I[j],s);}
        if((t==1&&b11==1&&l11==1)||z<out.first)out={z,G};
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
    Set L;vector<V> extra;
    for(int k=0;k<1331;k++){V l={k%11,k/11%11,k/121};if(dot(l,l)%11==10)extra.push_back(l);}
    for(int a=0;a<27;a++)for(int b=0;b<(no5?1:125);b++){
        V u={a%3,a/3%3,a/9},v={b%5,b/5%5,b/25};
        if((no3?u!=V{}:u==V{}||dot(u,u)%3!=(ram==3?0:2))||(!no5&&dot(v,v)%5!=4))continue;
        for(int k=0;k<343;k++){
            V w={k%7,k/7%7,k/49};
            if(dot(w,w)%7!=(b7?0:6)||w==V{})continue;
            for(auto l:extra)L.insert(canon({u,w,pin,v,l},3,no5?1:5,7).first);
        }
    }
    return L;
}
int newpin(M const& B,int i){
    if(i<0)return -1;
    for(int j=0;j<3;j++)if(B[j][i]%2)return j;
    abort();
}
State step(State w,int p,int i,int m,int n,int g){
    M B=(p==3?A3:p==5?A5:p==7?A7:A11)[i];
    V u=act(B,w.u),v=act(B,w.v),r=act(B,w.w);
    w.pin=newpin(B,w.pin);w.l=p==11?divp(act(B,w.l),11):red(scale(act(B,w.l),inv(p,11)),11);
    w.u=p==3?divp(u,3):red(scale(u,inv(p,m)),m);
    w.w=p==5?divp(r,5):red(scale(r,inv(p,n)),n);
    w.v=p==7?divp(v,7):red(scale(v,inv(p,g)),g);
    return w;
}
Set raiseLevel(Set const& L,int m,int n,int p){
    Set out;
    assert(p!=ram);
    int a=p==3?m*3:m,b=p==5?n*5:n,c=p==7?g*7:g;
    for(auto& w:L)for(V v:(p==3?lift(w.u,m,3,2):p==5?lift(w.w,n,5,4):lift(w.v,g,7,6))){
        State z=w;(p==3?z.u:p==5?z.w:z.v)=v;
        auto k=canon(z,a,b,c).first;
        bool ok=true;
        for(int i:dirs(p==3?k.u:p==5?k.w:k.v,p))
            if(!L.count(canon(step(k,p,i,a,b,c),m,n,g).first)){ok=false;break;}
        if(ok)out.insert(k);
    }
    return out;
}

vector<M> masks[4][343];
int idx(V v){v=red(v,7);return int(v[0]+7*v[1]+49*v[2]);}
void build_masks(){
    int e=mode!=59?2:1;
    for(int pin=-1;pin<3;pin++)if((pin<0)==(e==1))for(int code=0;code<343;code++){
        V v={code%7,code/7%7,code/49};
        if(dot(v,v)%7!=(b7?0:6)||v==V{})continue;
        int f=1;if(!b7){while(f<7&&(f*f*mode/e%7+7)%7!=6)f++;assert(f<7);}
        v=red(scale(v,inv(f,7)),7);
        for(int c=0;c<3;c++){
            if(c==pin||(e==1&&c!=2))continue;
            int a=(c+1)%3,b=(c+2)%3;
            M U=I;
            if(e==2)for(int i=0;i<3;i++){U[0][i]=I[a][i]+I[b][i];U[1][i]=I[a][i]-I[b][i];U[2][i]=I[c][i];}
            for(int bits=0;bits<8;bits++){
                M T=U;for(int i=0;i<3;i++)if(bits&(1<<i))T[i]=scale(T[i],-1);
                V r=red(scale(act(T,v),4),7);
                if((r[0]+r[1]+e*r[2])%7!=2)continue;
                int loss=49*(2+e)-40-8*(r[0]*r[1]%7+e*(r[0]*r[2]%7+r[1]*r[2]%7)+(e-1)*(r[2]*r[2]%7));
                if(loss!=mode)continue;
                int k=0;while(!r[k])k++;
                for(int i=0;i<3;i++)if(!r[i])T[i]=T[k];
                auto& Ms=masks[pin+1][code];if(find(Ms.begin(),Ms.end(),T)==Ms.end())Ms.push_back(T);
            }
        }
    }
}
bool check7(Region& P,M const& B,State z,int h,int last=-1){
    for(auto& T:masks[z.pin+1][idx(z.v)]){
        subtract(P,mul(T,B));if(P.empty())return false;
    }
    if(h>7)for(int i:dirs(z.v,7))if(i!=last){
        auto y=z;y.pin=newpin(A7[i],z.pin);y.v=divp(act(A7[i],z.v),7);
        if(!check7(P,mul(A7[i],B),y,h/7,i))return false;
    }
    return true;
}
bool check5(Region& P,M const& B,State z,int n,int last=-1){
    if(!check7(P,B,z,g))return false;
    if(n>1)for(int i:dirs(z.w,5))if(i!=last)
        if(!check5(P,mul(A5[i],B),step(z,5,i,1,n,g),n/5,i))return false;
    return true;
}
bool check3(Region& P,M const& B,State z,int m,int n,int last=-1){
    if(!check5(P,B,z,n))return false;
    if(m>1&&!no3)for(int i:dirs(z.u,3))if(i!=last)
        if(!check3(P,mul(A3[i],B),step(z,3,i,m,n,g),m/3,n,i))return false;
    return true;
}
vector<pair<State,M>> forward(State w,int m,int n,int p,int i){
    M B=(p==3?A3:p==5?A5:p==7?A7:A11)[i];
    w=step(w,p,i,m,n,g);
    V line=B[0];for(auto x:B)if(red(x,p)!=V{})line=x;
    int h=(p==3?m:p==5?n:p==7?g:11)/p;
    vector<pair<State,M>> outs;
    for(int a=0;a<p;a++){
        State S=w;
        for(int j=0;j<3;j++)(p==3?S.u:p==5?S.w:p==7?S.v:S.l)[j]+=a*line[j]*h;
        auto [z,G]=canon(S,m,n,g);outs.push_back({z,mul(G,B)});
    }
    return outs;
}
struct Fast{int x[3],n[3];};
struct Cells{int start,count;};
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
// 双方每个内侧法向量都须在另一方某个顶点上为正。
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
State ramstep(State w,M& T,int m,int n){
    int i=dirs(w.v,7)[0];T=A7[i];
    auto y=step(w,7,i,m,n,g);
    V r=w.v;
    int j=0;while(r[j]==0)j++;
    Z k=(b7-dot(r,r)/7)*inv((2*r[j]%7+7)%7,7)%7;
    r[j]+=7*k;
    y.v=red(divp(act(T,r),7),7);
    assert(y.v!=V{}&&dot(y.v,y.v)%7==0);
    return y;
}
bool cover(Region& P,const M& T,State w,int m,int n){
    if(!check3(P,T,w,m,n))return false;
    for(int j:dirs(w.l,11)){
        if(!check3(P,mul(A11[j],T),step(w,11,j,m,n,g),m,n))return false;
    }
    return true;
}

Set packed(Set L,int m,int n){
  vector<State> S(L.begin(),L.end());L.clear();L.rehash(0);
  unordered_map<State,int,Hash> pos;
  pos.reserve(S.size()*2);
  for(int i=0;i<(int)S.size();i++)pos[S[i]]=i;
  cerr<<"start "<<S.size()<<endl;
  vector<Cells> C;vector<Fast> F;vector<Cells> W(S.size());
  C.reserve(3550000);F.reserve(13800000);
  for(int begin=0;begin<(int)S.size();begin+=12000){
    int end=min(begin+12000,(int)S.size());
    vector<vector<Cell>> blocks(end-begin);
    for(int i=begin;i<end;i++){
        auto w=S[i];Region P=octants(true);
        if(cover(P,I,w,m,n)&&b7){M T;auto y=ramstep(w,T,m,n);cover(P,T,y,m,n);}
        for(auto& p:P)blocks[i-begin].emplace_back(p);
    }
    for(int i=begin;i<end;i++){
        if(F.size()>13500000||C.size()>3450000)exit(3);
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
    if(F.size()>13500000||C.size()>3450000)exit(3);
    if(!(begin%600000))cerr<<"cells "<<end<<" "<<C.size()<<" "<<F.size()<<endl;
  }
  cerr<<"cells "<<C.size()<<" points "<<F.size()<<endl;

  // 逐个方向缓存一个仍存活的后继，避免把全部角块边保存在内存中。
  struct Move{int target,mat;};
  struct List{int a[9];};
  vector<List> starts(S.size());vector<Move> A;vector<M> mats,trans;
  map<M,int> table;
  const int degree=2*primes.size();
  A.reserve(S.size()*60);
  for(int k=0;k<int(S.size());k++){
      State w=S[k];int d=0;
      for(int p:primes)for(int i:dirs(p==3?w.u:p==5?w.w:p==7?w.v:w.l,p)){
          starts[k].a[d++]=A.size();
          for(auto& [z,T]:forward(w,m,n,p,i)){
              auto t=pos.find(z);if(t==pos.end()||!W[t->second].count)continue;
              auto a=table.emplace(T,mats.size());
              if(a.second){mats.push_back(T);trans.push_back(tr(T));}
              A.push_back({t->second,a.first->second});
          }
      }
      assert(d==degree);starts[k].a[d]=A.size();
  }
  pos.clear();pos.rehash(0);
  vector<char> alive(C.size(),1);
  vector<int> hint(C.size()*degree,-1);
  vector<int> live;
  for(int i=0;i<(int)S.size();i++)if(W[i].count)live.push_back(i);
  for(;;){
      int del=0,up=0;
      for(int k:live){
          auto z=W[k];auto edge=starts[k].a;
          bool keep=false;
          for(int i=z.start;i<z.start+z.count;i++){
              if(!alive[i])continue;
              for(int d=0;d<degree;d++){
                  int& h=hint[i*degree+d];
                  if(h!=-1&&alive[h])continue;
                  h=-1;
                  for(int x=edge[d];x<edge[d+1];x++){
                      auto m=A[x];auto w=W[m.target];
                      for(int j=w.start;j<w.start+w.count;j++){
                          if(!alive[j])continue;
                          if(sat(F,C[i],C[j],mats[m.mat],1)&&sat(F,C[j],C[i],trans[m.mat],1)){h=j;break;}
                      }
                      if(h>=0)break;
                  }
                  if(h<0){alive[i]=0;del++;break;}
              }
              if(alive[i])keep=true;
          }
          if(keep)live[up++]=k;
      }
      live.resize(up);
      if(!del)break;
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
        for(int p:primes)for(int i:dirs(p==3?w.u:p==5?w.w:p==7?w.v:w.l,p)){
            cout<<" |";
            for(auto& [z,M]:forward(w,m,n,p,i))if(L.count(z)){
                cout<<" "<<ids.at(z);
                for(auto v:M)for(auto x:v)cout<<" "<<x;
            }
        }
        cout<<'\n';
    }
}

// 从初始状态开始，不从任何旧文件读取数据。
int main(int argc,char** argv){
    assert(argc==4);
    mode=stoi(argv[1]);string type=argv[2];
    assert(mode==108||mode==59||mode==76||mode==-36||mode==-60||abs(mode)==84);
    no5=type=="E11";
    if(type=="R"||type=="F"){no3=type=="F";ram=3;primes={5,7,11};}
    else if(type[0]=='P'){b7=type[1]-'0';assert(abs(mode)==84&&b7>=1&&b7<7);primes={3,5,11};ram=7;}
    else if(type=="Q"){primes={3,5,7,11};}
    else if(no5){primes={3,11,7};}
    else abort();
    build_masks();int m=3,n=no5?1:5;Set L=start(mode!=59?0:-1);
    string pattern=argv[3];
    for(char c:pattern){
        if(c!='1'){
            int p=c-'0';if(L.size()*p*p>730000)return 2;
            L=raiseLevel(L,m,n,p);
            (p==3?m:p==5?n:g)*=p;
        }
        cerr<<"stage "<<m<<" "<<n<<" "<<g<<" "<<L.size()<<endl;
        if(L.size()>700000)return 2;
        L=packed(move(L),m,n);
    }

    if(L.size()>17000)return 2;
    graphOut(L,m,n);
}
