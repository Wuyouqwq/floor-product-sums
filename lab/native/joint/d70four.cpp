// 分母 7，余数 0，四项。模 3、5、7、11 联合筛选。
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
int ram=0,mode=0,g=7;
bool full11=false,aux=false,proj=false,no5=false;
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
vector<V> lines(){
    vector<V> L;
    for(int i=0;i<3;i++)for(int j:{1,-1})for(int k:{1,-1}){
        V q={1,j,k};q[i]*=3;L.push_back(q);
    }
    return L;
}
int code11(V q){q=red(q,11);return int(q[0]*121+q[1]*11+q[2]);}
V normalize11(V q){
    
    static const auto table=[](){
        array<V,1331> A{};
        for(auto a:lines())for(int k=1;k<11;k++){
            int j=code11(scale(a,k));
            assert(A[j]==V{});A[j]=a;
        }
        return A;
    }();
    auto a=table[code11(q)];assert(dot(a,a)==11);return a;
}
// 取带号置换和各辅助标签整体符号下的代表，保留实际坐标所用的矩阵。

pair<State,M> canon(State w,int m,int n,int g){
    pair<State,M> out;
    for(int unit=1;unit<=(proj?3:1);unit++)for(int t:{1,-1})for(int b11:{1,-1})for(int l11:{1,-1}){
        if(b11<0&&no5)continue;
        if(l11<0&&!full11&&!aux)continue;
        V u=red(scale(w.u,t),m),v=red(scale(w.v,unit),g),r=red(scale(w.w,b11),n),l=red(scale(w.l,l11),11);
        for(int i=0;i<3;i++){if(u[i]>m/2)u[i]-=m;if(v[i]>g/2)v[i]-=g;if(r[i]>n/2)r[i]-=n;if(l[i]>5)l[i]-=11;}
        array<array<int,7>,3> K;
        for(int i=0;i<3;i++){
            int s=(v[i]<0||(v[i]==0&&(u[i]<0||(u[i]==0&&(r[i]<0||(r[i]==0&&l[i]<0))))))?-1:1;
            K[i]={int(v[i]*s),int(u[i]*s),int(r[i]*s),int(l[i]*s),int(w.pin==i),i,s};
        }
        sort(K.begin(),K.end());
        State z;M G;
        for(int i=0;i<3;i++){auto [a,b,r11,rq,c,j,s]=K[i];z.l[i]=rq;z.w[i]=r11;z.v[i]=a;z.u[i]=b;if(c)z.pin=i;G[i]=scale(I[j],s);}
        if((unit==1&&t==1&&b11==1&&l11==1)||z<out.first)out={z,G};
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
    if(full11){
        for(int k=0;k<1331;k++){V l={k%11,k/11%11,k/121};if(dot(l,l)%11==10)extra.push_back(l);}
    }else if(aux)extra=lines();else extra.push_back(V{});
    for(int a=0;a<27;a++)for(int b=0;b<(no5?1:125);b++){
        V u={a%3,a/3%3,a/9},v={b%5,b/5%5,b/25};
        if(u==V{}||dot(u,u)%3!=(ram==3?0:2)||(!no5&&dot(v,v)%5!=4))continue;
        for(int k=0;k<343;k++){
            V w={k%7,k/7%7,k/49};
            if(proj&&w[0]!=1)continue;
            if(dot(w,w)%7!=(proj?0:aux?1:6))continue;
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
    w.pin=newpin(B,w.pin);if(aux)w.l=normalize11(act(B,w.l));else if(full11)w.l=p==11?divp(act(B,w.l),11):red(scale(act(B,w.l),inv(p,11)),11);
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

void both(Region& P,M T){
    subtract(P,T);for(auto& row:T)row=scale(row,-1);subtract(P,T);
}
bool check7(Region& P,M const& B,State z,int h,int last=-1){
    V a=red(z.v,7);M T;
    int t=0,ids[3]={};
    int r=mode==333?3:aux?2:1;
    for(int k=0;k<3;k++){
        if(a[k]==r||a[k]==7-r)ids[t++]=k;
        T[k]=scale(B[k],a[k]<=3?1:-1);
    }
    if(proj){
        for(int k=0;k<3;k++){
            assert(a[k]);T[k]=scale(B[k],a[k]==1||a[k]==2||a[k]==4?1:-1);
        }
        both(P,T);
    }else if(aux&&t==2){
        int i=ids[0],j=ids[1];both(P,M{T[i],scale(T[j],-1),T[i]});
    }else if(mode==115&&t==2){
        int i=3-ids[0]-ids[1];T[i]=scale(T[i],-1);both(P,T);
    }else if((mode==112&&t==2)||(mode==333&&t==3)){
        for(int j=0;j<t;j++)for(int l=0;l<t;l++)if(j!=l&&ids[l]!=z.pin){
            int i=ids[j],c=ids[l],k=3-i-c;
            M X;
            for(int d=0;d<3;d++){
                X[0][d]=T[i][d]+T[k][d];X[1][d]=T[i][d]-T[k][d];
            }
            X[2]=scale(T[c],-1);both(P,X);
            if(P.empty())return false;
        }
    }
    if(P.empty())return false;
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
    if(m>1)for(int i:dirs(z.u,3))if(i!=last)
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
// 双方边法向量均无严格分离才保留，容许整体反向。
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
  C.reserve(2100000);F.reserve(8500000);
  for(int begin=0;begin<(int)S.size();begin+=12000){
    int end=min(begin+12000,(int)S.size());
    vector<vector<Cell>> blocks(end-begin);
    for(int i=begin;i<end;i++){
        auto w=S[i];Region P=octants();
        if(check3(P,I,w,m,n)&&full11)for(int j:dirs(w.l,11)){
            if(!check3(P,A11[j],step(w,11,j,m,n,g),m,n))break;
        }
        if(aux&&!P.empty()){
            M H;for(int k=0;k<3;k++)for(int j=0;j<3;j++)H[k][j]=11*(k==j)-2*w.l[k]*w.l[j];
            w.u=red(scale(act(H,w.u),inv(11,m)),m);
            w.v=red(scale(act(H,w.v),inv(11,g)),g);
            w.w=red(scale(act(H,w.w),inv(11,n)),n);
            check3(P,H,w,m,n);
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
    if(F.size()>8200000||C.size()>2000000)exit(3);
    if(!(begin%600000))cerr<<"cells "<<end<<" "<<C.size()<<" "<<F.size()<<endl;
  }
  cerr<<"cells "<<C.size()<<" points "<<F.size()<<endl;
  // 搭建相容多边形图。每个目标编号同时记录必有动作中的哪一个。
  int degree=2*primes.size();vector<int> dst;vector<Range> E(C.size());
  dst.reserve(45500000);
  for(int begin=0;begin<(int)S.size();begin+=12000){
    int end=min(begin+12000,(int)S.size());
    int a=W[begin].start,b=W[end-1].start+W[end-1].count;
    vector<VI> tmp(b-a);
    for(int k=begin;k<end;k++){
        State w=S[k];int d=0;
        for(int p:primes)for(int i:dirs(p==3?w.u:p==5?w.w:p==7?w.v:w.l,p)){
            for(auto& [z,T]:forward(w,m,n,p,i)){
                auto t=pos.find(z);if(t==pos.end())continue;
                auto h=W[t->second];auto TT=tr(T);
                for(int x=W[k].start;x<W[k].start+W[k].count;x++)
                  for(int y=h.start;y<h.start+h.count;y++)
                    if(int mask=sat(F,C[x],C[y],T,3))
                      if(sat(F,C[y],C[x],TT,mask))tmp[x-a].push_back(degree*y+d);
            }
            d++;
        }
    }
    for(int i=a;i<b;i++){
        E[i]={int(dst.size()),int(tmp[i-a].size())};
        dst.insert(dst.end(),tmp[i-a].begin(),tmp[i-a].end());
        if(dst.size()>45000000)exit(3);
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
        if(alive[r/degree])mask|=1<<(r%degree);
      }
      if(mask!=(1<<degree)-1){alive[i]=0;change=true;}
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
        for(int p:primes)for(int i:dirs(p==3?w.u:p==5?w.w:p==7?w.v:w.l,p)){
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
    mode=stoi(argv[1]);string type=argv[2];
    aux=type=="B";proj=type=="Z";no5=type=="E11";
    if(type=="R"){ram=3;primes={5,7,11};full11=true;}
    else if(no5){primes={3,11,7};full11=true;}
    else if(aux||proj)primes={3,5};
    else{assert(type=="S");primes={3,5,7};}
    int m=3,n=no5?1:5;Set L=start(mode==112||mode==333?0:-1);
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

    if(L.size()>30000)return 2;
    graphOut(L,m,n);
}
