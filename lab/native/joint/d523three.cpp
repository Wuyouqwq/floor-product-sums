// 分母 5 余 2、3 的三项构造。C++17，单线程。
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <utility>
#include <string>
#include <unordered_map>
#include <unordered_set>
using namespace std;
using Z=long long;
using V=array<Z,3>;
using M=array<V,3>;
M I={V{1,0,0},V{0,1,0},V{0,0,1}};
Z dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V scale(V a,Z b){for(auto& x:a)x*=b;return a;}
V red(V v,int m){for(auto& x:v)x=(x%m+m)%m;return v;}
V act(M const& B,V v){return {dot(B[0],v),dot(B[1],v),dot(B[2],v)};}
M tr(M A){for(int i=0;i<3;i++)for(int j=0;j<i;j++)swap(A[i][j],A[j][i]);return A;}
M mul(M A,M B){B=tr(B);for(auto& v:A)v=act(B,v);return A;}
int inv(int p,int m){for(int i=0;i<=p;i++)if((i*m+1)%p==0)return (i*m+1)/p;abort();}
V divp(V v,int p){for(auto& x:v){assert(x%p==0);x/=p;}return v;}


// 每个顶点记录指向内部的入边法向。新交点直接用两个法向的叉积，取落在原卦限内的方向。
struct Node{V v,r;};
using Poly=vector<Node>;
using Region=vector<Poly>;
inline V cross(V a,V b){
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
inline void divide(Poly const& P,V a,Poly& pos,Poly& neg){
    pos.reserve(P.size()+1);neg.reserve(P.size()+1);
    V x=P.back().v;Z u=dot(a,x);V na=scale(a,-1);
    for(auto const& t:P){
        V y=t.v;Z v=dot(a,y);
        if((u<0&&v>0)||(u>0&&v<0)){
            V z=cross(a,t.r);
            Z c=dot(z,x)+dot(z,y);assert(c);
            if(c<0)z=scale(z,-1);
            pos.push_back({z,u<0?a:t.r});neg.push_back({z,u>0?na:t.r});
        }
        if(v>=0)pos.push_back({y,u<0&&!v?a:t.r});
        if(v<=0)neg.push_back({y,u>0&&!v?na:t.r});
        x=y;u=v;
    }
    assert(pos.size()>=3&&neg.size()>=3);
}
void subtract(Region& area,M const& B){
    int n=area.size(),t=0;
    int last=(B[2]==B[0]?B[1]==B[0]?1:2:3);
    for(int k=0;k<n;k++){
        Poly const* P=&area[k];
        bool keep=false;Poly pos[3],neg[3];
        for(int i=0;i<last;i++){
            int flags=0;
            for(auto const& w:*P){Z d=dot(w.v,B[i]);flags|=d>0?1:d<0?2:0;if(flags==3)break;}
            if(!(flags&1)){keep=true;break;}
            if(flags==3){divide(*P,B[i],pos[i],neg[i]);P=&pos[i];}
        }
        if(keep){if(k!=t)area[t]=move(area[k]);t++;}
        else{
            for(int i=0;i<last;i++)if(!neg[i].empty()){
                if(t<=k)area[t++]=move(neg[i]);else area.push_back(move(neg[i]));
            }
        }
    }
    for(int i=n;i<(int)area.size();i++){if(i!=t)area[t]=move(area[i]);t++;}
    area.resize(t);
}
Region octants(){
    Region out;out.reserve(32);
    for(int k=0;k<8;k++){
        V x=scale(I[0],k&4?-1:1),y=scale(I[1],k&1?-1:1),z=scale(I[2],k&2?-1:1);
        out.push_back({{x,y},{y,z},{z,x}});
    }
    return out;
}

template<class U>struct Fast{U n[3];};
struct Range{int start,count;};
template<class U> inline V unpack(Fast<U> const& a){return {a.n[0],a.n[1],a.n[2]};}
// 按法向的循环次序存储，交点由相邻法向的正向叉积给出。
template<class U> bool sat(vector<Fast<U>> const& F,vector<int> const& C,int a,int b,M const& T){
    for(int u=C[a];u<C[a+1];u++){
        V n=act(T,unpack(F[u]));
        int v=C[b];V x=unpack(F[C[b+1]-1]);
        for(;v<C[b+1];v++){
            V y=unpack(F[v]);if(dot(n,cross(x,y))>0)break;x=y;
        }
        if(v==C[b+1])return false;
    }
    return true;
}
using Key=uint64_t;
struct State{V x[5]{};};
using Set=unordered_set<Key>;
int P[5]={5},M0[5]={5},H[5]{},D[5]{},J,E,mode,aim[3],target[5]{},degree;
bool aux(int j){return E>=0&&j>=E;}
vector<M> A[5];
vector<int> actidx[5][15000];
int invq[5][5];
const int perm6[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
int packed3(V a,int p){
    auto t=[&](Z v){v%=p;return int(v<0?v+p:v);};
    return (t(a[0])*p+t(a[1]))*p+t(a[2]);
}
const vector<int>& dirs(V v,int j){
    const auto& d=actidx[j][packed3(v,P[j])];
    assert(d.size()==(aux(j)?1:2));return d;
}
void init(int j,int p){
    P[j]=M0[j]=p;H[j]=1;target[j]=p-1;
    for(int t:{1,2})for(int a=-7;a<=7;a++)for(int b=-7;b<=7;b++)for(int c=-7;c<=7;c++){
        V u={a,b,c};if(dot(u,u)!=p*t)continue;
        if(any_of(A[j].begin(),A[j].end(),[&](M const& B){return packed3(act(B,u),p)==0;}))continue;
        M B;
        for(int k=0;k<3;k++)for(int i=0;i<3;i++)B[k][i]=p*(k==i)-(2/t)*u[i]*u[k];
        A[j].push_back(B);
    }
    assert((int)A[j].size()==p+1);
    for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++){
        V u={a,b,c};for(int k=0;k<(int)A[j].size();k++)if(!packed3(act(A[j][k],u),p))actidx[j][packed3(u,p)].push_back(k);
    }
}
// 将模 5（或其幂）标签按绝对值排序并取中心正代表，遍历仍有的带号置换。
pair<Key,M> canon(State const& w,int alt=-1){
    auto md=[&](int j){return j==alt?M0[j]/P[j]:M0[j];};
    V X[5];int n=md(0);
    for(int j=0;j<J;j++)X[j]=red(w.x[j],md(j));
    int sg[3],v[3];for(int i=0;i<3;i++){int t=X[0][i];sg[i]=(t*2>n?-1:1);v[i]=min(t,n-t);}
    Key best=~Key(0);M G;
    for(auto& o:perm6){
        if(v[o[0]]>v[o[1]]||v[o[1]]>v[o[2]])continue;
        int z=int(v[o[0]]==0)+int(v[o[1]]==0)+int(v[o[2]]==0);assert(z<=2);
        for(int b=0;b<(1<<z);b++){
            int a[3];Key k=0;
            for(int i=0;i<3;i++){a[i]=(b>>i&1)?-sg[o[i]]:sg[o[i]];k=k*(n/2+1)+v[o[i]];}
            for(int j=1;j<J;j++){
                int m=md(j),s=0;
                for(int i=0;i<3;i++){
                    int r=int(X[j][o[i]])*a[i];if(r<0)r+=m;
                    if(!s&&r)s=aux(j)?inv(r,m):(r*2>m?-1:1);
                    if(s==-1&&r)r=m-r;else if(s>1)r=r*s%m;
                    k=k*m+r;
                }
                assert(s);
            }
            if(k<best){best=k;for(int i=0;i<3;i++)G[i]=scale(I[o[i]],a[i]);}
        }
    }
    return {best,G};
}
State decode(Key k,int alt=-1){
    State w;
    for(int j=J-1;j>=0;j--){
        int m=M0[j]/(j==alt?P[j]:1);if(j==0)m=m/2+1;
        for(int i=2;i>=0;i--){w.x[j][i]=k%m;k/=m;}
    }
    assert(!k);return w;
}
Set start(){
    vector<V> vals[5];Set L;
    for(int j=0;j<J;j++){
        int p=P[j];
        for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++){
            V v={a,b,c};int r=a?a:b?b:c;
            if(!r||dot(v,v)%p!=(aux(j)?0:target[j]))continue;
            if(j==0){if(a>b||b>c||c>p/2)continue;}
            else if(aux(j)?r!=1:r>p/2)continue;
            vals[j].push_back(v);
        }
    }
    auto rec=[&](auto& self,State w,int j)->void{
        if(j==J){L.insert(canon(w).first);return;}
        for(auto v:vals[j]){w.x[j]=v;self(self,w,j+1);}
    };
    rec(rec,State(),0);return L;
}
State step(State const& w,M const& B,int k,int lim){
    State z;
    for(int j=0;j<=lim;j++){
        V y=act(B,w.x[j]);z.x[j]=j==k?(aux(k)?w.x[j]:divp(y,P[k])):red(scale(y,invq[k][j]),M0[j]);
    }
    return z;
}
pair<Key,M> flip(Key u){
    State w=decode(u);M B=A[E][dirs(w.x[E],E)[0]];
    auto [k,G]=canon(step(w,B,E,J-1));return {k,mul(G,B)};
}
template<class F>void forward(State const& w,int j,int g,F put){
    int p=P[j],h=M0[j]/p;M B=A[j][g];State z=step(w,B,j,J-1);
    V line{};for(auto x:B)if(packed3(x,p))line=x;
    for(int i=0;i<p;i++){
        auto [k,G]=canon(z);put(k,mul(G,B));
        for(int r=0;r<3;r++)z.x[j][r]+=h*line[r];
    }
}
void setup(){
    Z bound=1,tag=1;
    for(int j=0;j<J;j++){
        tag*=(j?M0[j]:M0[j]/2+1);D[j]=H[j]-(j==0);if(j==0&&target[0]!=1)D[j]=0;
        for(int k=0;k<J;k++)if(k!=j)invq[j][k]=inv(P[j],M0[k]);
        for(int a=0;a<D[j];a++)bound*=P[j];
    }
    assert(tag<2500000);
    while(bound>(J==5?36500:32000)){
        int j=0;for(int a=1;a<J;a++)if(D[a]>D[j])j=a;
        assert(D[j]);D[j]--;bound/=P[j];
    }
    cerr<<"stage";for(int j=0;j<J;j++)cerr<<" "<<M0[j];cerr<<" D="<<bound<<endl;
}
Set raiseLevel(Set const& L,int j){
    Set out;int m=M0[j],p=P[j];M0[j]*=p;H[j]++;setup();
    for(Key k:L){
        State w=decode(k,j);V v=w.x[j];
        int i=0;while(v[i]%p==0)i++;
        int b=1;while((2*v[i]*b-1)%p)b++;
        for(int a=0;a<p;a++)for(int c=0;c<p;c++){
            V y=v;y[(i+1)%3]+=a*m;y[(i+2)%3]+=c*m;
            y[i]+=m*((target[j]-dot(y,y))/m*b%p);w.x[j]=y;
            bool ok=true;for(int g:dirs(y,j))if(!L.count(canon(step(w,A[j][g],j,J-1),j).first)){ok=false;break;}
            if(ok)out.insert(canon(w).first);
            if(out.size()>5200000)exit(2);
        }
    }
    return out;
}
// 仅在三个绝对余数匹配时判号。零余数坐标不限制符号。
bool cut(Region& R,M const& B,V v){
    int s[3],a[3];
    for(int i=0;i<3;i++){int b=(v[i]%5+5)%5;a[i]=min(b,5-b);s[i]=b>2?-1:1;}
    int done=0;
    for(auto& o:perm6){
        int mask=0,i=0;
        for(;i<3;i++){
            if(a[o[i]]!=min(aim[i],5-aim[i]))break;
            if(aim[i]>2)mask|=1<<o[i];
        }
        if(i<3||(done>>mask&1))continue;
        done|=1<<mask;M T;int z=0;
        for(i=0;i<3;i++)if(a[i])T[z++]=scale(B[i],(mask>>i&1)?-s[i]:s[i]);
        assert(z);for(;z<3;z++)T[z]=T[0];
        subtract(R,T);if(R.empty())return false;
    }
    return true;
}
// 余 0 的补充证明对 113、244 两种余数都判成功，建图素数为 5 和 p。
#ifdef D5_ZERO
constexpr bool dual=true;
#else
constexpr bool dual=false;
#endif
bool check(Region& R,State const& w,M const& T,int j,int rem=-1,int last=-1){
    if(j<0){
        if(!cut(R,T,w.x[0]))return false;
        if(!dual)return true;
        M U=T;
        for(auto& r:U)r=scale(r,-1);
        return cut(R,U,w.x[0]);
    }
    if(!check(R,w,T,j-1))return false;
    if(rem<0)rem=D[j];
    if(rem)for(int g:dirs(w.x[j],j))if(g!=last){
        M const& B=A[j][g];
        if(!check(R,step(w,B,j,j),mul(B,T),j,rem-1,g))return false;
    }
    return true;
}

// 精筛前的方向筛选。每位对应按绝对值顺序和三坐标符号得到的一个室。
using Bits=uint64_t;
Bits dirs48[5][24][216][48];
M rays[48],normals48[48];
int codeG(M G){
    int r=0;for(auto a:G){int j=0;while(!a[j])j++;r=r*6+2*j+(a[j]<0);}return r;
}
bool overlap48(M const& H,M const& X){
    for(auto h:H)if(dot(h,X[0])<=0&&dot(h,X[1])<=0&&dot(h,X[2])<=0)return false;
    return true;
}
void setup48(){
    const M R={V{1,0,0},V{1,1,0},V{1,1,1}},N={V{1,-1,0},V{0,1,-1},V{0,0,1}};
    M allG[48];
    for(int k=0;k<48;k++){
        M G{};for(int i=0;i<3;i++){int j=perm6[k%6][i];G[i][j]=(k/6>>j&1)?-1:1;}
        rays[k]=mul(R,G);normals48[k]=mul(N,G);allG[k]=G;
    }
    for(int j=0;j<J;j++)if(!aux(j)&&(j||target[0]==1))for(int a=0;a<(int)A[j].size();a++)for(M G:allG){
        M T=mul(G,A[j][a]);
        for(int k=0;k<48;k++){
            M Y=mul(rays[k],T),H=mul(normals48[k],T);Bits x=0;
            for(int b=0;b<48;b++)if(overlap48(H,rays[b])&&overlap48(normals48[b],Y))x|=Bits(1)<<b;
            dirs48[j][a][codeG(G)][k]=x;
        }
    }
}
Bits chambers(Region const& P){
    Bits a=0;
    for(auto& C:P){
        int mask=0,gt=0;
        for(auto const& node:C){auto y=node.v;
            for(int i=0;i<3;i++)if(y[i]<0)mask|=1<<i;
            for(int i=0;i<3;i++)for(int j=0;j<3;j++)if(abs(y[i])>abs(y[j]))gt|=1<<(i*3+j);
        }
        for(int i=0;i<6;i++){
            auto [x,y,z]=perm6[i];
            if((gt>>(x*3+y)&1)&&(gt>>(y*3+z)&1)&&(gt>>(x*3+z)&1))a|=Bits(1)<<(6*mask+i);
        }
    }
    return a;
}
Set coarse(Set L,int stop){
    unordered_map<Key,Bits> U;U.reserve(L.size());setup48();
    int ct=0;
    for(Key k:L){
        State w=decode(k);Region R=octants();check(R,w,I,J-1);Bits a=chambers(R);
        if(a)U.emplace(k,a);
        if(!(++ct%200000))cerr<<"angular "<<ct<<" "<<U.size()<<endl;
    }
    L.clear();L.rehash(0);
    cerr<<"coarse "<<U.size()<<endl;

    struct PreRow {uint32_t st;uint16_t lg[6];};
    vector<Key> S;S.reserve(U.size());
    vector<Bits> mask;mask.reserve(U.size());
    for(auto& e:U){S.push_back(e.first);mask.push_back(e.second);e.second=mask.size()-1;}
    vector<PreRow> saved(S.size());vector<uint32_t> arcs;arcs.reserve(60000000);
    int tags[6],cnt=0;assert(degree<=6);
    for(int j=0;j<J;j++)if(!aux(j)&&(j||target[0]==1))for(int t=0;t<2;t++)tags[cnt++]=j;
    assert(cnt==degree&&S.size()<4000000);
    for(int h=0;h<(int)S.size();h++){
        auto& cache=saved[h];cache.st=arcs.size();State w=decode(S[h]);int d=0;
        for(int j=0;j<J;j++)if(!aux(j)&&(j||target[0]==1))for(int g:dirs(w.x[j],j)){
            M B=A[j][g];State z=step(w,B,j,J-1);
            int p=P[j],u=M0[j]/p;V line{};for(auto y:B)if(packed3(y,p))line=y;
            int old=arcs.size();
            for(int i=0;i<p;i++){
                auto [l,G]=canon(z);auto f=U.find(l);
                if(f!=U.end()){
                    if(arcs.size()>=60000000)exit(5);
                    arcs.push_back((uint32_t(f->second)<<8)|codeG(G));
                }
                for(int v=0;v<3;v++)z.x[j][v]+=u*line[v];
            }
            cache.lg[d++]=int(arcs.size())-old+(g<<8);
        }
        if(!(h%200000))cerr<<"active "<<h<<" "<<arcs.size()<<endl;
    }
    U.clear();U.rehash(0);
    for(int round=0;round<80;round++){
        int t=0,change=0;
        for(int h=0;h<(int)S.size();h++)if(mask[h]){
            auto& r=saved[h];int start=r.st;Bits a=mask[h];
            for(int i=0;i<degree&&a;i++){
                Bits left=a;int end=start+(r.lg[i]&255);
                auto tab=dirs48[tags[i]][r.lg[i]>>8];
                for(int k=start;k<end&&left;k++){
                    auto y=arcs[k];Bits m=mask[y>>8];auto row=tab[y&255];
                    while(m&&left){int b=__builtin_ctzll(m);m&=m-1;left&=~row[b];}
                }
                start=end;a&=~left;
            }
            if(a!=mask[h])change++;
            if(a)t++;
            mask[h]=a;
        }
        if(round%5==0||!change||t<=stop)cerr<<"sieve "<<round<<" "<<t<<" "<<change<<endl;
        if(!change||t<=stop)break;
    }
    arcs.clear();arcs.shrink_to_fit();saved.clear();saved.shrink_to_fit();
    Set out;for(int k=0;k<(int)S.size();k++)if(mask[k])out.insert(S[k]);return out;

}

// 混合两种分母的路径须能填成方格。只检查终点标签相同，不限制相容区域。
Set grid(Set L){
    assert(degree==4&&E==(dual?2:3)&&J==(dual?3:5)&&L.size()<1400000);
    vector<Key>S(L.begin(),L.end());int n=S.size();L.clear();L.rehash(0);
    unordered_map<Key,int> id;id.reserve(2*n);
    for(int k=0;k<n;k++)id[S[k]]=k;
    vector<int> F;F.reserve(56*n);
    struct Item{int a[4];int flip[dual?1:2];int alive;unsigned char c[4];};
    vector<Item> V(n);
    for(int k=0;k<n;k++){
        auto& e=V[k];auto w=decode(S[k]);int d=0;e.alive=1;
        for(int j=E-2;j<E;j++)for(int g:dirs(w.x[j],j)){
            e.a[d]=F.size();
            forward(w,j,g,[&](Key y,M T){auto t=id.find(y);if(t!=id.end())F.push_back(t->second);});
            e.c[d]=F.size()-e.a[d];d++;
        }
        for(int j=E;j<J;j++){
            M B=A[j][dirs(w.x[j],j)[0]];auto f=id.find(canon(step(w,B,j,J-1)).first);
            e.flip[j-E]=f==id.end()?-1:f->second;
        }
    }
    id.clear();id.rehash(0);
    vector<int> mark(n,-1);int stamp=0;
    for(int round=0;round<60;round++){
        int change=0,live=0;
        for(auto& e:V)if(e.alive){
            for(int f:e.flip)if(f<0||!V[f].alive)e.alive=0;
            for(int i=0;i<4&&e.alive;i++){
                stamp++;
                int base=i<2?2:0;
                for(int h=e.a[i];h<e.a[i]+e.c[i];h++){
                    auto& y=V[F[h]];if(y.alive)for(int j=base;j<base+2;j++)
                        for(int s=y.a[j];s<y.a[j]+y.c[j];s++)mark[F[s]]=stamp;
                }
                for(int j=base;j<base+2;j++){
                    int c=0;
                    for(int h=e.a[j];h<e.a[j]+e.c[j];h++){
                        auto& y=V[F[h]];bool ok=false;
                        if(y.alive)for(int u=2-base;u<4-base&&!ok;u++)
                            for(int s=y.a[u];s<y.a[u]+y.c[u];s++)
                                if(mark[F[s]]==stamp&&V[F[s]].alive){ok=true;break;}
                        if(ok)F[e.a[j]+c++]=F[h];
                    }
                    if(c!=e.c[j])change++;
                    e.c[j]=c;if(!c)e.alive=0;
                }
            }
            if(!e.alive)change++;else live++;
        }
        if(!(round%5))cerr<<"grid "<<round<<" "<<live<<" "<<change<<endl;
        if(!change)break;
    }
    for(int i=0;i<n;i++)if(V[i].alive)L.insert(S[i]);
    cerr<<"gridlive "<<L.size()<<endl;return L;
}

struct Ref24{
    unsigned char b[3];
    Ref24(int x=-1){uint32_t y=x+1;assert(y<(1u<<24));b[0]=y;b[1]=y>>8;b[2]=y>>16;}
    operator int()const{return (b[0]|(b[1]<<8)|(b[2]<<16))-1;}
};
template<class U>Set packed(Set L){
  vector<Key> S; S.reserve(L.size());
  for(Key k:L){
    if(E>=0){auto f=flip(k).first;assert(flip(f).first==k);if(f<k)continue;}
    S.push_back(k);
  }
  L.clear();L.rehash(0);

  size_t len=8;while(len<S.size()*2)len*=2;
  vector<int> pos(len,-1);
  auto lookup=[&](Key v)->int&{
      Key k=(v^(v>>27))*0x9E3779B185EBCA87ull;k^=k>>29;k&=len-1;
      while(pos[k]!=-1&&S[pos[k]]!=v)k=(k+1)&(len-1);
      return pos[k];
  };
  for(int i=0;i<(int)S.size();i++)lookup(S[i])=i;
  cerr<<"start "<<S.size()<<endl;
  vector<int> C;vector<Fast<U>> F;vector<Range> W(S.size());
  if(S.size()>70000){C.reserve(sizeof(U)==4?4000002:7500002);F.reserve(sizeof(U)==4?16200000:30000000);}
  for(int i=0;i<(int)S.size();i++){
      auto w=decode(S[i]);Region P=octants();check(P,w,I,J-1);
      W[i]={int(C.size()),int(P.size())};
      for(auto& cell:P){
          if(F.size()+cell.size()>(sizeof(U)==4?16199000:29999000)||C.size()>=(sizeof(U)==4?4000000:7500000))exit(3);
          int n=cell.size();assert(n>=3);C.push_back(F.size());
          int s=dot(cross(cell[0].r,cell[1].r),cell[0].v)>0?1:-1;
          for(int t=0;t<n;t++){
              int k=s==1?t:n-1-t;V v=cell[k].r;V u=cell[(k+1)%n].r;
              assert(s*dot(cross(v,u),cell[k].v)>0);
              assert(dot(v,cell[k].v)==0&&dot(u,cell[k].v)==0);
              Fast<U> a;for(int j=0;j<3;j++){assert(abs(v[j])<=(sizeof(U)==4?36500:32000));a.n[j]=v[j];}F.push_back(a);
          }
      }
      if(!(i%160000))cerr<<"cells "<<i<<" "<<C.size()<<" "<<F.size()<<endl;
  }
  int size=C.size();C.push_back(F.size());
  cerr<<"cells "<<size<<" points "<<F.size()<<endl;
  vector<char> alive(size,1);vector<Ref24> hit(degree*size);
  for(int round=0;;round++){
    int removed=0;
    auto need=[&](int x,int d){int y=hit[degree*x+d];return alive[x]&&(y<0||!alive[y]);};
    for(int k=0;k<(int)S.size();k++){
        int l=W[k].start,r=l+W[k].count;
        int i=l;while(i<r&&!alive[i])i++;
        if(i==r)continue;
        auto w=decode(S[k]);int d=0;
        for(int j=0;j<J;j++)if(!aux(j)&&(j||target[0]==1))for(int g:dirs(w.x[j],j)){
            int todo=0;for(int x=l;x<r;x++)todo+=need(x,d);
            if(todo){
                int p=P[j],h=M0[j]/p;M B=A[j][g];State z=step(w,B,j,J-1);
                V line{};for(auto y:B)if(packed3(y,p))line=y;
                for(int a=0;a<p&&todo;a++){
                    auto [key,G]=canon(z);
                    for(int v=0;v<3;v++)z.x[j][v]+=h*line[v];
                    int t=lookup(key);M T=mul(G,B);
                    if(t<0){
                        if(E<0)continue;
                        auto [u,Z]=flip(key);t=lookup(u);if(t<0)continue;
                        T=mul(Z,T);
                    }
                    auto c=W[t];M TT=tr(T);
                    for(int x=l;x<r;x++)if(need(x,d)){
                        for(int y=c.start;y<c.start+c.count;y++)if(alive[y]&&sat(F,C,x,y,T)&&sat(F,C,y,x,TT)){
                            hit[degree*x+d]=y;todo--;break;
                        }
                    }
                }
                if(todo)for(int x=l;x<r;x++)if(need(x,d)){alive[x]=0;removed++;}
            }
            d++;
        }
    }
    if(round%5==0)cerr<<"watch "<<round<<" "<<removed<<endl;
    if(!removed||round==90)break;
  }
  F.clear();F.shrink_to_fit();pos.clear();pos.shrink_to_fit();hit.clear();hit.shrink_to_fit();
  Set R;
  for(int i=0;i<(int)S.size();i++){
    auto w=W[i];for(int j=w.start;j<w.start+w.count;j++)if(alive[j]){R.insert(S[i]);if(E>=0)R.insert(flip(S[i]).first);break;}
  }
  cerr<<"live="<<count(alive.begin(),alive.end(),char(1))<<" states="<<R.size()<<endl;
  return R;
}

void graphOut(Set const& L){
    unordered_map<Key,int> ids;
    for(auto w:L)ids.emplace(w,ids.size());
    for(auto w:L){
        cout<<ids.at(w);
        auto a=decode(w);
        for(int j=0;j<J;j++)if(!aux(j)&&(j||target[0]==1))for(int g:dirs(a.x[j],j)){
            cout<<" |";
            forward(a,j,g,[&](Key z,M T){if(L.count(z)){cout<<" "<<ids.at(z);for(auto v:T)for(auto x:v)cout<<" "<<x;}});
        }
        cout<<endl;
    }
}

int main(int argc,char** argv){
    assert(argc>=4&&argc<=7);mode=stoi(argv[1]);init(0,5);J=1;E=-1;
    for(int i=2;i+1<argc;i++){
        int p=stoi(argv[i]);if(p<0){if(E<0)E=J;p=-p;}else assert(E<0);
        assert(p!=5&&p<=23);init(J++,p);
    }
    target[0]=0;
    for(int i=0;i<3;i++){aim[2-i]=mode%10;mode/=10;target[0]=(target[0]+aim[2-i]*aim[2-i])%5;}
    degree=2*((E<0?J:E)-(target[0]!=1));
    setup();auto L=start();string pattern=argv[argc-1];
    bool next=false;
    for(char c:pattern){
        if(c=='g'){L=grid(move(L));continue;}
        if(c=='*'){next=true;continue;}
        if(c!='-'){int j=c-'0';assert(0<=j&&j<J&&!aux(j)&&(j||target[0]==1));L=raiseLevel(L,j);}
        cerr<<"L="<<L.size()<<endl;
        if(next){next=false;L=coarse(move(L),250000);if(L.size()>800000)return 4;}
        L=J==5?packed<int>(move(L)):packed<short>(move(L));
    }
    if(L.size()>30000)return 2;
    graphOut(L);
}
