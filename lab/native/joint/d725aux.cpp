// 分母 7，余数 2 和 5，三项 c=75。模 5、7、11 联合筛选。
#include "cones.hpp"
vector<M> reflect(int p){
    vector<M> L;
    for(int i=0;i<3;i++)for(int j:{1,-1})for(int k:{1,-1}){
        V u={1,j,k};
        if(p==11){u[i]*=3;}
        else if(p==7){if(i==2)continue;u={1,(2+i)*j,(3-i)*k};}
        else{if(k<0)continue;u[i]=0;u[(i+1)%3]=1;u[(i+2)%3]=2*j;}
        M B;
        for(int a=0;a<3;a++)for(int b=0;b<3;b++)B[a][b]=p*(a==b)-(p==7?1:2)*u[a]*u[b];
        L.push_back(B);
    }
    return L;
}
const vector<M> A5=reflect(5),A7=reflect(7),A11=reflect(11);
const int g=49;
const array<int,3> primes{5,7,11};
const vector<M>& matrices(int p){return p==5?A5:p==7?A7:A11;}
vector<int> dirs(V u,int p){
    vector<int> out;int i=0;
    for(auto& B:matrices(p)){
        if(red(act(B,u),p)==V{})out.push_back(i);
        i++;
    }
    assert(out.size()==2);
    return out;
}
struct State{
    V v,w,l;
    bool operator==(State const& a)const{return v==a.v&&w==a.w&&l==a.l;}
    bool operator<(State const& a)const{return tie(v,w,l)<tie(a.v,a.w,a.l);}
};
struct Hash{
    size_t operator()(State const& w)const{
        uint64_t a=4;
        for(auto v:{w.v,w.w,w.l})for(auto x:v)a=a*100003+x;
        return a^(a>>33);
    }
};
using Set=unordered_set<State,Hash>;
// 将带号置换与辅助模数的两个整体符号一起规范化。
pair<State,M> canon(State w,int n,int g){
    pair<State,M> out;
    for(int sw:{1,-1})for(int sl:{1,-1}){
        V v=red(w.v,g),r=red(scale(w.w,sw),n),l=red(scale(w.l,sl),11);
        for(int i=0;i<3;i++){if(v[i]>g/2)v[i]-=g;if(r[i]>n/2)r[i]-=n;if(l[i]>5)l[i]-=11;}
        array<array<int,5>,3> K;
        for(int i=0;i<3;i++){
            int s=(v[i]<0||(v[i]==0&&(r[i]<0||(r[i]==0&&l[i]<0))))?-1:1;
            K[i]={int(v[i]*s),int(r[i]*s),int(l[i]*s),i,s};
        }
        sort(K.begin(),K.end());
        State z;M G;
        for(int i=0;i<3;i++){auto [a,r5,r11,j,s]=K[i];z.l[i]=r11;z.w[i]=r5;z.v[i]=a;G[i]=scale(I[j],s);}
        if((sw==1&&sl==1)||z<out.first)out={z,G};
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
    Set L;vector<V> extra;
    for(int k=0;k<1331;k++){V l={k%11,k/11%11,k/121};if(dot(l,l)%11==10)extra.push_back(l);}
    for(int b=0;b<125;b++){
        V v={b%5,b/5%5,b/25};
        if(dot(v,v)%5!=4)continue;
        for(int k=0;k<343;k++){
            V w={k%7,k/7%7,k/49};
            if(dot(w,w)%7!=6)continue;
            for(auto l:extra)L.insert(canon({w,v,l},5,7).first);
        }
    }
    Set out;
    for(auto z:L)for(auto v:lift(z.v,7,7,6))out.insert(canon({v,z.w,z.l},5,g).first);
    return out;
}
State step(State w,int p,int i,int n,int g){
    auto& B=matrices(p)[i];
    V v=act(B,w.v),r=act(B,w.w);
    w.l=p==11?divp(act(B,w.l),11):red(scale(act(B,w.l),inv(p,11)),11);
    w.w=p==5?divp(r,5):red(scale(r,inv(p,n)),n);
    w.v=p==7?divp(v,7):red(scale(v,inv(p,g)),g);
    return w;
}
Set raiseLevel(Set const& L,int n){
    Set out;
    for(auto& w:L)for(V v:lift(w.w,n,5,4)){
        auto k=canon({w.v,v,w.l},5*n,g).first;
        bool ok=true;
        for(int i:dirs(k.w,5))if(!L.count(canon(step(k,5,i,5*n,g),n,g).first)){ok=false;break;}
        if(ok)out.insert(k);
    }
    return out;
}

vector<M> masks[343];
int idx(V v){v=red(v,7);return int(v[0]+7*v[1]+49*v[2]);}
void build_masks(){
    for(int code=0;code<343;code++){
        V v={code%7,code/7%7,code/49};
        if(dot(v,v)%7!=6)continue;
        for(int bits=0;bits<8;bits++){
            M T=I;for(int i=0;i<3;i++)if(bits&(1<<i))T[i]=scale(T[i],-1);
            V r=red(scale(act(T,v),2),7);
            auto w=r;sort(w.begin(),w.end());
            if(w!=V{0,3,6})continue;
            int k=0;while(!r[k])k++;
            for(int i=0;i<3;i++)if(!r[i])T[i]=T[k];
            auto& Ms=masks[code];if(find(Ms.begin(),Ms.end(),T)==Ms.end())Ms.push_back(T);
        }
    }
}
bool check7(Region& P,M const& B,State z,int h,int last=-1){
    for(auto& T:masks[idx(z.v)]){
        subtract(P,mul(T,B));if(P.empty())return false;
    }
    if(h>7)for(int i:dirs(z.v,7))if(i!=last){
        auto y=z;y.v=divp(act(A7[i],z.v),7);
        if(!check7(P,mul(A7[i],B),y,h/7,i))return false;
    }
    return true;
}
bool check5(Region& P,M const& B,State z,int n,int last=-1){
    if(!check7(P,B,z,g))return false;
    if(n>1)for(int i:dirs(z.w,5))if(i!=last)
        if(!check5(P,mul(A5[i],B),step(z,5,i,n,g),n/5,i))return false;
    return true;
}
vector<pair<State,M>> forward(State w,int n,int p,int i){
    M B=matrices(p)[i];
    w=step(w,p,i,n,g);
    V line=B[0];for(auto x:B)if(red(x,p)!=V{})line=x;
    int h=(p==5?n:p==7?g:11)/p;
    vector<pair<State,M>> outs;
    for(int a=0;a<p;a++){
        State S=w;
        for(int j=0;j<3;j++)(p==5?S.w:p==7?S.v:S.l)[j]+=a*line[j]*h;
        auto [z,G]=canon(S,n,g);outs.push_back({z,mul(G,B)});
    }
    return outs;
}
using S=State;
vector<M> syms;
vector<pair<State,M>> nexts(State w,int n,int p,int i){
    vector<pair<State,M>> E;
    for(auto& [z,T]:forward(w,n,p,i)){
        if(abs(z.v[0])&&abs(z.v[0])!=abs(z.v[1])&&abs(z.v[1])!=abs(z.v[2])){
            E.push_back({z,T}); continue;
        }
        for(auto G:syms){
            if(red(act(G,z.v),g)!=z.v)continue;
            auto a=red(act(G,z.w),n),b=red(act(G,z.l),11);
            if((a==red(z.w,n)||a==red(scale(z.w,-1),n))&&
                (b==red(z.l,11)||b==red(scale(z.l,-1),11)))E.push_back({z,mul(G,T)});
        }
    }
    return E;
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
Set narrow(const Set& L,int f){
    vector<Face>P;
    vector<Cube>C;
    vector<Row>E;
    unordered_map<S,int,Hash> ids;
    C.reserve(L.size()*14);P.reserve(L.size()*55);
    for(auto& s:L){
        Region X=octants(true);if(check5(X,I,s,f))for(int i:dirs(s.l,11))
            if(!check5(X,A11[i],step(s,11,i,f,g),f))break;
        if(C.size()>750000||P.size()>3000000)exit(5);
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
        for(int p:primes)for(auto A:dirs(p==5?r.s.w:p==7?r.s.v:r.s.l,p)){
            auto& arcs=r.E[k++];
            for(auto& [z,T]:nexts(r.s,f,p,A)){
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

    V first{0,2,4},last{2,4,sides};
    size_t ninside=0;
    for(int j:live)for(int i=E[j].a;i<E[j].b;i++)ninside+=C[i].active;
    dst.reserve(min(ninside*45,size_t(10500000)));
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
                    if(chk(transformed,x.len,Y,y.len)&&chk(Y,y.len,transformed,x.len))dst.push_back((unsigned(a)<<11)|unsigned(t));
                }
             }
             if(dst.size()>10200000){cerr<<" edge budget "<<dst.size()<<endl;exit(4);}
             adj[i][k]={st,int(dst.size())-st};
           }
        }
    }
    cerr<<"live "<<ninside<<" edges "<<dst.size()<<" "<<flush;

    assert(H.size()<=2048&&C.size()<=2097151);
    auto arrive=[](unsigned x){return x>>11;};
    auto matrixid=[](unsigned x){return x&2047;};
    vector<int> rev;
    for(int i=0;i<int(H.size());i++)rev.push_back(id(tr(H[i])));
    assert(H.size()<=2048);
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

    struct Way{int next,t; unsigned xu,yz;};
    vector<Way> ways;ways.reserve(4096);
    vector<array<unsigned,4>> cache(min(dst.size(),size_t(10100000)));
    const unsigned dead=~0u;
    // 每条边、每个下一方向，记住它最近一次通过检验的那三条边。
    // 只存相对槽号，各邻接段的起点和长度不变，删边仅作标记。
    auto locate=[&](int i,int k,int a){
        return adj[i][first[k]+(a>>9)].start+(a&511);
    };
    while(true){
        int n=0;bool changed=false;
        for(int j:live){
            bool any=false;
            for(int i=E[j].a;i<E[j].b;i++){
                if(!alive[i])continue;
                for(int p=0;p<3&&alive[i];p++)for(int q=0;q<3&&alive[i];q++)if(q!=p&&first[q]<last[q]&&first[p]<last[p]){
                    bool prepared=false;
                    auto prepare=[&](){
                        if(prepared)return;
                        prepared=true;
                        if(!++tick){fill(marks.begin(),marks.end(),0);++tick;}
                        ways.clear();for(int a=first[q];a<last[q];a++){
                            Slot w=adj[i][a];
                            for(int offset=0;offset<w.size;offset++){
                                int at=w.start+offset;
                                auto ay=dst[at];if(ay==dead)continue;
                                int y=arrive(ay);if(!alive[y])continue;
                                for(int b=first[p];b<last[p];b++){
                                    Slot u=adj[y][b];
                                    for(int l=0;l<u.size;l++){
                                        auto yz=dst[u.start+l];if(yz==dead)continue;
                                        unsigned z=arrive(yz);if(!alive[z])continue;
                                        int t=product(yz,ay);
                                        unsigned code=(offset>511||l>511)?0u:
                                            (1u<<29)|(unsigned(a-first[q])<<18)|(unsigned(offset)<<9)
                                            |(unsigned(b-first[p])<<28)|(unsigned(l)<<19);
                                        ways.push_back({marks[z]==tick?tag[z]:-1,t,ay,code});
                                        tag[z]=int(ways.size())-1;marks[z]=tick;
                                    }
                                }
                            }
                        }
                    };
                    for(int a=first[p];a<last[p];a++){
                        Slot w=adj[i][a];int count=0;
                        for(int idx=0;idx<w.size;idx++){
                            int at=w.start+idx;
                            auto xy=dst[at];if(xy==dead)continue;
                            int y=arrive(xy);if(!alive[y]){dst[at]=dead;changed=true;continue;}
                            bool ok=false;
                            unsigned back=(unsigned(i)<<11)|unsigned(rev[matrixid(xy)]);
                            for(int c=first[p];c<last[p]&&!ok;c++){
                                Slot a=adj[y][c];
                                ok=find(dst.begin()+a.start,dst.begin()+a.start+a.size,back)!=dst.begin()+a.start+a.size;
                            }
                            if(!ok){dst[at]=dead;changed=true;continue;}
                            for(int b=first[q];b<last[q];b++){
                                Slot u=adj[y][b];int l=0;
                                int slot=b-(b<first[p]?0:last[p]-first[p]);
                                unsigned temp=0;
                                unsigned& memo=(at<int(cache.size()))?cache[at][slot]:temp;
                                if(memo){
                                    auto yz=dst[u.start+(memo&511)];
                                    auto xu=dst[locate(i,q,(memo>>9)&1023)];
                                    if(yz!=dead&&xu!=dead&&alive[arrive(yz)]&&alive[arrive(xu)]
                                         &&dst[locate(arrive(xu),p,(memo>>19)&1023)]!=dead)continue;
                                }
                                prepare();
                                for(;l<u.size;l++){
                                    auto yz=dst[u.start+l];if(yz==dead)continue;
                                    unsigned z=arrive(yz);
                                    if(!alive[z]||marks[z]!=tick)continue;
                                    int t=product(yz,xy);
                                    bool found=false,checked=false;
                                    for(int k=tag[z];k>=0;k=ways[k].next){
                                        auto [next,r,xu,code]=ways[k];if(r!=t)continue;
                                        if(!checked&&!touch(i,z,t))break;
                                        checked=true;
                                        if(touch(y,arrive(xu),product(xu,back))){
                                            found=true;memo=code&&l<=511?(code|unsigned(l)):0u;break;
                                        }
                                    }
                                    if(found)break;
                                }
                                if(l==u.size){ok=false;break;}
                            }
                            if(ok)count++;
                            else {dst[at]=dead;changed=true;}
                        }
                        if(!count){alive[i]=0;changed=true;break;}
                    }
                }
                if(alive[i])any=true;
            }
            if(any)live[n++]=j;
        }
        live.resize(n);rounds++;cerr<<n<<" "<<flush;
        if(!changed)break;
    }
    Set R;
    for(int i:live)R.insert(E[i].s);
    cerr<<"active "<<count(alive.begin(),alive.end(),char(1))<<" loops "<<rounds;
    return R;
}
Set trimAll(Set L,int n){
    bool again=true;
    while(again){
        again=false;Set out;
        for(auto w:L){
            bool ok=true;
            for(int p:primes){
              for(int i:dirs(p==5?w.w:p==7?w.v:w.l,p)){
                bool any=false;
                for(auto& [z,T]:forward(w,n,p,i))if(L.count(z)){any=true;break;}
                if(!any){ok=false;break;}
              }
              if(!ok)break;
            }
            if(ok)out.insert(w);else again=true;
        }
        L=move(out);
    }
    return L;
}
int main(){
    for(int i=0;i<3;i++)for(int s=0;s<2;s++)for(int k=0;k<8;k++){
        M G=I;swap(G[0],G[i]);if(s)swap(G[1],G[2]);
        for(int j=0;j<3;j++)if(k&(1<<j))G[j]=scale(G[j],-1);
        syms.push_back(G);
    }

    // 核验正交性、右乘闭包、分母换序。
    for(int p:primes){
        set<M> left;
        for(auto B:matrices(p)){
            assert(B==tr(B));
            auto C=mul(B,B);for(int i=0;i<3;i++)assert(C[i]==scale(I[i],p*p));
            for(auto G:syms)left.insert(mul(G,B));
        }
        for(auto B:matrices(p))for(auto G:syms)assert(left.count(mul(B,G)));
        for(int q:primes)if(p!=q){
            set<M> prod;
            for(auto B:matrices(p))for(auto A:matrices(q))for(auto G:syms)prod.insert(mul(G,mul(B,A)));
            for(auto B:matrices(p))for(auto A:matrices(q))for(auto G:syms)assert(prod.count(mul(A,mul(G,B))));
        }
    }
    build_masks();
    Set L=start();
    for(int n:{5,25,125}){
        if(n>5)L=raiseLevel(L,n/5);
        cerr<<"level "<<n<<" "<<g<<" "<<L.size()<<flush;
        if(n<125)L=narrow(L,n);else L=trimAll(move(L),n);
        cerr<<" states "<<L.size()<<endl;
    }
    cout<<125<<" "<<g<<" "<<L.size()<<endl;
    for(auto& w:L){for(auto v:{w.v,w.w,w.l})for(auto a:v)cout<<a<<" ";cout<<endl;}
}
