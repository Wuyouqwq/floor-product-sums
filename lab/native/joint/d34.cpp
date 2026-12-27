// d=3 例外分子总数四项，普通三平方。使用模 3、5、11 的方向筛选。C++17，使用有符号 128 位整数。
#include "cones.hpp"
#include "direction.hpp"
int normalizeInverse(int p,int m){
    Z x=p,y=m,s=1,t=0;
    while(y){Z q=x/y;x-=q*y;swap(x,y);s-=q*t;swap(s,t);}
    assert(x==1);return (s%m+m)%m;
}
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
vector<M> rotations11={
{V{9,-2,6},V{6,6,-7},V{2,-9,-6}},
{V{9,-2,-6},V{6,6,7},V{2,-9,6}},
{V{9,6,-2},V{6,-7,6},V{2,-6,-9}},
{V{9,6,2},V{6,-7,-6},V{2,-6,9}},
{V{9,-6,-2},V{6,7,6},V{2,6,-9}},
{V{9,-6,2},V{6,7,-6},V{2,6,9}},
{V{9,2,6},V{6,-6,-7},V{2,9,-6}},
{V{9,2,-6},V{6,-6,7},V{2,9,6}},
{V{7,6,-6},V{6,2,9},V{6,-9,-2}},
{V{7,6,6},V{6,2,-9},V{6,-9,2}},
{V{7,-6,6},V{6,9,2},V{6,-2,-9}},
{V{7,-6,-6},V{6,9,-2},V{6,-2,9}},
};
// 三项附加核验使用的素数不超过 31。枚举范数 p 的四元数，按带号置换选代表。
vector<M> shifts(int p){
    set<M> S;
    for(int a=-5;a<=5;a++)for(int b=-5;b<=5;b++)for(int c=-5;c<=5;c++){
       int h=p-a*a-b*b-c*c;if(h<0)continue;
       for(int d=-5;d<=5;d++)if(d*d==h){
         M B={V{p-2*b*b-2*c*c,2*(a*b-c*d),2*(a*c+b*d)},V{2*(a*b+c*d),p-2*a*a-2*c*c,2*(b*c-a*d)},V{2*(a*c-b*d),2*(b*c+a*d),p-2*a*a-2*b*b}};
         for(auto& v:B)v=max(v,scale(v,-1));
         if(B[1]>B[2])swap(B[1],B[2]);
         S.insert(B);
       }
    }
    assert(S.size()==p+1);
    return {S.begin(),S.end()};
}
vector<M> starts;
V wt;
int J,P; bool ram=false;
int target;


vector<M> AP;
Z Q(V x){return dot(x,x);}
V proj(V x,int d,int p){
    x=red(x,d);
    if(d==55){V y=x;for(int i=2;i<55;i++)if(gcd(i,55)==1)y=min(y,red(scale(x,i),55));return y;}
    for(auto a:x)if(a%p)return red(scale(x,(p==3&&a%3==2?-1:1)*normalizeInverse(int(a),d)),d);
    abort();
}
vector<M> A3;
vector<M> dirs(V u,int p){
    vector<M> out;
    for(auto const& B:p==3?A3:AP)
        if(red(act(B,u),p)==V{})out.push_back(B);
    assert(out.size()==2);return out;
}
struct S{
    V r,u,v;
    bool operator<(S const& x)const{return tie(r,u,v)<tie(x.r,x.u,x.v);}
    bool operator==(S const& x)const{return r==x.r&&u==x.u&&v==x.v;}
    V& get(int p){return p==3?u:v;}
};
struct Hash{
    size_t operator()(S const& s)const{
        size_t a=0;
        for(auto v:{s.r,s.u,s.v})for(auto x:v)a=a*521+x;
        return a^(a>>27);
    }
};
using Set=unordered_set<S,Hash>;
vector<M> canonical[3][3][3];
void initialize(){
    for(auto A:{A3,rotations5,rotations11,AP})for(auto B:A){
        int p=int(A.size())-1;
        for(int i=0;i<3;i++){
            assert(Q(act(B,I[i]))==p*p);
            for(int j=0;j<i;j++){
                V t=I[i];t[j]=1;
                assert(Q(act(B,t))==2*p*p);
            }
            assert(B[i][0]%2==0||i==0);
        }
    }
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++){
        V r{ i,j,k },mn{3,3,3};
        auto& L=canonical[i][j][k];
        for(int t=0;t<(wt[0]==wt[2]?6:2);t++)for(int u=0;u<8;u++){
            M G=I;
            if(t/2)swap(G[0],G[t/2]);if(t%2)swap(G[1],G[2]);
            for(int b=0;b<3;b++)if((u>>b)&1)G[b]=scale(G[b],-1);
            V w=red(act(G,r),3);
            if(w<mn){L.clear();mn=w;}
            if(w==mn)L.push_back(G);
        }
    }
}
pair<S,M> canon(S x,int d,int f){
    auto& L=canonical[x.r[0]][x.r[1]][x.r[2]];
    pair<S,M> out;bool fresh=true;
    for(auto const& G:L){
        S y{red(act(G,x.r),3),proj(act(G,x.u),d,3),proj(act(G,x.v),f,P)};
        if(fresh||y<out.first){out={y,G};fresh=false;}
    }
    return out;
}
Set start(){
    Set out;
    set<V> Z;
    for(int v=0;v<P*P*P;v++){
        V z{v%P,(v/P)%P,v/(P*P)};
        if(ram){
            if(Q(z)%55||red(z,5)==V{}||red(z,11)==V{})continue;
        }else{
            bool ok=false;
            for(int a=1;a<P;a++)if((Q(z)+a*a)%P==0)ok=true;
            if(!ok)continue;
        }
        Z.insert(proj(z,P,P));
    }
    for(V z:Z)for(int j=0;j<27;j++){
        V u{j%3,(j/3)%3,j/9};
        if(Q(u)%3==2)out.insert(canon({u,u,z},3,P).first);
    }
    return out;
}
S advance(S s,int d,int f,M B,int p){
    s.u=act(B,s.u);s.v=act(B,s.v);
    auto& a=s.get(p);a=divp(a,p);
    if(p!=3)s.u=scale(s.u,P%3==1?1:-1);
    s.r=red(s.u,3);
    return s;
}
vector<pair<S,M>> nexts(S s,int d,int f,int p,M B){
    S x=advance(s,d,f,B,p);
    V w{};
    for(auto v:tr(B))if(red(v,p)!=V{})w=v;
    assert(w!=V{});
    int h=p==3?d/3:f/p;
    vector<pair<S,M>> E;
    for(int i=0;i<p;i++){
        S y=x;auto& a=y.get(p);
        for(int j=0;j<3;j++)a[j]+=h*i*w[j];
        y.r=red(y.u,3);
        if(p!=3)assert(red(y.v,p)!=V{});
        auto [z,G]=canon(y,d,f);
        for(auto& H:canonical[y.r[0]][y.r[1]][y.r[2]]){
            if(proj(act(H,y.u),d,3)!=z.u||proj(act(H,y.v),f,P)!=z.v)continue;
            E.push_back({z,mul(H,B)});
        }
    }
    return E;
}
Set raiseLevel(Set const& old,int d,int f,int p){
    int d1=p==3?d*p:d,f1=p!=3?f*p:f;
    Set out;
    for(S s:old){
        V v=s.get(p);
        int i=0;while(v[i]%p==0)i++;
        assert(v[i]==1||(p==3&&v[i]==d-1));
        int h=p==3?d:f;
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


vector<M> masks[3][3][3];
void make_masks(){
    V w=wt;
    for(int i=0;i<27;i++){
        V r{i%3,(i/3)%3,i/9};
        if(Q(r)%3!=2)continue;
        for(auto C:starts){
            V t=red(act(C,r),3);
            for(int m=0;m<8;m++){
                V b{};M W=C;
                for(int j=0;j<3;j++){
                    int e=(m>>j)&1?-1:1;
                    b[j]=((2*t[j]*e)%3+3)%3;
                    W[j]=scale(W[j],e);
                }
                if(dot(b,w)%3!=J)continue;
                vector<int> a;
                for(int j=0;j<3;j++)for(int l=0;l<w[j];l++)a.push_back(b[j]);
                int c=9*int(a.size())-4*J*(3-J);
                for(int j=0;j<int(a.size());j++)for(int l=0;l<j;l++)c-=8*(a[j]*a[l]%3);
                if(c==target){
                    int k=0;while(!t[k])k++;
                    for(int j=0;j<3;j++)if(!t[j])W[j]=W[k];
                    auto& Z=masks[r[0]][r[1]][r[2]];
                    if(find(Z.begin(),Z.end(),W)==Z.end())Z.push_back(W);
                }
            }
        }
    }
}
bool scanP(Region& P,M B,V r,V v,int f){
    for(auto s:masks[r[0]][r[1]][r[2]]){
        subtract(P,mul(s,B));
        if(P.empty())return false;
    }
    if(ram&&f==55){
        for(auto& A:rotations5)if(red(act(A,v),5)==V{}&&!scanP(P,mul(A,B),red(scale(act(A,r),-1),3),{},1))return false;
        for(auto& A:rotations11)if(red(act(A,v),11)==V{}&&!scanP(P,mul(A,B),red(scale(act(A,r),-1),3),{},1))return false;
    }
    else if(f>1)for(auto& A:dirs(v,::P)){
        M C=mul(A,B);
        bool skip=true;for(auto a:C)if(red(a,::P)!=V{})skip=false;
        if(!skip&&!scanP(P,C,red(scale(act(A,r),::P%3==1?1:-1),3),divp(act(A,v),::P),f/::P))return false;
    }
    return true;
}
bool scan(Region& P,M B,V r,V u,V v,int d,int f){
    if(!scanP(P,B,r,v,f))return false;
    if(d>3)for(auto A:dirs(u,3)){
        M H=mul(A,B);bool skip=true;for(auto v:H)if(red(v,3)!=V{})skip=false;
        if(!skip&&!scan(P,H,red(divp(act(A,u),3),3),divp(act(A,u),3),red(act(A,v),f),d/3,f))
            return false;
    }
    return true;
}

Set trim(Set const& L,int d,int f){
    Set now=L;
    for(;;){
        Set out;
        for(S s:now){
            bool ok=true;
            for(int p:{3,P}){
                if(!ok||(ram&&p!=3))break;
                for(auto& B:dirs(s.get(p),p)){
                    bool some=false;
                    for(auto& e:nexts(s,d,f,p,B))if(now.count(e.first)){some=true;break;}
                    if(!some){ok=false;break;}
                }
            }
            if(ok)out.insert(s);
        }
        if(out.size()==now.size())return out;
        now=move(out);
    }
}
Set narrow(Set const& L,int d,int f){
    unordered_map<S,pair<int,int>,Hash> ids;
    vector<OrientedCell>C;
    for(auto s:L){
        Region P=octants(true);bool ok=scan(P,I,s.r,s.u,s.v,d,f);assert(ok);
        int lo=C.size();for(auto& c:P)C.emplace_back(c);ids[s]={lo,int(C.size())};if(C.size()>130000){cerr<<"cell cap";exit(4);}
    }
    cerr<<" cells "<<C.size()<<flush;
    vector<array<vector<int>,4>> E(C.size());
    for(auto& st:ids){
        S s=st.first;int k=0;
        for(int p:{3,P})for(auto& B:dirs(s.get(p),p)){
            for(auto& [z,T]:nexts(s,d,f,p,B)){
                auto it=ids.find(z);if(it==ids.end())continue;
                for(int a=st.second.first;a<st.second.second;a++){
                    OrientedCell X(C[a],T,V{1,1,1});
                    for(int b=it->second.first;b<it->second.second;b++)
                        if(hit(X,C[b]))E[a][k].push_back(b);
                }
            }
            k++;
        }
    }
    vector<char> alive(C.size(),1);
    vector<Z> mark(C.size(),0);Z tick=0;
    int k=0;
    for(;;){
        bool change=false;
        for(int i=0;i<int(C.size());i++)if(alive[i]){
            for(auto& row:E[i]){
                auto k=row.size();
                row.erase(remove_if(row.begin(),row.end(),[&](int j){return !alive[j];}),row.end());
                if(k!=row.size())change=true;
                if(row.empty()){alive[i]=0;change=true;break;}
            }
            if(!alive[i])continue;
            for(int p=0;p<4;p+=2)for(int q=0;q<4;q+=2)if(p!=q){
                ++tick;
                for(int a=q;a<q+2;a++)for(int y:E[i][a])if(alive[y])
                    for(int b=p;b<p+2;b++)for(int z:E[y][b])mark[z]=tick;
                for(int a=p;a<p+2;a++){
                    auto& row=E[i][a];
                    auto last=remove_if(row.begin(),row.end(),[&](int y){
                        for(int b=q;b<q+2;b++)
                            if(none_of(E[y][b].begin(),E[y][b].end(),[&](int z){return mark[z]==tick&&alive[z];}))
                                return true;
                        return false;
                    });
                    if(last!=row.end()){row.erase(last,row.end());change=true;}
                    if(row.empty()){alive[i]=0;change=true;}
                }
            }
        }
        k++;
        if(!change)break;
    }
    Set R;
    for(auto& st:ids)for(int i=st.second.first;i<st.second.second;i++)if(alive[i]){
        R.insert(st.first);break;
    }
    cerr<<" active "<<count(alive.begin(),alive.end(),char(1))<<" loops "<<k;
    return R;
}
int main(int argc,char** argv){
    assert(argc==4);
    int typ=atoi(argv[1]);J=(typ/1000)%10;P=typ/10000;ram=P==55;assert(P==5||P==7||P==11||P==13||P==17||P==19||P==23||P==29||P==31||P==55);typ%=1000;target=atoi(argv[2]);
    wt=V{typ/100,typ/10%10,typ%10};
    A3=rotations3;AP=P==11?rotations11:(P==5||P==55)?rotations5:shifts(P);
    if(typ==111)starts={I};
    else if(typ==112)starts={{V{1,1,0},V{-1,1,0},V{0,0,1}},{V{1,0,1},V{-1,0,1},V{0,1,0}}};
    else abort();
    initialize();make_masks();
    auto& syms=canonical[0][0][0];
    // 在带号置换下的矩阵表封闭性，以及异素数分母的换序恒等式。
    for(const auto& W:{A3,AP}){
        set<M> products;
        for(auto B:W)for(auto G:syms)products.insert(mul(G,B));
        for(auto B:W)for(auto G:syms)assert(products.count(mul(B,G)));
    }
    for(const auto& W:{A3,AP})for(const auto& R:{A3,AP})if(W.size()!=R.size()){
        set<M> products;
        for(auto B:W)for(auto A:R)for(auto G:syms)products.insert(mul(G,mul(B,A)));
        for(auto B:W)for(auto A:R)for(auto G:syms)assert(products.count(mul(A,mul(G,B))));
    }
    int d=3,f=P;
    Set L=start();
    for(char c:string(argv[3])){
        if(L.size()>18000&&(c=='3'||c=='5')&&d*f>=225)return 3;
        if(c=='n'){assert(!ram);if(L.size()>20000)return 2;L=narrow(L,d,f);}
        else{
            assert(c=='1'||c=='3'||c=='5');
            if(c=='3'||c=='5'){
                assert(P==5||c!='5');
                L=raiseLevel(L,d,f,c-'0');
                if(c=='3')d*=3;else f*=5;
            }
            cerr<<d<<" "<<f<<" start "<<L.size();
            Set B;
            for(auto w:L){
                Region P=octants(true);
                if(scan(P,I,w.r,w.u,w.v,d,f))B.insert(w);
            }
            cerr<<" legal "<<B.size();
            L=trim(B,d,f);
        }
        cerr<<" states "<<L.size()<<endl;
    }
    cout<<d<<" "<<f<<" "<<L.size()<<"\n";
    for(auto& s:L){
        for(auto v:{s.r,s.u,s.v})for(auto x:v)cout<<x<<" ";
        cout<<"\n";
    }
}
