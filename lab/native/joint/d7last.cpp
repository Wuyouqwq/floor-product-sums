// 根号 7 最后一个模 45 剩余类，使用普通三平方。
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
bool scaled;
V q;
int K;
vector<M> A5,A7;
Z Q(V x){Z u=0;for(int i=0;i<3;i++)u+=q[i]*x[i]*x[i];return u;}
V proj(V x,int d,int p){
    if(scaled&&p==5)return V{};
    x=red(x,d);
    for(auto a:x)if(a%p)return red(scale(x,inv(int(a),d)),d);
    abort();
}
vector<M> A3;
vector<M> dirs(V u,int p){
    vector<M> out;
    for(auto const& B:p==3?A3:p==5?A5:A7)
        if(red(act(B,u),p)==V{})out.push_back(B);
    assert(out.size()==(p==5?scaled?6:1:2));return out;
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
        for(int t=0;t<2;t++)for(int u=0;u<8;u++){
            M G=I;
            if(t)swap(G[1],G[2]);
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
        S y{red(act(G,x.r),7),proj(act(G,x.u),d,3),proj(act(G,x.v),f,5)};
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
            if(scaled?v!=0:(!v||Q(z)%5))continue;
            for(int j=0;j<27;j++){
                V u{j%3,(j/3)%3,j/9};
                if(Q(u)%3==2)out.insert(canon({r,u,z},3,5).first);
            }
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
    int h=p==3?d/3:p==5?f/5:1;
    vector<pair<S,M>> E;
    for(int i=0;i<p;i++){
        S y=x;auto& a=y.get(p);
        for(int j=0;j<3;j++)a[j]+=h*i*w[j];
        y.r=red(y.r,7);
        if(p==5&&(red(y.v,5)==V{} || Q(y.v)%5))continue;
        auto [z,G]=canon(y,d,f);
        E.push_back({z,mul(G,B)});
    }
    return E;
}
Set raiseLevel(Set const& old,int d,int f,int p){
    int d1=p==3?d*p:d,f1=p==5?f*p:f;
    Set out;
    for(S s:old){
        V v=s.get(p);
        int i=0;while(v[i]%p==0)i++;
        assert(v[i]==1);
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


vector<M> masks[7][7][7];
void make_masks(){
    V w{1,2,3};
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
                if(dot(b,w)%7)continue;
                vector<int> a;
                for(int j=0;j<3;j++)for(int l=0;l<w[j];l++)a.push_back(b[j]);
                int c=294;
                for(int j=0;j<6;j++)for(int l=0;l<j;l++)c-=8*(a[j]*a[l]%7);
                if(c==-26)masks[r[0]][r[1]][r[2]].push_back(W);
            }
        }
    }
}
bool scan5(Region& P,M B,V r,V v,int f){
    for(auto s:masks[r[0]][r[1]][r[2]]){
        subtract(P,mul(s,B));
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
    if(d>1)for(auto A:dirs(u,3)){
        M H=mul(A,B);bool skip=true;for(auto v:H)if(red(v,3)!=V{})skip=false;
        if(!skip&&!scan(P,H,red(scale(act(A,r),5),7),divp(act(A,u),3),red(act(A,v),f),d/3,f))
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
            for(int p:scaled?vector<int>{3,7}:vector<int>{3,5,7}){
                if(!ok)break;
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
    vector<Cell>C;
    for(auto s:L){
        Region P=octants();bool ok=scan(P,I,s.r,s.u,s.v,d,f);assert(ok);
        int lo=C.size();for(auto& c:P)C.emplace_back(c);ids[s]={lo,int(C.size())};
    }
    cerr<<" cells "<<C.size()<<flush;
    vector<array<vector<int>,5>> E(C.size());
    for(auto& st:ids){
        S s=st.first;int k=0;
        for(int p:scaled?vector<int>{3,7}:vector<int>{3,5,7})for(auto& B:dirs(s.get(p),p)){
            for(auto& [z,T]:nexts(s,d,f,p,B)){
                auto it=ids.find(z);if(it==ids.end())continue;
                for(int a=st.second.first;a<st.second.second;a++){
                    Cell X(C[a],T,q);
                    for(int b=it->second.first;b<it->second.second;b++)
                        if(hit(X,C[b]))E[a][k].push_back(b);
                }
            }
            k++;
        }
        if(scaled)for(int a=st.second.first;a<st.second.second;a++)E[a][4].push_back(a);
    }
    vector<char> alive(C.size(),1);
    int k=0;
    for(;;){
        bool change=false;
        for(int i=0;i<int(C.size());i++)if(alive[i]){
            for(auto& row:E[i]){
                if(none_of(row.begin(),row.end(),[&](int j){return alive[j];})){
                    alive[i]=0;change=true;break;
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
    assert(argc==4);scaled=atoi(argv[1])==5;
    assert((scaled||atoi(argv[1])==1)&&atoi(argv[2])==-26);
    q=V{1,1,1};
    A3=rotations3;A5=rotations5;A7=rotations7;
    for(auto T:starts){
        for(int j=0;j<3;j++){
            assert(dot(T[j],T[j])==6/(j+1));
            assert(T[j][0]%2);
            for(int i=0;i<j;i++)assert(!dot(T[i],T[j]));
        }
    }
    K=5;initialize();make_masks();
    int d=3,f=5;
    Set L=start();
    for(char c:string(argv[3])){
        if(c=='n')L=narrow(L,d,f);
        else{
            if(c=='3'){
                L=raiseLevel(L,d,f,c-'0');
                if(c=='3')d*=3;else f*=5;
            }
            cerr<<d<<" "<<f<<" start "<<L.size();
            Set B;
            for(auto w:L){
                Region P=octants();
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
