// d=7，j=3,4 的加权三平方。用三个局部方向筛选。C++17，使用有符号 128 位整数。
#include "cones.hpp"
#include "direction.hpp"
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
        for(auto& H:canonical[y.r[0]][y.r[1]][y.r[2]]){
            if(proj(act(H,y.u),d,2)!=z.u||proj(act(H,y.v),f,5)!=z.v)continue;
            E.push_back({z,mul(H,B)});
        }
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
            if(dot(t,q)%7!=3)continue;
            vector<int> b;
            for(int j=0;j<3;j++)for(int a=0;a<q[j];a++)b.push_back(t[j]);
            int c=49*int(b.size())-48;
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

Set trim(Set const& L,int d,int f){
    Set now=L;
    for(;;){
        Set out;
        for(S s:now){
            bool ok=true;
            for(int p:{2,5,7}){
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
    vector<OrientedCell>C;
    for(auto s:L){
        Region P=octants(true);bool ok=scan(P,I,s.r,s.u,s.v,d,f);assert(ok);
        int lo=C.size();for(auto& c:P)C.emplace_back(c);ids[s]={lo,int(C.size())};
    }
    cerr<<" cells "<<C.size()<<flush;
    vector<array<vector<int>,6>> E(C.size());
    for(auto& st:ids){
        S s=st.first;int k=0;
        for(int p:{2,5,7})for(auto& B:dirs(s.get(p),p)){
            for(auto& [z,T]:nexts(s,d,f,p,B)){
                auto it=ids.find(z);if(it==ids.end())continue;
                for(int a=st.second.first;a<st.second.second;a++){
                    OrientedCell X(C[a],T,q);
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
            for(int p=0;p<6;p+=2)for(int q=0;q<6;q+=2)if(p!=q){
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
    bool a=atoi(argv[1])==113;
    q=a?V{1,1,3}:V{1,3,3};
    A5=a?moves_113[0]:moves_133[0];
    A7=a?moves_113[1]:moves_133[1];
    K=atoi(argv[2]);initialize();make_masks();
    vector<M> A2;
    for(int t=0;t<2;t++)for(auto y:{V{1,1,1},V{1,1,3}})A2.push_back(flip(y,t));
    if(!a){A2.clear();for(int t=0;t<2;t++)for(auto y:{V{1,1,1},V{3,1,1}})A2.push_back(flip(y,t));}
    auto& syms=canonical[0][0][0];
    // 核验异素数分母的换序恒等式。矩阵按左乘规范化。
    for(const auto& P:{A2,A5,A7})for(const auto& R:{A2,A5,A7})if(P.size()!=R.size()){
        set<M> products;
        for(auto B:P)for(auto A:R)for(auto G:syms)products.insert(mul(G,mul(B,A)));
        for(auto B:P)for(auto A:R)for(auto G:syms)assert(products.count(mul(A,mul(G,B))));
    }
    int d=4,f=5;
    Set L=start();
    for(char c:string(argv[3])){
        if(L.size()>12000&&(c=='2'||c=='5')&&d*f>=200)return 3;
        if(c=='n')L=narrow(L,d,f);
        else{
            if(c=='2'||c=='5'){
                L=raiseLevel(L,d,f,c-'0');
                if(c=='2')d*=2;else f*=5;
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
