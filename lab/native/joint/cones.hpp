#pragma once
// 根号 3、5、6、7 的构造证明共用的格点变换和球面方向裁剪。
// 每个计算目标单独编译成一个程序。判定全用整数，保留所有断言。
#ifdef NDEBUG
#error "Assertions are required for the proof."
#endif
#include <string>
#include <utility>
#include <tuple>
#include <map>
#include <numeric>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <set>
#include <vector>
#include <unordered_map>
#include <unordered_set>
using namespace std;
using Z=long long;
using V=array<Z,3>;
using M=array<V,3>;
using Big=__int128_t;
M I={V{1,0,0},V{0,1,0},V{0,0,1}};
Z safe(Big x){assert(x>-(Big(1)<<60)&&x<(Big(1)<<60));return Z(x);}
Z dot(V a,V b){
    Big n=0;for(int i=0;i<3;i++)n+=Big(a[i])*b[i];
    return safe(n);
}
V scale(V a,Z b){for(auto& x:a)x=safe(Big(x)*b);return a;}
V red(V v,int m){for(auto& x:v)x=(x%m+m)%m;return v;}
V act(M const& B,V v){return {dot(B[0],v),dot(B[1],v),dot(B[2],v)};}
M tr(M A){for(int i=0;i<3;i++)for(int j=0;j<i;j++)swap(A[i][j],A[j][i]);return A;}
M mul(M A,M B){B=tr(B);for(auto& v:A)v=act(B,v);return A;}
int inv(int p,int m){for(int i=0;i<=p;i++)if((i*m+1)%p==0)return (i*m+1)/p;abort();}
V divp(V v,int p){for(auto& x:v){assert(x%p==0);x/=p;}return v;}

// 顶点按截面边界的顺序排列，坐标表示从原点出发的本原射线。
struct Poly{
    vector<V> x;
};
Big gcd128(Big a,Big b){if(a<0)a=-a;if(b<0)b=-b;while(b){Big c=a%b;a=b;b=c;}return a;}
V crossing(V a,V b,Z u,Z v){
    Big x[3];Big g=0;
    for(int i=0;i<3;i++){x[i]=Big(abs(v))*a[i]+Big(abs(u))*b[i];g=gcd128(g,x[i]);}
    V out;
    for(int i=0;i<3;i++){x[i]/=g;assert(x[i]<100000000000LL&&x[i]>-100000000000LL);out[i]=Z(x[i]);}
    return out;
}
// 同时保留裁剪线两侧。只检查有内点的方向。
bool split(Poly const& P,V a,Poly& pos,Poly& neg){
    V x=P.x.back();Z u=dot(a,x);
    for(V y:P.x){
        Z v=dot(a,y);
        if((u<0&&v>0)||(u>0&&v<0)){
            V z=crossing(x,y,u,v);
            pos.x.push_back(z);neg.x.push_back(z);
        }
        if(v>=0)pos.x.push_back(y);
        if(v<=0)neg.x.push_back(y);
        x=y;u=v;
    }
    return pos.x.size()>=3;
}
using Region=vector<Poly>;
void subtract(Region& area,M const& B){
    Region out;
    for(auto& cell:area){
        bool keep=false;
        for(auto v:B){
            if(none_of(cell.x.begin(),cell.x.end(),[&](V x){return dot(v,x)>0;})){keep=true;break;}
        }
        if(!keep){
            Poly P=cell;
            Poly neg[3];
            for(int i=0;i<3;i++){
                Poly pos;
                if(!split(P,B[i],pos,neg[i])){keep=true;break;}
                P=move(pos);
            }
            if(!keep)for(auto& Q:neg)if(Q.x.size()>=3)out.push_back(move(Q));
        }
        if(keep)out.push_back(move(cell));
    }
    area=move(out);
}
// 这里只在所有成功条件对整体变号对称时把八个卦限折为四个。
Region octants(bool full=false){
    Region out;
    for(int k=0;k<(full?8:4);k++)out.push_back({{scale(I[0],k&4?-1:1),scale(I[1],k&1?-1:1),scale(I[2],k&2?-1:1)}});
    return out;
}

// q 指定三元二次型的对角系数。面法向量按逆转置传递，允许公共正倍数。
V crossSmall(V a,V b){
    Big w[3];
    for(int i=0;i<3;i++){
        int j=(i+1)%3,k=(i+2)%3;
        w[i]=Big(a[j])*b[k]-Big(a[k])*b[j];
    }
    Big g=gcd128(gcd128(w[0],w[1]),w[2]);
    assert(g);
    return {safe(w[0]/g),safe(w[1]/g),safe(w[2]/g)};
}
struct Cell{
    vector<V> poly,ns;
    Cell(Poly const& c):poly(c.x){
        V a=c.x.back();
        for(auto b:c.x){
            V r=crossSmall(a,b);
            for(auto x:c.x)if(dot(x,r)!=0){if(dot(x,r)<0)r=scale(r,-1);break;}
            ns.push_back(r);a=b;
        }
    }
    Cell(Cell const& c,M T,const V& q){
        for(auto v:c.poly)poly.push_back(act(T,v));
        for(auto v:c.ns){
            for(int j=0;j<3;j++)v[j]=safe(Big(v[j])*(3/q[j]));
            v=act(T,v);
            for(int j=0;j<3;j++)v[j]=safe(Big(v[j])*q[j]);
            ns.push_back(v);
        }
    }
};
int sides(Cell const& X,Cell const& Y,int s){
    for(auto v:X.ns){
        int a=0;
        for(auto r:Y.poly){
            Z z=dot(v,r);
            a|=(z>0?1:z<0?2:0);
            if((a&s)==s)break;
        }
        s&=a;if(!s)break;
    }
    return s;
}
bool hit(Cell const& X,Cell const& Y){return sides(Y,X,sides(X,Y,3));}
