// 两种例外分子，列出任意余数和分差需要的最少重数和。
// 数组下标 h 非负，0 留给不需要例外的情况。未用预算约束。
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <vector>
using namespace std;

void bound(int d,int H,int goal){
    int cap=128;
    vector<vector<unsigned short>> E(d,vector<unsigned short>(H+1,cap+1));
    E[0][0]=0;
    int todo=d*(H+1)-1;

    for(int e=1;e<=cap&&todo>0;++e){
        // 第一种分子重数 v，第二种重数 u。u=0 表示单一种。
        for(int u=0;u*2<=e;++u){
            int v=e-u;
            for(int r=0;r<d;++r)for(int s=0;s<(u?d:1);++s){
                if(v==u&&r>s)continue;
                int j=(r*v+s*u)%d;
                int w=v*(v-1)*(r*r%d)+u*(u-1)*(s*s%d)+2*v*u*(r*s%d)+j*(d-j);
                auto* row=E[j].data();
                int minA=r?r:2*d,minB=s?s:2*d;
                int B=u*minB*(minB-d);
                for(int a=minA;;a+=d){
                    int z=w+v*a*(a-d)+B;
                    if(z>2*d*H)break;
                    assert(z%(2*d)==0);
                    int y=z/(2*d);
                    if(!u){
                        if(y>=0&&row[y]>e){row[y]=e;--todo;}
                        continue;
                    }
                    for(int step=u*minB;y<=H;y+=step,step+=u*d){
                        if(y>=0&&row[y]>e){row[y]=e;--todo;}
                    }
                }
            }
        }

    }
    assert(!todo);
    int mx=0,total=0;
    for(int j=0;j<d;++j){
        int best=*max_element(E[j].begin(),E[j].end());
        if(best>mx)mx=best;
        for(int h=0;h<=H;++h){
            if(E[j][h]>=128){
                assert(d==2 && j==0 && h==637939);
                ++total;
            }
        }
    }
    printf("d=%d  0<=h<=%d  max=%d  hits_at_128=%d\n",d,H,mx,total);
    assert(mx==goal && total==(d==2));
}

int main(){
    bound(1,1292900,31);
    bound(2,1000020,128);
    bound(3,775300,39);
    bound(5,419000,31);
    bound(6,268000,80);
    bound(7,129300,18);
}
