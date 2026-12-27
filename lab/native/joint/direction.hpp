#pragma once
// 非零余数不能把反方向视为同一方向。先用八个卦限排除不相交的方向。
#include "cones.hpp"
unsigned orthmask(vector<V>const& v){
    unsigned char m=255;
    for(int j=0;j<3;j++){
        int s=0; for(auto x:v)s|=x[j]>0?1:x[j]<0?2:0;
        if(s==1)m&=array<unsigned,3>{0x55,0x33,0x0f}[j];
        if(s==2)m&=array<unsigned,3>{0xaa,0xcc,0xf0}[j];
    }
    return m;
}

struct OrientedCell: Cell{
    unsigned mask;
    OrientedCell(Poly const& c):Cell(c),mask(orthmask(poly)){}
    OrientedCell(OrientedCell const& c,M T,V const& q):Cell(c,T,q),mask(orthmask(poly)){}
};
bool hit(OrientedCell const& X,OrientedCell const& Y){
    return (X.mask&Y.mask)&&sides(Y,X,sides(X,Y,1));
}
