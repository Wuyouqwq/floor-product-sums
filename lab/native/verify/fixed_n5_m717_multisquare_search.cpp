#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

static int isqrt_int(long long n){int s=std::sqrt((long double)n);while(1LL*(s+1)*(s+1)<=n)++s;while(1LL*s*s>n)--s;return s;}
int main(int argc,char**argv){if(argc!=6)return 2;int B=std::stoi(argv[1]);int target=std::stoi(argv[2]);long double upper_num=std::stold(argv[3]),upper_den=std::stold(argv[4]);long double upper=upper_num/upper_den;std::string outp=argv[5];
 int best=-1,ba=0,bb=0,bc=0;long double bestcost=1e100L;long long checked=0;
 for(int a=1;a<=B;++a)for(int b=1;b<=B;++b)for(int c=b;c<=B;++c){
  int sc=3*a+3*isqrt_int(1LL*a*b)+3*isqrt_int(1LL*a*c)+isqrt_int(1LL*b*c);
  if(sc<target)continue;++checked;
  long double T=3*sqrtl((long double)a)+sqrtl((long double)b)+sqrtl((long double)c),cs=T*T;
  if(cs<bestcost){bestcost=cs;best=sc;ba=a;bb=b;bc=c;}
 }
 int best221=-1,b2a=0,b2b=0,b2c=0;long double bestcost221=1e100L;long long checked221=0;
 for(int a=1;a<=B;++a)for(int b=a;b<=B;++b)for(int c=1;c<=B;++c){
  int sc=a+b+4*isqrt_int(1LL*a*b)+2*isqrt_int(1LL*a*c)+2*isqrt_int(1LL*b*c);
  if(sc<target)continue;++checked221;
  long double T=2*sqrtl((long double)a)+2*sqrtl((long double)b)+sqrtl((long double)c),cs=T*T;
  if(cs<bestcost221){bestcost221=cs;best221=sc;b2a=a;b2b=b;b2c=c;}
 }
 std::ofstream o(outp);o<<"{\n  \"target\": "<<target<<",\n  \"upper_cost_square\": \""<<(long long)upper_num<<"/"<<(long long)upper_den<<"\",\n  \"range_abc\": [1, "<<B<<"],\n  \"shape_311\": \"(sqrt(a),sqrt(a),sqrt(a),sqrt(b),sqrt(c))\",\n  \"shape_311_score_ge_target_triples_checked\": "<<checked<<",\n  \"shape_311_best_score\": "<<best<<",\n  \"shape_311_best_a_b_c\": ["<<ba<<", "<<bb<<", "<<bc<<"],\n  \"shape_311_best_cost_square_float\": "<<(double)bestcost<<",\n  \"shape_311_found_below_upper\": "<<(bestcost<upper?"true":"false")<<",\n  \"shape_221\": \"(sqrt(a),sqrt(a),sqrt(b),sqrt(b),sqrt(c))\",\n  \"shape_221_score_ge_target_triples_checked\": "<<checked221<<",\n  \"shape_221_best_score\": "<<best221<<",\n  \"shape_221_best_a_b_c\": ["<<b2a<<", "<<b2b<<", "<<b2c<<"],\n  \"shape_221_best_cost_square_float\": "<<(double)bestcost221<<",\n  \"shape_221_found_below_upper\": "<<(bestcost221<upper?"true":"false")<<"\n}\n";
 std::cout<<"best311 score="<<best<<" abc="<<ba<<","<<bb<<","<<bc<<" cost2="<<(double)bestcost<<" checked="<<checked<<"\n";
 std::cout<<"best221 score="<<best221<<" abc="<<b2a<<","<<b2b<<","<<b2c<<" cost2="<<(double)bestcost221<<" checked="<<checked221<<"\n";
}
