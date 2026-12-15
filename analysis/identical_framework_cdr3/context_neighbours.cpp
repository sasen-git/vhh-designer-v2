#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
struct Row{uint32_t id,fw;std::string c1,c2;};
struct Score{int distance,penalty2;};
int matrixAA[20][20],lookup[256];
Score compare(const std::string&a,const std::string&b){
 if(a.size()>250||b.size()>250)throw std::runtime_error("Loop exceeds audited DP bound");
 int pd[256],ps[256],cd[256],cs[256];int self=0;
 for(char x:a){if(lookup[(unsigned char)x]<0)throw std::runtime_error("Unknown AA");self+=matrixAA[lookup[(unsigned char)x]][lookup[(unsigned char)x]];}
 for(char x:b){if(lookup[(unsigned char)x]<0)throw std::runtime_error("Unknown AA");self+=matrixAA[lookup[(unsigned char)x]][lookup[(unsigned char)x]];}
 for(size_t j=0;j<=b.size();j++){pd[j]=j;ps[j]=-6*j;}
 for(size_t i=1;i<=a.size();i++){
  cd[0]=i;cs[0]=-6*i;
  for(size_t j=1;j<=b.size();j++){
   int d=pd[j-1]+(a[i-1]!=b[j-1]),s=ps[j-1]+matrixAA[lookup[(unsigned char)a[i-1]]][lookup[(unsigned char)b[j-1]]];
   auto choose=[&](int dd,int ss){if(dd<d||(dd==d&&ss>s)){d=dd;s=ss;}};
   choose(pd[j]+1,ps[j]-6);choose(cd[j-1]+1,cs[j-1]-6);cd[j]=d;cs[j]=s;
  }
  std::copy(cd,cd+b.size()+1,pd);std::copy(cs,cs+b.size()+1,ps);
 }
 return {pd[b.size()],self-2*ps[b.size()]};
}
void write_edge(std::ofstream&f,uint32_t a,uint32_t b,Score s){uint16_t d=s.distance;int16_t p=s.penalty2;if(a>b)std::swap(a,b);f.write((char*)&a,4);f.write((char*)&b,4);f.write((char*)&d,2);f.write((char*)&p,2);}
int main(int argc,char**argv){
 if(argc!=5){std::cerr<<"input.tsv blosum.txt output_cdr2.bin output_cdr1.bin\n";return 2;}
 std::fill(lookup,lookup+256,-1);std::string AA="ACDEFGHIKLMNPQRSTVWY";for(size_t i=0;i<AA.size();i++)lookup[(unsigned char)AA[i]]=i;
 std::ifstream bm(argv[2]);for(auto&r:matrixAA)for(auto&x:r)bm>>x;if(!bm)throw std::runtime_error("Invalid BLOSUM matrix");
 std::ifstream in(argv[1]);std::vector<Row>rows;rows.reserve(5500000);std::string line;
 while(std::getline(in,line)){std::istringstream s(line);Row r;s>>r.id>>r.fw>>r.c1>>r.c2;if(!s)throw std::runtime_error("Invalid context row");rows.push_back(std::move(r));}
 std::vector<uint32_t>order(rows.size());std::iota(order.begin(),order.end(),0);std::cerr<<rows.size()<<" contexts loaded\n";
 for(int direction=0;direction<2;direction++){
  auto fixed=[&](const Row&r)->const std::string&{return direction==0?r.c2:r.c1;};auto variable=[&](const Row&r)->const std::string&{return direction==0?r.c1:r.c2;};
  std::sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b){if(rows[a].fw!=rows[b].fw)return rows[a].fw<rows[b].fw;if(fixed(rows[a])!=fixed(rows[b]))return fixed(rows[a])<fixed(rows[b]);return rows[a].id<rows[b].id;});
  std::ofstream out(argv[3+direction],std::ios::binary);uint64_t edges=0,groups=0;
  for(size_t start=0;start<order.size();){size_t end=start+1;while(end<order.size()&&rows[order[end]].fw==rows[order[start]].fw&&fixed(rows[order[end]])==fixed(rows[order[start]]))end++;
   if(end-start>1){groups++;for(size_t i=start;i<end;i++)for(size_t j=start;j<i;j++){const auto&a=rows[order[i]];const auto&b=rows[order[j]];write_edge(out,a.id,b.id,compare(variable(a),variable(b)));edges++;}}
   start=end;
  }
  std::cerr<<"direction "<<direction<<": "<<edges<<" edges in "<<groups<<" bins\n";
 }
}
