// Greedy centre buckets with bounded radius: no connected-component chaining.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
#pragma pack(push,1)
struct Edge{uint32_t a,b;uint8_t d;int16_t p;};
struct Member{uint32_t centre;uint8_t d;int16_t p;};
#pragma pack(pop)
struct Link{uint32_t node;int16_t p;uint8_t d;};
int main(int argc,char**argv){
 if(argc!=4)return 1;ifstream in(argv[1],ios::binary),weights(argv[2]);vector<uint32_t>support;uint32_t value;while(weights>>value)support.push_back(value);size_t n=support.size();
 vector<uint64_t>offset(n+1,0);Edge e;uint64_t E=0;while(in.read((char*)&e,sizeof(e))){if(e.a>=n||e.b>=n)return 2;offset[e.a+1]++;offset[e.b+1]++;E++;}
 partial_sum(offset.begin(),offset.end(),offset.begin());vector<uint64_t>cursor=offset;vector<Link>adj(offset.back());in.clear();in.seekg(0);
 while(in.read((char*)&e,sizeof(e))){adj[cursor[e.a]++]={e.b,e.p,e.d};adj[cursor[e.b]++]={e.a,e.p,e.d};}
 vector<uint32_t>order(n);iota(order.begin(),order.end(),0);sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b){return support[a]>support[b]||(support[a]==support[b]&&a<b);});
 for(int radius=1;radius<=2;radius++){
  vector<Member>m(n,{UINT32_MAX,255,0});uint64_t centres=0;
  for(uint32_t id:order){if(m[id].centre!=UINT32_MAX)continue;m[id]={id,0,0};centres++;vector<Link>candidates;
   for(uint64_t k=offset[id];k<offset[id+1];k++)if(adj[k].d<=radius&&m[adj[k].node].centre==UINT32_MAX)candidates.push_back(adj[k]);
   sort(candidates.begin(),candidates.end(),[](const Link&a,const Link&b){return a.d<b.d||(a.d==b.d&&(a.p<b.p||(a.p==b.p&&a.node<b.node)));});
   for(auto&x:candidates)m[x.node]={id,x.d,x.p};
  }
  ofstream out(string(argv[3])+to_string(radius)+".bin",ios::binary);out.write((char*)m.data(),m.size()*sizeof(Member));cerr<<"Radius "<<radius<<": "<<centres<<" bounded-centre buckets from "<<n<<" nodes and "<<E<<" edges\n";
 }
 return 0;
}
