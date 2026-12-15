#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
#pragma pack(push,1)
struct Edge{uint32_t a,b;uint8_t d;int16_t p;};
struct Pair{uint32_t a,b;uint8_t d,relation;int16_t p;};
#pragma pack(pop)
struct Domain{uint32_t row,node;int pg;};
struct Link{uint32_t node;int16_t p;uint8_t d;};
int main(int argc,char**argv){
 if(argc!=5)return 1;int n=stoi(argv[4]);ifstream domainfile(argv[1]),edgefile(argv[2],ios::binary);ofstream out(argv[3],ios::binary);
 vector<Domain>domains;vector<vector<int>>context(n);Domain t;
 while(domainfile>>t.row>>t.node>>t.pg){context[t.node].push_back(domains.size());domains.push_back(t);}
 vector<vector<Link>>adj(n);Edge e;
 while(edgefile.read((char*)&e,sizeof(e))){if(context[e.a].empty()||context[e.b].empty())continue;adj[e.a].push_back({e.b,e.p,e.d});adj[e.b].push_back({e.a,e.p,e.d});}
 for(auto&v:adj)sort(v.begin(),v.end(),[](const Link&a,const Link&b){return a.d<b.d||(a.d==b.d&&(a.p<b.p||(a.p==b.p&&a.node<b.node)));});
 uint64_t count[5][2]={};
 for(auto&a:domains){
  bool done[5][2]={};
  auto take=[&](const Domain&b,int d,int penalty){if(a.row==b.row)return;int rel=a.pg!=b.pg;if(done[d][rel])return;Pair p{a.row,b.row,(uint8_t)d,(uint8_t)rel,(int16_t)penalty};out.write((char*)&p,sizeof(p));done[d][rel]=true;count[d][rel]++;};
  for(int k:context[a.node]){take(domains[k],0,0);if(done[0][0]&&done[0][1])break;}
  for(auto&b:adj[a.node]){if(done[b.d][0]&&done[b.d][1])continue;for(int k:context[b.node]){take(domains[k],b.d,b.p);if(done[b.d][0]&&done[b.d][1])break;}}
 }
 for(int d=0;d<=4;d++)cerr<<"Distance "<<d<<": within="<<count[d][0]<<" across="<<count[d][1]<<" directed anchor comparisons\n";
 return 0;
}
