// Exact fixed-length Hamming-radius search by the pigeonhole principle.
// r differences across r+1 disjoint position blocks leave an unchanged block.
// Hash collisions are checked explicitly; duplicate block hits are suppressed.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
struct Node {uint32_t id;string seq;};
struct Key {uint64_t hash;uint32_t row;};
#pragma pack(push,1)
struct Edge {uint32_t a,b;uint8_t distance;int16_t penalty2;};
#pragma pack(pop)
int main(int argc,char**argv){
 if(argc!=5){cerr<<"nodes.tsv edges.bin radius matrix.txt\n";return 1;}
 int radius=stoi(argv[3]);if(radius<1||radius>4)return 2;
 int score[256][256]={};ifstream matrix(argv[4]);char a,b;int val;while(matrix>>a>>b>>val)score[(int)a][(int)b]=val;
 ifstream input(argv[1]);ofstream output(argv[2],ios::binary),audit(string(argv[2])+".audit.tsv");
 audit<<"length\tnodes\tcandidates\tedges1\tedges2\tedges3\tedges4\n";
 vector<Node>nodes;string line;int current=-1;
 auto work=[&](){
  int L=current,n=nodes.size();if(n<2)return;
  int blocks=min(radius+1,L);vector<vector<int>>pos(blocks);
  // Balance positional entropy across blocks to avoid a conserved-stem index.
  vector<pair<double,int>>entropy;
  for(int p=0;p<L;p++){array<int,256>counts={};for(auto&x:nodes)counts[(unsigned char)x.seq[p]]++;double h=0;for(int c:counts)if(c){double f=(double)c/n;h-=f*log(f);}entropy.push_back({h,p});}
  sort(entropy.rbegin(),entropy.rend());vector<double>loads(blocks,0);
  for(auto [h,p]:entropy){int k=min_element(loads.begin(),loads.end())-loads.begin();pos[k].push_back(p);loads[k]+=h+1e-9;}
  for(auto&ps:pos)sort(ps.begin(),ps.end());
  auto equalblock=[&](int i,int j,int k){for(int p:pos[k])if(nodes[i].seq[p]!=nodes[j].seq[p])return false;return true;};
  uint64_t candidates=0;array<uint64_t,5>edges={};
  auto check=[&](int i,int j){candidates++;int d=0,penalty=0;auto&s=nodes[i].seq;auto&t=nodes[j].seq;for(int p=0;p<L;p++)if(s[p]!=t[p]){if(++d>radius)return;int x=(unsigned char)s[p],y=(unsigned char)t[p];penalty+=score[x][x]+score[y][y]-2*score[x][y];}if(!d)return;Edge e{min(nodes[i].id,nodes[j].id),max(nodes[i].id,nodes[j].id),(uint8_t)d,(int16_t)penalty};output.write((char*)&e,sizeof(e));edges[d]++;};
  if(L<=radius){for(int i=0;i<n;i++)for(int j=0;j<i;j++)check(i,j);}
  else for(int k=0;k<blocks;k++){
   vector<Key>keys;keys.reserve(n);
   for(int i=0;i<n;i++){uint64_t h=1469598103934665603ULL;for(int p:pos[k]){h^=(unsigned char)nodes[i].seq[p];h*=1099511628211ULL;}keys.push_back({h,(uint32_t)i});}
   sort(keys.begin(),keys.end(),[](const Key&a,const Key&b){return a.hash<b.hash||(a.hash==b.hash&&a.row<b.row);});
   for(size_t start=0;start<keys.size();){size_t end=start+1;while(end<keys.size()&&keys[end].hash==keys[start].hash)end++;
    for(size_t x=start;x<end;x++)for(size_t y=start;y<x;y++){int i=keys[x].row,j=keys[y].row;if(!equalblock(i,j,k))continue;bool earlier=false;for(int z=0;z<k;z++)if(equalblock(i,j,z)){earlier=true;break;}if(!earlier)check(i,j);}
    start=end;
   }
  }
  audit<<L<<'\t'<<n<<'\t'<<candidates;for(int k=1;k<=4;k++)audit<<'\t'<<edges[k];audit<<'\n';audit.flush();output.flush();cerr<<"Length "<<L<<": "<<n<<" CDR3s, "<<candidates<<" candidate pairs, "<<accumulate(edges.begin(),edges.end(),uint64_t(0))<<" neighbours\n";
 };
 while(getline(input,line)){istringstream row(line);uint32_t id;string seq;row>>id>>seq;if(seq.empty())continue;int L=seq.size();if(current!=-1&&L!=current){work();nodes.clear();}current=L;nodes.push_back({id,seq});}
 work();if(!output)return 3;return 0;
}
