#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
vector<vector<string>> read(const char* p){ifstream f(p);string line,cell;vector<vector<string>>r;while(getline(f,line)){stringstream s(line);vector<string>x;while(getline(s,cell,'\t'))x.push_back(cell);r.push_back(x);}return r;}
int dist(const string&a,const string&b,int bound){int n=a.size(),m=b.size();if(abs(n-m)>bound)return bound+1;int inf=bound+1;vector<int>p(m+1,inf),q(m+1,inf);for(int j=0;j<=min(m,bound);j++)p[j]=j;for(int i=1;i<=n;i++){fill(q.begin(),q.end(),inf);if(i<=bound)q[0]=i;int low=max(1,i-bound),high=min(m,i+bound),v=q[0];for(int j=low;j<=high;j++){q[j]=min({p[j]+1,q[j-1]+1,p[j-1]+int(a[i-1]!=b[j-1])});v=min(v,q[j]);}if(v>bound)return inf;p.swap(q);}return p[m];}
int main(int argc,char**argv){if(argc!=4)return 2;auto qs=read(argv[1]),ts=read(argv[2]);ofstream out(argv[3]);out<<"id\tfield\tpool_row\tdistance\tsimilarity\n";for(auto&q:qs){for(int col=1;col<=2;col++){double best=-1;int bid=-1,bd=-1;vector<int>order(ts.size());iota(order.begin(),order.end(),0);stable_sort(order.begin(),order.end(),[&](int a,int b){return abs(int(q[col].size())-int(ts[a][col].size()))<abs(int(q[col].size())-int(ts[b][col].size()));});for(int k:order){int den=max(q[col].size(),ts[k][col].size());int bound=best<0?den:int(floor((1-best)*den+1e-8));int d=dist(q[col],ts[k][col],bound);if(d>bound)continue;double sim=1.-double(d)/den;if(sim>best+1e-12){best=sim;bid=k;bd=d;}if(best==1)break;}out<<q[0]<<'\t'<<(col==1?"domain":"cdr3")<<'\t'<<ts[bid][0]<<'\t'<<bd<<'\t';out.precision(12);out<<best<<'\n';}out.flush();}return 0;}
