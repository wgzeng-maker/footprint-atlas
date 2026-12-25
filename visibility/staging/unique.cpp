#include <bits/stdc++.h>
using namespace std;
uint32_t word(ifstream& f){uint32_t x;f.read((char*)&x,4);return x;}
const int B=19;
uint64_t ht[1<<B];int n[1<<B];
int slot(uint64_t w){
 int id=w*11400714819323198485ULL>>(64-B);
 while(ht[id]&&ht[id]!=w)id=(id+1)&((1<<B)-1);
 return id;
}
int main(){
 string s;
 vector<pair<string,int>> words;
 while(cin>>s){
  uint64_t k=0;
  for(char b:s)k=(k<<2)|(b=='A'?2:b=='G'?3:0);
  if(k==0)continue;
  int i=slot(k);ht[i]=k;
  words.emplace_back(s,i);
 }
 ifstream f("mm10.2bit",ios::binary);
 assert(word(f)==0x1A412743);word(f);int m=word(f);word(f);
 vector<int> off;
 for(int i=0;i<m;i++){int len=f.get();f.seekg(len,ios::cur);off.push_back(word(f));}
 for(int p:off){
  f.seekg(p);int size=word(f),nn=word(f);vector<int> start(nn+1),len(nn);
  f.read((char*)start.data(),4*nn);f.read((char*)len.data(),4*nn);start[nn]=size;
  int u=word(f);f.seekg(8*u+4,ios::cur);
  vector<unsigned char>d((size+3)/4);f.read((char*)d.data(),d.size());assert(f);
  int from=0;
  for(int j=0;j<=nn;j++){
   uint64_t plus=0,minus=0;
   for(int i=from;i<start[j];i++){
    int b=(d[i/4]>>(6-(i&3)*2))&3;
    plus=((plus<<2)|(b>=2?b:0))&((1ULL<<48)-1);
    minus=(minus>>2)|(uint64_t(b<2?b+2:0)<<46);
    if(i>=from+23){
     if(plus){int h=slot(plus);if(ht[h])n[h]++;}
     if(minus){int h=slot(minus);if(ht[h])n[h]++;}
    }
   }
   if(j<nn)from=start[j]+len[j];
  }
 }
 for(auto &v:words)cout<<v.first<<' '<<n[v.second]<<'\n';
}
