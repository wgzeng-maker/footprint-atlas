#include <bits/stdc++.h>
using namespace std;
// Original target-restricted alignment used only for this retrospective dataset.
#ifndef MATE
#define MATE 150
#endif
static_assert(MATE==150 || MATE==100,"Expected the two mouse library types");
const int K=24,N=(1<<24),M=N-1;
uint64_t key[N];int loc[N];
char comp[256],code[256];string g[7];
uint64_t encode(const char *p){
 uint64_t k=1;
 for(int j=0;j<K;j++) k=(k<<2)|code[(int)p[j]];
 return k;
}
int findkey(uint64_t a){
 int h=(a*11400714819323198485ULL)>>40;
 while(key[h]&&key[h]!=a)h=(h+1)&M;return h;
}
void rc(string &s){
 reverse(s.begin(),s.end());for(char &c:s)c=comp[(int)c];
}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 string alpha="ACGTN";for(int i=0;i<5;i++){comp[(int)alpha[i]]="TGCAN"[i];code[(int)alpha[i]]="01213"[i]-48;}
 for(int i:{1,3,6}){
 ifstream in("chr"+to_string(i));getline(in,g[i]);}
 ifstream f("targets");string chrom;int a,b;
 while(f>>chrom>>a>>b){
 int i=chrom[3]-48;
 for(int sign:{1,-1}){
 string s=g[i].substr(a,b-a);if(sign<0)rc(s);
 for(int p=0;p+K<=s.size();p++){
 uint64_t k=encode(&s[p]);int h=findkey(k);
 int l=sign*(i*200000000+(sign>0?a+p:b-p-K));
 if(!key[h]){key[h]=k;loc[h]=l;}else if(loc[h]!=l)loc[h]=0;
 }}}
 string s;long row=0,total=0;
 while(getline(cin,s)){
 row++;if(s.size()!=2*MATE)continue;
 int hit[2]={};
 for(int mate=0;mate<2;mate++){
 if(mate==1&&!hit[0])break;
 char buf[MATE];const char *p=s.data();
 if(mate){for(int i=0;i<MATE;i++)buf[i]=comp[(int)s[2*MATE-1-i]];p=buf;}
 int prev=0,offset=-100;
 for(int j=5;j<=MATE-24;j+=24){
 int l=loc[findkey(encode(p+j))];if(l==0)continue;
 int start=l-j;
 if(start==prev){hit[mate]=start;break;}
 prev=start;offset=j;
 }}
 if(!hit[1]||hit[1]-hit[0]<-8||hit[1]-hit[0]>MATE+200)continue;
 cout<<row<<'\t'<<hit[0]<<'\t'<<hit[1]<<'\t'<<s<<'\n';total++;
 }
 cerr<<row<<" spots "<<total<<" matches\n";
}
