// Whole-chromosome Hamming-distance-one check for the two DNase read lengths.
// Send a list of 20/36-base queries, then one uppercase chromosome per line.
// A query must have either its first or its last ten bases intact. Test each
// candidate once, including when both endpoint words agree.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

namespace {
constexpr int K=10;
constexpr int words=1<<(2*K);
struct Hit {int id, shift, next;};
std::array<int,words> first;
std::vector<Hit> hits;
std::vector<std::string> queries;
std::vector<unsigned> total;
std::array<int,256> digits;

int word(const std::string& s, int start) {
    int n=0;
    for (int i=0; i<K; i++) n=n*4+digits[(unsigned char)s[start+i]];
    return n;
}
void insert(const std::string& s) {
    int id=queries.size();
    queries.push_back(s);
    for(int shift:{0,int(s.size())-K}){
        int w=word(s,shift);
        hits.push_back({id,shift,first[w]});
        first[w]=int(hits.size())-1;
    }
}

void scan(const std::string& ref) {
    int run=0,w=0;
    const int n=ref.length();
    for(int i=0;i<n;i++){
        int digit=digits[(unsigned char)ref[i]];
        if(digit<0){run=0;w=0;continue;}
        run++;
        w=((w<<2)|digit)&(words-1);
        if(run<K) continue;
        for(int k=first[w];k>=0;k=hits[k].next){
            const Hit& h=hits[k];
            auto& c=total[h.id/2];
            if(c>=2) continue;
            const std::string& s=queries[h.id];
            int start=i-K+1-h.shift, size=s.size();
            if(start<0 || start+size>n) continue;
            int bad=0;
            // If the prefix was exact, that hit was already tested.
            if(h.shift && ref.compare(start,K,s,0,K)==0) continue;
            int end=h.shift ? size-K : size;
            for(int j=h.shift ? 0 : K;j<end && bad<2;j++){
                unsigned char b=ref[start+j];
                if (digits[b]<0) bad=2;
                else bad+=b!=s[j];
            }
            if (bad<=1) ++c;
        }
    }
}
} // namespace

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    first.fill(-1);
    digits.fill(-1);
    for(int j=0;j<4;j++) digits[(unsigned char)"ACGT"[j]]=j;
    int n;
    if(!(std::cin>>n) || n<1 || n>1000000) return 1;
    total.resize(n,0);
    for(int i=0;i<n;i++){
        std::string s;
        if(!(std::cin>>s) || (s.size()!=20 && s.size()!=36) ||
           s.find_first_not_of("ACGT")!=std::string::npos) return 2;
        insert(s);
        std::reverse(s.begin(),s.end());
        for(char& x:s)x="TGCA"[digits[(unsigned char)x]];
        insert(s);
    }
    int chromosomes=0;
    std::string sequence;
    while(std::cin>>sequence) {
        if(sequence.size()>1000000000) return 3;
        scan(sequence);
        ++chromosomes;
    }
    if(!chromosomes || !std::cin.eof()) return 4;
    for(auto n:total)std::cout<<n<<'\n';
    return 0;
}
