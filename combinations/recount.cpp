// Independent check on the first 64 predictions. Read columns as bit sets.
// No fitted model and no Python search code. The weighted count +WT -A -B
// is formed separately for every cell, including all complementary triples.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

using Mask = std::uint64_t;
using Calls = std::vector<Mask>;
using Four = std::array<int,4>;

struct Leader {
    long long eligible=0, ties=0;
    int deficit=-1, i=-1, j=-1, k=-1;
    void consider(int value,int a,int b=-1,int c=-1) {
        ++eligible;
        if (value>deficit) {
            deficit=value; ties=0;
            i=a; j=b; k=c;
        }
        if (value==deficit) ++ties;
    }
    void print() const {
        std::cout << eligible << ' ' << ties << ' ' << std::max(deficit,0)
                  << ' ' << i << ' ' << j << ' ' << k << ' ';
    }
};

inline Four cells(Mask a,Mask b) {
    return {__builtin_popcountll(~a & ~b),__builtin_popcountll(~a & b),
            __builtin_popcountll(a & ~b),__builtin_popcountll(a & b)};
}

inline int shortfall(Four p,Four a,Four b) {
    int answer=0;
    for (int c=0;c<4;c++) answer+=std::max(0,p[c]-a[c]-b[c]);
    return answer;
}

void check(const Calls& p,const Calls& a,const Calls& b) {
    int n=static_cast<int>(p.size());
    Leader site,pair,triple;
    std::vector<unsigned char> ok(n*n);
    for (int i=0;i<n;i++) {
        site.consider(shortfall(cells(p[i],0),cells(a[i],0),cells(b[i],0)),i);
        for (int j=i+1;j<n;j++) {
            int score=shortfall(cells(p[i],p[j]),cells(a[i],a[j]),cells(b[i],b[j]));
            ok[i*n+j]=(score==0);
            pair.consider(score,i,j);
        }
    }
    for (int i=0;i<n;i++) {
        for (int j=i+1;j<n;j++) {
            if (!ok[i*n+j]) continue;
            Mask u=p[i]^p[j],v=a[i]^a[j],w=b[i]^b[j];
            for (int k=j+1;k<n;k++) {
                if (!ok[i*n+k] || !ok[j*n+k]) continue;
                // Label each individual molecule directly by its two
                // disagreements with i. No marginal inequalities here.
                int score=shortfall(cells(u,p[i]^p[k]),cells(v,a[i]^a[k]),cells(w,b[i]^b[k]));
                triple.consider(score,i,j,k);
            }
        }
    }
    site.print(); pair.print(); triple.print(); std::cout << '\n';
}

int main() {
    std::ios_base::sync_with_stdio(false);
    int n,m,count;
    while (std::cin >> n >> m >> count) {
        if (n<1 || n>256 || m<3 || m>128 || count<1 || count>10000) return 1;
        std::vector<Calls> calls(m,Calls(n));
        for (auto& v:calls) for (auto& x:v) if (!(std::cin>>x)) return 1;
        for (int c=0;c<count;c++) {
            int i,j;
            if (!(std::cin>>i>>j) || i<1 || i>=j || j>=m) return 1;
            check(calls[0],calls[i],calls[j]);
        }
    }
    return !std::cin.eof();
}
