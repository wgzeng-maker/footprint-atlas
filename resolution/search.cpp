// Ordered pilot search only. Read one relative position and two 16-bit masks
// per column. No later rows, sequence strings, read identifiers or file paths.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

using Count = std::int64_t;
using Mask = std::uint32_t;
using Cells = std::array<int, 8>;
using Sites = std::array<int, 3>;

struct Terms {
    double log_count;
    double reciprocal;
};

struct Lookup {
    Terms pair[17][17];
    Lookup() {
        for (int i = 0; i <= 16; ++i)
            for (int j = 0; j <= 16; ++j)
                pair[i][j] = {std::log((i + 0.5) * (j + 0.5)),
                              1.0 / (i + 0.5) + 1.0 / (j + 0.5)};
    }
    Terms summarize(const Cells &h) const {
        const Terms a = pair[h[0]][h[3]], b = pair[h[5]][h[6]];
        const Terms c = pair[h[1]][h[2]], d = pair[h[4]][h[7]];
        return {(c.log_count + d.log_count) - (a.log_count + b.log_count),
                (a.reciprocal + b.reciprocal) + (c.reciprocal + d.reciprocal)};
    }
};

struct Pick {
    Count priority = -1;
    Count rank = -1;
    Sites sites = {-1, -1, -1};
    void take(Count value, Count score, Sites indices) {
        if (value > priority || (value == priority && score > rank)) {
            priority = value;
            rank = score;
            sites = indices;
        }
    }
};

struct Band {
    Count total = 0;
    Count populated = 0;
    Count variable = 0;
    Pick peak, balanced, center;
    void record(const Cells &x, const Cells &y, Sites sites, int distance,
                const Lookup &lookup) {
        const Terms a = lookup.summarize(x), b = lookup.summarize(y);
        const double score = std::abs(b.log_count - a.log_count) /
                             std::sqrt(a.reciprocal + b.reciprocal);
        const Count rank = static_cast<Count>(score * 1e9 + 0.5);
        int least = x[0] + y[0];
        for (int i = 1; i < 8; ++i)
            least = std::min(least, x[i] + y[i]);
        const bool up = x[1] && x[2] && x[4] && x[7] && y[0] && y[3] && y[5] && y[6];
        const bool down = y[1] && y[2] && y[4] && y[7] && x[0] && x[3] && x[5] && x[6];
        ++total;
        populated += least > 0;
        variable += up || down;
        peak.take(0, rank, sites);
        balanced.take(least, rank, sites);
        // No use of call values, even for ties.
        center.take(4096 - distance, 0, sites);
    }
    void write() const {
        std::cout << total << ' ' << populated << ' ' << variable;
        for (auto &v : {peak, balanced, center}) {
            for (int site : v.sites)
                std::cout << ' ' << site;
            std::cout << ' ' << v.priority << ' ' << v.rank;
        }
        std::cout << '\n';
    }
};

inline int pop(Mask bits) {
    return __builtin_popcount(bits);
}

int main() {
    const Lookup table;
    std::ios::sync_with_stdio(false);
    int n;
    while (std::cin >> n) {
        if (n < 3 || n > 1024)
            return 2;
        std::vector<int> pos(n);
        std::vector<Mask> masks(n);
        for (int i = 0; i < n; ++i) {
            Mask first, second;
            if (!(std::cin >> pos[i] >> first >> second) || first > 65535 ||
                second > 65535 || pos[i] < -512 || pos[i] >= 512 ||
                (i && pos[i-1] >= pos[i]))
                return 3;
            masks[i] = first | (second << 16);
        }
        Band bands[2];
        for (int i = 0; i < n - 2; ++i) {
            const Mask s = masks[i];
            const int left = std::abs(pos[i] + 150);
            for (int j = i + 1; j < n - 1; ++j) {
                const Mask u = masks[j];
                const Mask pair[4] = {~s & ~u, ~s & u, s & ~u, s & u};
                int a[4], b[4];
                for (int h = 0; h < 4; ++h) {
                    a[h] = pop(pair[h] & 65535);
                    b[h] = pop(pair[h] >> 16);
                }
                const int base = left + std::abs(pos[j]);
                const bool far = pos[j] - pos[i] >= 50;
                for (int k = j + 1; k < n; ++k) {
                    Cells x, y;
                    for (int h = 0; h < 4; ++h) {
                        const Mask v = pair[h] & masks[k];
                        const int p = pop(v & 65535), q = pop(v >> 16);
                        x[2*h] = a[h] - p;
                        y[2*h] = b[h] - q;
                        x[2*h+1] = p;
                        y[2*h+1] = q;
                    }
                    const int band = far && pos[k]-pos[j] >= 50 ? 0 : 1;
                    bands[band].record(x, y, {i,j,k}, base + std::abs(pos[k]-150), table);
                }
            }
        }
        for (const auto &band : bands)
            band.write();
        std::cout.flush();
    }
    return std::cin.eof() ? 0 : 4;
}
