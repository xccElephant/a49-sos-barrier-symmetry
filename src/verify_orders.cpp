// Independent exact rank-25 local-product order sieve. Compile and run:
// c++ -O3 -std=c++17 -Wall -Wextra src/verify_orders.cpp -o orders
// ./orders
// No solver, external inputs, or floating point. See the paper for the
// finite cutoff, the support-four order-three case, and group consequences.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using Weight = std::array<int, 7>;
using Bits = std::bitset<128>;
using Rank = std::vector<int>;

void check(bool ok) {
    if (!ok)
        throw std::runtime_error("order verification failed");
}
int dot(const Weight &b, int x) {
    int t = 0;
    for (int j = 0; j < 7; j++)
        if (x & (1 << j))
            t += b[j];
    return t;
}
int l1(const Weight &b) { return std::accumulate(b.begin(), b.end(), 0); }
int sq(const Weight &b) { return std::inner_product(b.begin(), b.end(), b.begin(), 0); }

// All short integer normals in {-2,-1,0,1,2}^7 with squared norm 1..11.
// The common centered mean is strictly between -1 and 1.
std::vector<Bits> normals;
void norm_gen(Weight b, int j) {
    if (sq(b) > 11)
        return;
    if (j == 7) {
        if (!sq(b))
            return;
        Bits f;
        for (int x = 0; x < 128; x++)
            if (2 * dot(b, x) >= l1(b))
                f.set(x);
        normals.push_back(f);
        return;
    }
    for (int v = -2; v <= 2; v++) {
        b[j] = v;
        norm_gen(b, j + 1);
    }
}

struct Signature {
    int q, h;
    Weight a;
    std::vector<Bits> fibres;
    std::vector<std::array<int, 3>> edges;
    Rank upper, r;
    std::vector<Rank> feasible;
    Signature(Weight a_, int h_, int q_) : q(q_), h(h_), a(a_), fibres(q), upper(q), r(q) {
        for (int x = 0; x < 128; ++x)
            fibres[dot(a, x) % q].set(x);
        for (int j = 0; j < q; ++j) {
            upper[j] = int(fibres[j].count()) / (h < 7 ? 4 : 2);
            for (auto &m : normals) {
                upper[j] = std::min(upper[j], int((fibres[j] & m).count()));
                if (!upper[j])
                    break;
            }
        }
        for (int i = 0; i < h; i++) {
            Rank room(q, 0);
            for (int x = 0; x < 128; x++)
                if (!(x & (1 << i)))
                    room[dot(a, x) % q]++;
            for (int j = 0; j < q; j++)
                edges.push_back({j, (j + a[i]) % q, room[j]});
        }
    }
    void profiles(int t = 0, int left = 25) {
        if (t == q) {
            if (!left)
                feasible.push_back(r);
            return;
        }
        int rem = std::accumulate(upper.begin() + t + 1, upper.end(), 0);
        for (int k = std::max(0, left - rem); k <= std::min(upper[t], left); ++k) {
            r[t] = k;
            bool ok = true;
            for (auto e : edges)
                if (r[e[0]] + r[e[1]] > e[2]) {
                    ok = false;
                    break;
                }
            if (ok)
                profiles(t + 1, left - k);
            r[t] = 0;
        }
    }
    std::vector<std::pair<int, int>> runs;
    // For a fixed multiset of coefficients per equal-phase class, the
    // sector quantiles do not change under within-class permutations.
    // The scalar is linear in b; average over those permutations. Then
    // only the group sums of b matter on the scalar side.
    using Intervals = std::vector<std::pair<int, int>>;
    std::map<Weight, Intervals> intervals;
    void impose(const Weight &b) {
        Weight key{};
        int64_t metric = 0;
        for (auto [j, k] : runs) {
            int s = std::accumulate(b.begin() + j, b.begin() + k, 0);
            key[j] = s;
            metric += int64_t(s) * s * (420 / (k - j));
        }
        auto &ranges = intervals[key];
        if (ranges.empty())
            ranges.assign(feasible.size(), {-100, 100});
        std::vector<Rank> eig(q);
        int total = l1(b);
        for (int x = 0; x < 128; x++)
            eig[dot(a, x) % q].push_back(2 * dot(b, x) - total);
        for (auto &v : eig)
            std::sort(v.begin(), v.end());
        for (size_t i = 0; i < feasible.size(); i++) {
            auto &[lo, hi] = ranges[i];
            for (int j = 0; j < q; j++) {
                int d = feasible[i][j];
                if (!d)
                    continue;
                const auto &v = eig[j];
                check(2 * d <= int(v.size()));
                lo = std::max(lo, v[d - 1]);
                hi = std::min(hi, v[v.size() - d]);
            }
            int z = std::max({0, lo, -hi});
            if (lo > hi || 59LL * 420 * z * z > 5LL * metric)
                valid[i] = false;
        }
    }
    std::vector<bool> valid;
    void group_gen(Weight b, int i) {
        if (std::find(valid.begin(), valid.end(), true) == valid.end())
            return;
        if (i == h) {
            impose(b);
            return;
        }
        int start = (i && a[i - 1] == a[i]) ? b[i - 1] : -3;
        for (int u = start; u <= 3; u++) {
            b[i] = u;
            group_gen(b, i + 1);
        }
    }
    int survived() {
        for (int i = 0; i < h;) {
            int j = i + 1;
            while (j < h && a[j] == a[i])
                j++;
            runs.emplace_back(i, j);
            i = j;
        }
        valid.assign(feasible.size(), true);
        group_gen({}, 0);
        return int(std::count(valid.begin(), valid.end(), true));
    }
};

struct Audit {
    int q, h;
    std::vector<int> units;
    int scale[74][74] = {};
    long long visited = 0, passed = 0, raw_profiles = 0;
    std::set<Weight> survivors;
    explicit Audit(int q_) : q(q_) {
        for (int u = 1; u <= q / 2; u++)
            if (std::gcd(u, q) == 1) {
                units.push_back(u);
                for (int v = 0; v <= q / 2; v++) {
                    int x = u * v % q;
                    scale[u][v] = std::min(x, q - x);
                }
            }
    }
    Weight change(const Weight &a, int u) const {
        Weight b{};
        for (int j = 0; j < h; j++)
            b[j] = scale[u][a[j]];
        return b;
    }
    // Independent interval-overlap implementation. Each possible unit
    // of sector rank covers a closed interval of allowed scalar means.
    // Endpoints are integers and the mean need not be an integer. Checking
    // both integers and intervening open intervals never discards an endpoint.
    bool overlap(const Weight &b) const {
        std::array<int, 260> poly{};
        poly[0] = 1 << (7 - h);
        int hi = 0;
        for (int i = 0; i < h; i++) {
            for (int w = hi; w >= 0; w--)
                poly[w + b[i]] += poly[w];
            hi += b[i];
        }
        int events[522] = {};
        for (int t = 0; t < q; ++t) {
            int num = 0;
            for (int u = t; u <= hi; u += q)
                num += poly[u];
            int left = num / (h == 7 ? 2 : 4);
            if (!left)
                continue;
            int i = t, j = t + ((hi - t) / q) * q;
            int lo = poly[i], up = poly[j];
            while (left > 0) {
                while (!lo) {
                    i += q;
                    lo = poly[i];
                }
                while (!up) {
                    j -= q;
                    up = poly[j];
                }
                int z = std::min({left, lo, up});
                events[2 * i] += z;
                events[2 * j + 1] -= z;
                lo -= z;
                up -= z;
                left -= z;
            }
        }
        int running = 0, s = sq(b);
        for (int u = 0; u <= 2 * hi; u++) {
            running += events[u];
            if (running >= 25 && ((u & 1) || 59 * (u - hi) * (u - hi) <= 5 * s))
                return true;
        }
        return false;
    }
    void visit(const Weight &a) {
        if (q == 12) {
            // U^4 has order three, hence support at least six after the
            // hand argument. U^6 cannot be a one-site projective involution.
            int odd = 0, nonthree = 0;
            for (int v : a) {
                odd += v % 2;
                nonthree += (v % 3 != 0);
            }
            if (odd < 2 || nonthree < 6)
                return;
        }
        ++visited;
        // No quotient by generating powers is used for the initial sieve.
        int best = 1, score = sq(a);
        for (int u : units) {
            int z = sq(change(a, u));
            if (z < score) {
                best = u;
                score = z;
            }
        }
        if (!overlap(change(a, best)))
            return;
        Weight normal = a;
        for (int u : units) {
            Weight b = change(a, u);
            if (!overlap(b))
                return;
            for (int i = 1; i < h; i++)
                for (int j = i; j > 0 && b[j - 1] > b[j]; j--)
                    std::swap(b[j - 1], b[j]);
            normal = std::min(normal, b);
        }
        ++passed;
        survivors.insert(normal);
    }
    void tuples(Weight a, int i) {
        if (i == h) {
            visit(a);
            return;
        }
        if (i >= 7 || i < 0)
            throw std::logic_error("invalid active support");
        for (int u = i ? a[i - 1] : 1; u <= (i ? q / 2 : 1); u++) {
            a.at(i) = u;
            tuples(a, i + 1);
        }
    }
    void run() {
        for (h = 1; h <= 7; h++) {
            long long bound = 1;
            for (int j = 0; j < h + 2; j++)
                bound *= h + 2;
            if (q == 12 || 1LL * q * q * (1 << (2 * h + 2)) <= bound)
                tuples({}, 0);
        }
        std::set<int> remaining;
        for (const auto &a : survivors) {
            int n = 7 - int(std::count(a.begin(), a.end(), 0));
            Signature s(a, n, q);
            s.profiles();
            raw_profiles += s.feasible.size();
            if (s.feasible.empty())
                continue;
            int cnt = s.survived();
            if (cnt) {
                std::cout << "retained order " << q << " support " << n << " profiles " << cnt
                          << "\n";
                remaining.insert(n);
            }
        }
        std::cout << q << " " << visited << " " << passed << " " << survivors.size() << " "
                  << raw_profiles << std::endl;
        if (q == 3)
            check(remaining == std::set<int>({4, 6, 7}));
        else
            check(remaining.empty());
    }
};
} // namespace

int main() {
    norm_gen({}, 0);
    std::cout << "order normalized_tuples interval_pass classes rank_profiles\n";
    long long tuples = 0;
    for (int q = 3; q <= 76; q++) {
        bool prime = true;
        for (int r = 2; r * r <= q; r++)
            if (q % r == 0)
                prime = false;
        if (!prime && q != 9 && q != 12 && q != 16)
            continue;
        Audit audit(q);
        audit.run();
        tuples += audit.visited;
    }
    check(tuples == 15792961);
    std::cout << "Total normalized tuples: " << tuples << "\n";
    std::cout << "PASS: orders p>=5 prime, 9, 16 absent. Order 3 supports 4,6,7 survive the sieve."
                 " Order 12 absent after the support-four hand argument.\n";
}
