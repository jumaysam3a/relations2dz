#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>

using namespace std;
constexpr int N = 10000, M = 50000, groupSize = 100, hubs = 10;
constexpr unsigned seed = 20261227;
using Arc = pair<int, int>;
using Arcs = set<Arc>;

// Rejection sampling keeps the random sequence independent of the STL library.
struct Random {
    mt19937 gen{seed};
    unsigned below(unsigned bound) {
        const uint64_t limit = (1ULL << 32) / bound * bound;
        uint64_t x;
        do { x = gen(); } while (x >= limit);
        return x % bound;
    }
};

Arcs generate(int localPercent, int hubPercent) {
    Random rng;
    Arcs arcs;
    while (arcs.size() < M) {
        int u = rng.below(N);
        int group = u / groupSize;
        if (rng.below(100) >= unsigned(localPercent))
            group = rng.below(N / groupSize);
        int offset = rng.below(100) < unsigned(hubPercent) ? 0 : rng.below(groupSize);
        int v = group * groupSize + offset;
        if (u != v) arcs.emplace(u, v);
    }
    return arcs;
}

long long pairsOf(int n) { return 1LL * n * (n - 1) / 2; }

void analyze(const string& label, const Arcs& arcs, int removeCount) {
    vector<int> degree(N), order(N);
    iota(order.begin(), order.end(), 0);
    for (auto [u, v] : arcs) {
        ++degree[u];
        ++degree[v];
    }
    stable_sort(order.begin(), order.end(), [&](int a, int b) {
        return degree[a] > degree[b];
    });
    vector<bool> removed(N);
    cout << "\n" << label << " removed(id:degree):";
    for (int i = 0; i < removeCount; ++i) {
        int u = order[i];
        removed[u] = true;
        cout << " " << u << ":" << degree[u];
    }
    vector<vector<int>> adj(N);
    int edges = 0, local = 0;
    for (auto [u, v] : arcs) {
        if (removed[u] || removed[v]) continue;
        ++edges;
        local += (u / groupSize == v / groupSize);
        adj[u].push_back(v);
        adj[v].push_back(u);
    }
    for (auto& row : adj) {
        sort(row.begin(), row.end());
        row.erase(unique(row.begin(), row.end()), row.end());
    }

    vector<int> dist(N), queue(N), component(N, -1), sizes, diameters;
    vector<Arc> witnesses;
    long long close = 0, reachable = 0, distanceSum = 0;
    for (int s = 0; s < N; ++s) {
        if (removed[s]) continue;
        fill(dist.begin(), dist.end(), -1);
        int head = 0, tail = 1;
        queue[0] = s;
        dist[s] = 0;
        while (head < tail) {
            int u = queue[head++];
            for (int v : adj[u]) {
                if (dist[v] >= 0) continue;
                dist[v] = dist[u] + 1;
                queue[tail++] = v;
            }
        }
        if (component[s] < 0) {
            for (int j = 0; j < tail; ++j) component[queue[j]] = sizes.size();
            sizes.push_back(tail);
            diameters.push_back(0);
            witnesses.emplace_back(s, s);
        }
        int id = component[s];
        for (int j = 1; j < tail; ++j) {
            int v = queue[j];
            if (s >= v) continue;
            ++reachable;
            distanceSum += dist[v];
            close += dist[v] <= 6;
            if (dist[v] > diameters[id]) {
                diameters[id] = dist[v];
                witnesses[id] = {s, v};
            }
        }
    }
    int big = max_element(sizes.begin(), sizes.end()) - sizes.begin();
    auto [a, b] = witnesses[big];
    int n = N - removeCount;
    cout << fixed << setprecision(6) << "\nn=" << n << " arcs=" << edges
         << " local=" << local << " components=" << sizes.size()
         << " largest=" << sizes[big] << " share%=" << 100.0 * sizes[big] / n
         << " diameter=" << diameters[big] << " witness=" << a << "," << b
         << " maxDiameter=" << *max_element(diameters.begin(), diameters.end())
         << "\nclose=" << close << "/" << pairsOf(n)
         << " close%=" << 100.0 * close / pairsOf(n)
         << " unreachable=" << pairsOf(n) - reachable
         << " mean=" << double(distanceSum) / reachable << endl;
}

int main(int argc, char** argv) {
    Arcs base = generate(85, 20);
    if (argc == 2 && string(argv[1]) == "--export") {
        ofstream file("arcs.csv");
        file << "source,target\n";
        for (auto [u, v] : base) file << u << ',' << v << '\n';
        file.close();
        return file ? 0 : 1;
    }
    if (argc != 1) {
        cerr << "Usage: ./relations [--export]\n";
        return 1;
    }
    analyze("base", base, 0);
    analyze("after", base, hubs);
    analyze("random", generate(0, 0), 0);
    analyze("local60", generate(60, 20), 0);
    analyze("local98", generate(98, 20), 0);
    analyze("hub0", generate(85, 0), 0);
    analyze("hub50", generate(85, 50), 0);
}

