// Exact support-set enumeration for the four-way ch4-4-b1 instance.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdlib>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <tuple>
#include <vector>

using Mask = uint16_t;
using Rows = __uint128_t;
constexpr int N = 16, M = 72, B = 4, Full = (1 << N) - 1;
constexpr Rows AllRows = (Rows{1} << M) - 1;
std::array<std::array<int, 2>, M> edges;
std::array<Mask, N> adj;
std::array<Rows, N> incident;
std::array<Rows, 1 << N> internal;
std::array<int, 1 << N> internal_count;
std::array<int, N + 1> most;
std::array<std::vector<Mask>, N + 1> supports;
std::array<unsigned, 1 << N> cardinality;

struct Block {
    int columns, whole, split;
    auto operator<=>(const Block&) const = default;
};
using Profile = std::array<Block, B>;

int count(Rows x) {
    return std::popcount(uint64_t(x)) + std::popcount(uint64_t(x >> 64));
}

struct Symmetry {
    std::array<Mask, 256> low, high;
    Mask operator()(Mask mask) const { return low[mask & 255] | high[mask >> 8]; }
};
std::vector<Symmetry> symmetries;
std::array<Mask, 1 << N> canonical;

bool populate_symmetry(const std::array<std::array<int, 4>, 4>& grid) {
    std::array<int, 4> rs{0, 1, 2, 3};
    do {
        std::array<int, 4> cs{0, 1, 2, 3};
        do {
            for (int transposed = 0; transposed < 2; ++transposed) {
                std::array<int, N> permutation{};
                for (int x = 0; x < 4; ++x) {
                    for (int y = 0; y < 4; ++y) {
                        permutation[grid[x][y]] = transposed ? grid[rs[y]][cs[x]] : grid[rs[x]][cs[y]];
                    }
                }
                Symmetry s{};
                for (int m = 1; m < 256; ++m) {
                    const int i = std::countr_zero(unsigned(m));
                    const int rest = m & (m - 1);
                    s.low[m] = s.low[rest] | (1 << permutation[i]);
                    s.high[m] = s.high[rest] | (1 << permutation[i + 8]);
                }
                for (int i = 0; i < N; ++i) {
                    if (s(adj[i]) != adj[permutation[i]]) return false;
                }
                symmetries.push_back(s);
            }
        } while (std::next_permutation(cs.begin(), cs.end()));
    } while (std::next_permutation(rs.begin(), rs.end()));
    Mask anchor_orbit = 0;
    for (const auto& s : symmetries) anchor_orbit |= s(1);
    if (anchor_orbit != Full) return false;
    for (int m = 0; m <= Full; ++m) canonical[m] = Mask(m);
    for (int m = 0; m <= Full; ++m) {
        if (canonical[m] != m) continue;
        for (const auto& s : symmetries) canonical[s(Mask(m))] = Mask(m);
    }
    return true;
}

std::array<int, B> remaining_whole;
std::array<int, B> remaining_split;
std::array<Rows, 1 << B> whole_unions;
std::array<std::array<int, 2>, M> owners;
std::array<unsigned, N> colors;
std::vector<int> required_splits, optional_splits;

bool hall(Rows split_rows) {
    for (int subset = 1; subset < (1 << B); ++subset) {
        int needed = 0;
        for (int p = 0; p < B; ++p) if (subset & (1 << p)) needed += remaining_whole[p];
        if (count(whole_unions[subset] & ~split_rows) < needed) return false;
    }
    return true;
}

bool assign_whole(Rows split_rows) {
    if (!hall(split_rows)) return false;
    for (int p = 0; p < B; ++p) {
        // Hall treats removed rows and assigned rows identically. A checked
        // Hall-completable choice exists for each remaining slot.
        while (remaining_whole[p] > 0) {
            bool found = false;
            --remaining_whole[p];
            for (int e = 0; e < M; ++e) {
                const Rows bit = Rows{1} << e;
                if (!(whole_unions[1 << p] & bit) || (split_rows & bit)) continue;
                if (!hall(split_rows | bit)) continue;
                owners[e] = {p, p};
                split_rows |= bit;
                found = true;
                break;
            }
            if (!found) std::abort();
        }
    }
    return true;
}

bool assign_splits(unsigned required, unsigned start_optional, int budget, Rows split_rows) {
    if (budget == 0) return required == required_splits.size() && assign_whole(split_rows);
    const bool mandatory = required < required_splits.size();
    const auto& choices = mandatory ? required_splits : optional_splits;
    const unsigned start = mandatory ? required : start_optional;
    const unsigned end = mandatory ? start + 1 : unsigned(choices.size());
    for (unsigned k = start; k < end; ++k) {
        const int e = choices[k];
        const unsigned a = colors[edges[e][0]], b = colors[edges[e][1]];
        for (int p = 0; p < B; ++p) {
            if (!(a & (1 << p)) || remaining_split[p] == 0) continue;
            for (int q = 0; q < B; ++q) {
                if (p == q || !(b & (1 << q)) || remaining_split[q] == 0) continue;
                owners[e] = {p, q};
                --remaining_split[p];
                --remaining_split[q];
                if (assign_splits(required + unsigned(mandatory), mandatory ? start_optional : k + 1,
                                  budget - 1, split_rows | (Rows{1} << e))) return true;
                ++remaining_split[p];
                ++remaining_split[q];
            }
        }
    }
    return false;
}

bool assign_exact(const Profile& profile, const std::array<Mask, B>& sets, int split) {
    colors.fill(0);
    for (int p = 0; p < B; ++p) {
        remaining_whole[p] = profile[p].whole;
        remaining_split[p] = profile[p].split;
        for (int u = 0; u < N; ++u) if (sets[p] & (1 << u)) colors[u] |= 1 << p;
    }
    for (int subset = 1; subset < 1 << B; ++subset) {
        const int bit = subset & -subset;
        whole_unions[subset] = whole_unions[subset ^ bit] | internal[sets[std::countr_zero(unsigned(bit))]];
    }
    if (!hall(0)) return false;
    required_splits.clear();
    optional_splits.clear();
    for (int e = 0; e < M; ++e) {
        const unsigned a = colors[edges[e][0]], b = colors[edges[e][1]];
        if ((a & b) == 0) required_splits.push_back(e);
        else if (std::popcount(a | b) >= 2) optional_splits.push_back(e);
    }
    if (required_splits.size() > unsigned(split)) return false;
    return assign_splits(0, 0, split, 0);
}

// No singleton means every column has a 2-, 3-, or 4-part type. Opposite
// 2-part types must split every edge across their corresponding vertex sets.
int min_cross_edges(int a, int b) {
    if (a == 0 || b == 0) return 0;
    if (a > b) std::swap(a, b);
    static std::array<std::array<int, N + 1>, N + 1> cache{};
    int& answer = cache[a][b];
    if (answer != 0) return answer - 1;
    int best = M;
    for (Mask support : supports[a]) {
        std::array<int, 10> by_degree{};
        for (int v = 0; v < N; ++v) {
            if (!(support & (1 << v))) ++by_degree[cardinality[adj[v] & support]];
        }
        int sum = 0, needed = b;
        for (int degree = 0; needed > 0; ++degree) {
            const int take = std::min(needed, by_degree[degree]);
            needed -= take;
            sum += take * degree;
        }
        best = std::min(best, sum);
        if (best == 0) break;
    }
    answer = best + 1;
    return best;
}

bool possible_without_singletons(const std::array<int, B>& sizes, int split) {
    const int excess = sizes[0] + sizes[1] + sizes[2] + sizes[3] - 2 * N;
    for (int quads = 0; 2 * quads <= excess; ++quads) {
        const int triples = excess - 2 * quads;
        const int pairs = N - quads - triples;
        if (pairs < 0) continue;
        for (int omitted = 0; omitted < (1 << (2 * triples)); ++omitted) {
            std::array<int, B> d = sizes;
            for (int& c : d) c -= quads + triples;
            for (int i = 0; i < triples; ++i) ++d[(omitted >> (2 * i)) & 3];
            if (std::any_of(d.begin(), d.end(), [](int c) {return c < 0;})) continue;
            for (int x = 0; x <= d[0]; ++x) {
                for (int y = 0; x + y <= d[0]; ++y) {
                    const int z = d[0] - x - y;
                    const int u = x - (d[0] + d[1] - pairs);
                    const int v = y - (d[0] + d[2] - pairs);
                    const int w = z - (d[0] + d[3] - pairs);
                    if (std::min({u, v, w}) < 0) continue;
                    if (min_cross_edges(x, u) + min_cross_edges(y, v) + min_cross_edges(z, w) <= split) return true;
                }
            }
        }
    }
    return false;
}

// If u has too many neighbors outside its sole part, those rows cannot all split.
Mask cannot_be_single(Mask support, int split_allowance) {
    Mask bad = 0;
    for (unsigned left = support; left != 0; left &= left - 1) {
        const unsigned bit = left & -left;
        const auto u = std::countr_zero(bit);
        if (cardinality[adj[u] & ~support] > unsigned(split_allowance)) bad |= bit;
    }
    return bad;
}

// Enumerate just the supports of the desired size containing the required mask.
template<class Callback>
bool with_required(const Block& block, Mask required, Callback callback) {
    if (cardinality[required] > unsigned(block.columns)) return false;
    if (cardinality[required] <= 3) {
        for (Mask support : supports[block.columns]) {
            if ((support & required) == required && callback(support)) return true;
        }
        return false;
    }
    const unsigned available = Full ^ required;
    for (unsigned tail = available;; tail = (tail - 1) & available) {
        if (cardinality[tail | required] == unsigned(block.columns) && callback(Mask(tail | required))) return true;
        if (tail == 0) break;
    }
    return false;
}

std::chrono::steady_clock::time_point deadline;
size_t triples_tested = 0, tuples_checked = 0, stage_pairs = 0;
void check_timeout() {
    if (std::chrono::steady_clock::now() >= deadline) {
        std::cerr << "Timed out after " << stage_pairs << " support pairs, " << triples_tested
                  << " support triples, " << tuples_checked << " candidate assignments\n";
        std::exit(3);
    }
}

bool try_group(std::vector<Profile> profiles, int anchor) {
    constexpr Mask AnchorColumn = 1;
    const bool anchored = anchor >= 0;
    if (anchored) {
        std::erase_if(profiles, [&](const Profile& profile) {
            return profile[anchor].columns + profile[anchor].split < 10 ||
                   std::find(profile.begin(), profile.begin() + anchor, profile[anchor]) != profile.begin() + anchor;
        });
        if (profiles.empty()) return false;
    }
    Profile p = profiles.front();
    const int split = (p[0].split + p[1].split + p[2].split + p[3].split) / 2;
    for (const auto& profile : profiles) {
        for (int k = 0; k < B; ++k) {
            p[k].whole = std::min(p[k].whole, profile[k].whole);
            p[k].split = std::max(p[k].split, profile[k].split);
        }
    }
    // The last two parts are cheaper to enumerate when a column supported
    // by only one of them would force too many splits.
    std::array<int, B> order{0, 1, 2, 3};
    auto order_key = [&](int i) {return std::tuple{i != anchor, p[i].columns + p[i].split < 10, p[i].columns, -p[i].whole};};
    std::stable_sort(order.begin(), order.end(), [&](int i, int j) {return order_key(i) < order_key(j);});
    auto reorder = [&](const Profile& old) {
        return Profile{old[order[0]], old[order[1]], old[order[2]], old[order[3]]};
    };
    p = reorder(p);
    std::array<bool, 3> equal{true, true, true};
    for (auto& profile : profiles) {
        profile = reorder(profile);
        for (int k = 0; k + 1 < B; ++k) if (profile[k] != profile[k + 1]) equal[k] = false;
    }
    const bool c_single = anchored && p[2].columns + p[2].split >= 10;
    const bool d_single = anchored && p[3].columns + p[3].split >= 10;
    std::vector<const Symmetry*> allowed;
    for (const auto& s : symmetries) if (!anchored || s(AnchorColumn) == AnchorColumn) allowed.push_back(&s);
    for (Mask a : supports[p[0].columns]) {
        if (internal_count[a] < p[0].whole) continue;
        if (!anchored && canonical[a] != a) continue;
        if (anchored && (!(a & AnchorColumn) ||
            std::any_of(allowed.begin(), allowed.end(), [a](const auto* s) {return (*s)(a) < a;}))) continue;
        check_timeout();
        std::vector<const Symmetry*> fix_a;
        for (const auto* s : allowed) if ((*s)(a) == a) fix_a.push_back(s);
        const Mask bad_a = anchored ? cannot_be_single(a, p[0].split) : a;
        if (anchored && (bad_a & AnchorColumn)) continue;
        const Rows forced_splits = anchored ? incident[0] & ~internal[a] : 0;
        const Rows available_rows = AllRows ^ forced_splits;
        const int split_left = split - count(forced_splits);
        if (split_left < 0) continue;
        std::array<Mask, B> anchor_other_endpoint{};
        if (anchored) {
            int only_other = 0;
            for (int k = 1; k < B; ++k) {
                if (p[k].split == 0) continue;
                if (only_other != 0) {
                    only_other = 0;
                    break;
                }
                only_other = k;
            }
            if (only_other > 0) anchor_other_endpoint[only_other] = adj[0] & ~a;
        }
        for (Mask b : supports[p[1].columns]) {
            if (internal_count[b] < p[1].whole) continue;
            if (anchored && ((b & AnchorColumn) || (b & anchor_other_endpoint[1]) != anchor_other_endpoint[1])) continue;
            if (std::any_of(fix_a.begin(), fix_a.end(), [b](const auto* s) { return (*s)(b) < b; })) continue;
            if (!anchored && equal[0] && b < a) continue;
            if ((++stage_pairs & 255) == 0) check_timeout();
            const Rows ab = (internal[a] | internal[b]) & available_rows;
            const int ab_count = count(ab);
            if (ab_count < p[0].whole + p[1].whole || ab_count + most[p[2].columns] + most[p[3].columns] + split < M) continue;
            const Mask bad_b = anchored ? cannot_be_single(b, p[1].split) : b;
            const Mask absent = Mask(Full ^ (a | b));
            Mask required_c = anchor_other_endpoint[2] | (d_single ? 0 : absent);
            Mask required_d = anchor_other_endpoint[3] | (c_single ? 0 : absent);
            const Rows remainder_ab = available_rows ^ ab;
            for (int u = 0; u < N; ++u) {
                const int degree = count(incident[u] & remainder_ab);
                if (degree > split_left + p[3].columns - 1) required_c |= 1 << u;
                if (degree > split_left + p[2].columns - 1) required_d |= 1 << u;
            }
            if (cardinality[required_d] > unsigned(p[3].columns)) continue;
            const int need_abc = std::max(p[0].whole + p[1].whole + p[2].whole, M - split - most[p[3].columns]);
            const bool feasible = with_required(p[2], required_c, [&](Mask c) {
                if (anchored && (c & AnchorColumn)) return false;
                if (equal[1] && c < b) return false;
                if (internal_count[c] < p[2].whole) return false;
                if ((++triples_tested & 65535) == 0) check_timeout();
                const Rows abc = ab | (internal[c] & available_rows);
                if (count(abc) < need_abc) return false;
                const Mask bad_c = anchored ? cannot_be_single(c, p[2].split) : c;
                const Mask missing = Mask(Full ^ (a | b | c));
                if (!d_single && missing) return false;
                Mask must_d = required_d | missing | (bad_a & ~(b | c)) | (bad_b & ~(a | c)) | (bad_c & ~(a | b));
                const Rows residual = available_rows ^ abc;
                for (int u = 0; u < N; ++u) {
                    if (count(incident[u] & residual) > split_left) must_d |= 1 << u;
                }
                return with_required(p[3], must_d, [&](Mask d) {
                    if (anchored && (d & AnchorColumn)) return false;
                    if (equal[2] && d < c) return false;
                    if (internal_count[d] < p[3].whole || count(residual & ~internal[d]) > split_left) return false;
                    ++tuples_checked;
                    return std::any_of(profiles.begin(), profiles.end(), [&](const Profile& profile) {
                        return assign_exact(profile, {a, b, c, d}, split);
                    });
                });
            });
            if (feasible) return true;
        }
    }
    return false;
}

int main(int argc, char** argv) {
    const double seconds = argc >= 2 ? std::atof(argv[1]) : 2.0;
    const unsigned only_group = argc >= 3 ? unsigned(std::atoi(argv[2])) : 0;
    const auto duration = std::chrono::duration_cast<std::chrono::steady_clock::duration>(std::chrono::duration<double>(seconds));
    deadline = std::chrono::steady_clock::now() + duration;
    int max_load, budget;
    if (!(std::cin >> max_load >> budget)) return 2;
    for (int e = 0; e < M; ++e) {
        int u, v;
        if (!(std::cin >> u >> v) || u < 0 || v < 0 || u >= N || v >= N || u == v || (adj[u] & (1 << v))) return 2;
        edges[e] = {u, v};
        adj[u] |= 1 << v;
        adj[v] |= 1 << u;
        incident[u] |= Rows{1} << e;
        incident[v] |= Rows{1} << e;
    }
    for (Mask ns : adj) if (std::popcount(ns) != 9) return 2;
    std::array<std::array<int, 4>, 4> grid;
    Mask seen = 0;
    for (auto& line : grid) for (int& u : line) {
        if (!(std::cin >> u) || u < 0 || u >= N || (seen & (1 << u))) return 2;
        seen |= 1 << u;
    }
    if (!populate_symmetry(grid)) return 2;
    for (unsigned mask = 1; mask <= Full; ++mask) {
        const unsigned bit = mask & -mask, rest = mask ^ bit;
        const int u = std::countr_zero(bit);
        Rows added = incident[u];
        const auto neighbors = adj[u] & rest;
        for (int v = 0; v < N; ++v) if (neighbors & (1 << v)) internal[mask] |= added & incident[v];
        internal[mask] |= internal[rest];
        cardinality[mask] = std::popcount(mask);
        internal_count[mask] = count(internal[mask]);
        most[cardinality[mask]] = std::max(most[cardinality[mask]], internal_count[mask]);
        supports[cardinality[mask]].push_back(Mask(mask));
    }
    const int min_load = 2 * M - 3 * max_load;
    std::vector<Block> candidates;
    for (int t = min_load; t <= max_load; ++t) {
        for (int c = 1; c <= N; ++c) {
            for (int h = t % 2; h <= t; h += 2) {
                const int whole = (t - h) / 2;
                if (9 * c >= t && whole <= most[c]) candidates.push_back({c, whole, h});
            }
        }
    }
    std::map<std::array<int, B>, std::vector<Profile>> groups;
    int n_profiles;
    if (!(std::cin >> n_profiles) || n_profiles < 0) return 2;
    for (int i = 0; i < n_profiles; ++i) {
        Profile profile;
        int entries = 0, cost = -N - M, split_count = 0, max_split = 0;
        for (auto& x : profile) {
            if (!(std::cin >> x.columns >> x.whole >> x.split)) return 2;
            if (std::find(candidates.begin(), candidates.end(), x) == candidates.end()) return 2;
            entries += 2 * x.whole + x.split;
            cost += x.columns + x.whole + x.split;
            split_count += x.split;
            max_split = std::max(max_split, x.split);
        }
        if (entries != 2 * M || cost != budget || split_count % 2 || max_split > split_count / 2) return 2;
        std::sort(profile.begin(), profile.end(), [](const Block& a, const Block& b) {
            auto key = [](const Block& x) {return std::tuple{x.columns, -x.split, -x.whole};};
            return key(a) < key(b);
        });
        std::array<int, B> sizes;
        for (int k = 0; k < B; ++k) sizes[k] = profile[k].columns;
        groups[sizes].push_back(profile);
    }
    if (only_group > groups.size()) return 2;
    size_t group_number = 0;
    for (const auto& [sizes, profiles] : groups) {
        ++group_number;
        if (only_group != 0 && only_group != group_number) continue;
        int split_touches = 0;
        for (const auto& p : profiles.front()) split_touches += p.split;
        for (int anchor = -1; anchor < B; ++anchor) {
            if (anchor == -1 && !possible_without_singletons(sizes, split_touches / 2)) continue;
            if (!try_group(profiles, anchor)) continue;
            std::cout << "FOUND\n";
            for (int e = 0; e < M; ++e) {
                for (int i = 0; i < 2; ++i) std::cout << e + 1 << ' ' << edges[e][i] + 1 << ' ' << owners[e][i] + 1 << '\n';
            }
            return 0;
        }
        std::cerr << "Completed " << group_number << '/' << groups.size() << " pair " << stage_pairs
                  << " triple " << triples_tested << " exact " << tuples_checked << '\n';
    }
    std::cout << (only_group == 0 ? "NO ASSIGNMENT\n" : "NO ASSIGNMENT IN GROUP\n");
}
