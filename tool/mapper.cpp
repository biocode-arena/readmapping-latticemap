#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

using std::int32_t;
using std::size_t;
using std::string;
using std::uint32_t;
using std::uint64_t;
using std::vector;

static inline uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline int base_code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static string reverse_complement(const string& s) {
    string r(s.size(), 'N');
    for (size_t i = 0, n = s.size(); i < n; ++i) {
        switch (s[n - 1 - i]) {
            case 'A': case 'a': r[i] = 'T'; break;
            case 'C': case 'c': r[i] = 'G'; break;
            case 'G': case 'g': r[i] = 'C'; break;
            case 'T': case 't': r[i] = 'A'; break;
            default: r[i] = 'N'; break;
        }
    }
    return r;
}

struct Reference {
    vector<string> names;
    vector<string> seqs;
    uint64_t total = 0;
};

static Reference read_fasta(const string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open reference " + path);
    Reference ref;
    string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (!line.empty() && line[0] == '>') {
            size_t end = line.find_first_of(" \t", 1);
            ref.names.push_back(line.substr(1, end == string::npos ? end : end - 1));
            ref.seqs.emplace_back();
        } else if (!ref.seqs.empty()) {
            for (char c : line) if (!std::isspace(static_cast<unsigned char>(c))) {
                ref.seqs.back().push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
            }
        }
    }
    if (ref.seqs.empty()) throw std::runtime_error("reference has no contigs");
    for (const auto& s : ref.seqs) ref.total += s.size();
    return ref;
}

struct Seed { uint64_t key; uint32_t pos; };

template<class Emit>
static void all_kmers(const string& seq, int k, int stride, Emit emit) {
    const uint64_t mask = (k == 32) ? ~0ULL : ((1ULL << (2 * k)) - 1);
    uint64_t code = 0;
    int valid = 0;
    for (uint32_t i = 0; i < seq.size(); ++i) {
        int b = base_code(seq[i]);
        if (b < 0) { code = 0; valid = 0; continue; }
        code = ((code << 2) | static_cast<uint64_t>(b)) & mask;
        if (++valid >= k) {
            uint32_t p = i + 1 - k;
            if (stride == 1 || p % stride == 0) emit(code, p);
        }
    }
}

template<class Emit>
static void minimizer_kmers(const string& seq, int k, int window, Emit emit) {
    vector<Seed> deque;
    deque.reserve(window + 1);
    size_t head = 0;
    uint32_t last_emit = std::numeric_limits<uint32_t>::max();
    uint32_t segment_start = 0;
    const uint64_t mask = (1ULL << (2 * k)) - 1;
    uint64_t code = 0;
    int valid = 0;
    for (uint32_t i = 0; i < seq.size(); ++i) {
        int b = base_code(seq[i]);
        if (b < 0) {
            code = 0; valid = 0; deque.clear(); head = 0;
            segment_start = i + 1; last_emit = std::numeric_limits<uint32_t>::max();
            continue;
        }
        code = ((code << 2) | static_cast<uint64_t>(b)) & mask;
        if (++valid < k) continue;
        uint32_t pos = i + 1 - k;
        uint64_t rank = mix64(code ^ 0xd6e8feb86659fd93ULL);
        if (head > 0 && head * 2 > deque.size()) {
            deque.erase(deque.begin(), deque.begin() + static_cast<std::ptrdiff_t>(head));
            head = 0;
        }
        while (deque.size() > head && deque.back().key >= rank) deque.pop_back();
        deque.push_back({rank, pos});
        uint32_t first = pos >= static_cast<uint32_t>(window - 1) ? pos - window + 1 : 0;
        while (head < deque.size() && deque[head].pos < first) ++head;
        if (pos + 1 >= segment_start + static_cast<uint32_t>(window) && head < deque.size()) {
            uint32_t mp = deque[head].pos;
            if (mp != last_emit) {
                // Recover the exact k-mer code at the chosen position.
                uint64_t chosen = 0;
                bool ok = true;
                for (int j = 0; j < k; ++j) {
                    int x = base_code(seq[mp + j]);
                    if (x < 0) { ok = false; break; }
                    chosen = (chosen << 2) | static_cast<uint64_t>(x);
                }
                if (ok) emit(chosen, mp);
                last_emit = mp;
            }
        }
    }
}

struct IndexEntry { uint64_t key; uint64_t loc; };
struct IndexSlot { uint64_t key = 0; uint32_t begin = 0; uint32_t count = 0; };

class SeedIndex {
public:
    int k = 13;
    bool use_minimizers = false;
    int window = 10;
    int ref_stride = 4;
    vector<IndexEntry> entries;
    vector<IndexSlot> table;
    uint64_t mask = 0;

    void build(const Reference& ref, bool long_reads) {
        use_minimizers = long_reads;
        if (long_reads) { k = 17; window = 10; }
        else { k = 13; ref_stride = 4; }
        size_t reserve_n = static_cast<size_t>(ref.total / (long_reads ? 5 : ref_stride) + 1024);
        entries.reserve(reserve_n);
        for (uint32_t rid = 0; rid < ref.seqs.size(); ++rid) {
            auto add = [&](uint64_t key, uint32_t pos) {
                entries.push_back({key, (static_cast<uint64_t>(rid) << 32) | pos});
            };
            if (use_minimizers) minimizer_kmers(ref.seqs[rid], k, window, add);
            else all_kmers(ref.seqs[rid], k, ref_stride, add);
        }
        std::sort(entries.begin(), entries.end(), [](const IndexEntry& a, const IndexEntry& b) {
            return a.key < b.key || (a.key == b.key && a.loc < b.loc);
        });
        // Extremely common seeds cost time but convey essentially no location information.
        const size_t hard_max = long_reads ? 1000 : 1200;
        size_t out = 0, groups = 0;
        for (size_t i = 0; i < entries.size();) {
            size_t j = i + 1;
            while (j < entries.size() && entries[j].key == entries[i].key) ++j;
            if (j - i <= hard_max) {
                for (size_t p = i; p < j; ++p) entries[out++] = entries[p];
                ++groups;
            }
            i = j;
        }
        entries.resize(out);
        size_t cap = 1;
        while (cap < groups * 10 / 7 + 16) cap <<= 1;
        table.assign(cap, {});
        mask = cap - 1;
        for (size_t i = 0; i < entries.size();) {
            size_t j = i + 1;
            while (j < entries.size() && entries[j].key == entries[i].key) ++j;
            size_t slot = static_cast<size_t>(mix64(entries[i].key)) & mask;
            while (table[slot].count) slot = (slot + 1) & mask;
            table[slot].key = entries[i].key;
            table[slot].begin = static_cast<uint32_t>(i);
            table[slot].count = static_cast<uint32_t>(j - i);
            i = j;
        }
        std::cerr << "LatticeMap index: " << entries.size() << " seeds, "
                  << groups << " keys\n";
    }

    const IndexSlot* find(uint64_t key) const {
        if (table.empty()) return nullptr;
        size_t slot = static_cast<size_t>(mix64(key)) & mask;
        while (table[slot].count) {
            if (table[slot].key == key) return &table[slot];
            slot = (slot + 1) & mask;
        }
        return nullptr;
    }

    template<class Emit>
    void query_seeds(const string& seq, Emit emit) const {
        if (use_minimizers) minimizer_kmers(seq, k, window, emit);
        else all_kmers(seq, k, 1, emit);
    }
};

struct Read { string name; string seq; };

static bool read_fastq_record(std::istream& in, Read& r) {
    static thread_local string plus, quality;
    if (!std::getline(in, r.name)) return false;
    if (!std::getline(in, r.seq) || !std::getline(in, plus) || !std::getline(in, quality))
        throw std::runtime_error("truncated FASTQ record");
    if (!r.name.empty() && r.name.back() == '\r') r.name.pop_back();
    if (!r.seq.empty() && r.seq.back() == '\r') r.seq.pop_back();
    if (!r.name.empty() && r.name[0] == '@') r.name.erase(r.name.begin());
    size_t ws = r.name.find_first_of(" \t");
    if (ws != string::npos) r.name.resize(ws);
    return true;
}

struct Candidate {
    uint32_t rid = 0;
    int32_t start = 0;
    int votes = 0;
    int edit = 1000000;
    int qspan = 0;
    bool reverse = false;
};

struct Hit { uint32_t rid; int32_t diag; uint32_t qpos; };

class Mapper {
    const Reference& ref;
    const SeedIndex& index;

    vector<Candidate> gather_short_orientation(const string& seq, bool reverse) const {
        vector<Hit> hits;
        hits.reserve(seq.size() * 2);
        index.query_seeds(seq, [&](uint64_t key, uint32_t qpos) {
            const IndexSlot* slot = index.find(key);
            if (!slot || slot->count > 240) return;
            for (uint32_t j = 0; j < slot->count; ++j) {
                uint64_t loc = index.entries[slot->begin + j].loc;
                hits.push_back({static_cast<uint32_t>(loc >> 32),
                                static_cast<int32_t>(loc) - static_cast<int32_t>(qpos), qpos});
            }
        });
        std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
            return a.rid < b.rid || (a.rid == b.rid && a.diag < b.diag);
        });
        vector<Candidate> result;
        for (size_t i = 0; i < hits.size();) {
            size_t j = i + 1;
            while (j < hits.size() && hits[j].rid == hits[i].rid && hits[j].diag - hits[j-1].diag <= 6
                   && hits[j].diag - hits[i].diag <= 18) ++j;
            size_t mid = i + (j - i) / 2;
            int32_t st = hits[mid].diag;
            const auto len = static_cast<int32_t>(ref.seqs[hits[i].rid].size());
            if (st >= -12 && st < len && st + static_cast<int32_t>(seq.size()) > 0) {
                result.push_back({hits[i].rid, st, static_cast<int>(j - i), 1000000, 0, reverse});
            }
            i = j;
        }
        return result;
    }

    static int floor_div(int x, int d) {
        return x >= 0 ? x / d : -static_cast<int>((static_cast<unsigned>(-x) + d - 1) / d);
    }

    vector<Candidate> gather_long_orientation(const string& seq, bool reverse) const {
        struct Agg { int count = 0; int64_t sumdiag = 0; int minq = 0x7fffffff; int maxq = -1; };
        constexpr int BIN = 128;
        std::unordered_map<uint64_t, Agg> bins;
        bins.reserve(seq.size() / 2 + 64);
        index.query_seeds(seq, [&](uint64_t key, uint32_t qpos) {
            const IndexSlot* slot = index.find(key);
            if (!slot || slot->count > 120) return;
            for (uint32_t j = 0; j < slot->count; ++j) {
                uint64_t loc = index.entries[slot->begin + j].loc;
                uint32_t rid = static_cast<uint32_t>(loc >> 32);
                int diag = static_cast<int32_t>(loc) - static_cast<int32_t>(qpos);
                int bin = floor_div(diag, BIN);
                uint64_t id = (static_cast<uint64_t>(rid) << 32) | static_cast<uint32_t>(bin);
                auto& a = bins[id];
                ++a.count; a.sumdiag += diag;
                a.minq = std::min(a.minq, static_cast<int>(qpos));
                a.maxq = std::max(a.maxq, static_cast<int>(qpos));
            }
        });
        vector<Candidate> result;
        result.reserve(bins.size());
        for (const auto& item : bins) {
            uint32_t rid = static_cast<uint32_t>(item.first >> 32);
            int bin = static_cast<int32_t>(item.first);
            int count = 0, minq = 0x7fffffff, maxq = -1;
            int64_t sumdiag = 0;
            for (int delta = -1; delta <= 1; ++delta) {
                uint64_t id = (static_cast<uint64_t>(rid) << 32) | static_cast<uint32_t>(bin + delta);
                auto it = bins.find(id);
                if (it != bins.end()) {
                    count += it->second.count; sumdiag += it->second.sumdiag;
                    minq = std::min(minq, it->second.minq); maxq = std::max(maxq, it->second.maxq);
                }
            }
            if (count < 2) continue;
            int st = static_cast<int>(sumdiag / count);
            int qspan = maxq >= minq ? maxq - minq + index.k : 0;
            int score = count + static_cast<int>(70.0 * qspan / std::max<size_t>(1, seq.size()));
            int clen = static_cast<int>(ref.seqs[rid].size());
            if (st >= -1000 && st < clen && st + static_cast<int>(seq.size()) > 0)
                result.push_back({rid, st, score, 0, qspan, reverse});
        }
        std::sort(result.begin(), result.end(), [](const Candidate& a, const Candidate& b) {
            return a.votes > b.votes;
        });
        vector<Candidate> dedup;
        for (const auto& c : result) {
            bool near = false;
            for (size_t i = 0; i < dedup.size() && i < 64; ++i) {
                if (dedup[i].rid == c.rid && dedup[i].reverse == c.reverse &&
                    std::abs(dedup[i].start - c.start) < 192) { near = true; break; }
            }
            if (!near) dedup.push_back(c);
            if (dedup.size() >= 128) break;
        }
        return dedup;
    }

    int edit_distance(const string& oriented, const Candidate& c) const {
        const string& target = ref.seqs[c.rid];
        const int n = static_cast<int>(oriented.size());
        constexpr int PAD = 9, BAND = 8, INF = 30000;
        int left = std::max(0, c.start - PAD);
        int right = std::min(static_cast<int>(target.size()), c.start + n + PAD);
        if (right <= left) return INF;
        int m = right - left;
        vector<int> prev(m + 1, 0), cur(m + 1, INF);
        for (int i = 1; i <= n; ++i) {
            std::fill(cur.begin(), cur.end(), INF);
            cur[0] = i;
            int nominal_pad = c.start - left;
            int lo = std::max(1, i + nominal_pad - BAND - PAD);
            int hi = std::min(m, i + nominal_pad + BAND + PAD);
            for (int j = lo; j <= hi; ++j) {
                int sub = prev[j-1] + (oriented[i-1] != target[left+j-1]);
                int del = prev[j] + 1;
                int ins = cur[j-1] + 1;
                cur[j] = std::min(sub, std::min(del, ins));
            }
            prev.swap(cur);
        }
        int best = INF;
        for (int j = std::max(1, n + c.start - left - BAND - PAD); j <= m; ++j)
            best = std::min(best, prev[j]);
        return best;
    }

public:
    Mapper(const Reference& r, const SeedIndex& i) : ref(r), index(i) {}

    vector<Candidate> short_candidates(const string& seq) const {
        auto forward = gather_short_orientation(seq, false);
        string rc = reverse_complement(seq);
        auto reverse = gather_short_orientation(rc, true);
        forward.insert(forward.end(), reverse.begin(), reverse.end());
        std::sort(forward.begin(), forward.end(), [](const Candidate& a, const Candidate& b) {
            return a.votes > b.votes;
        });
        if (forward.size() > 5000) forward.resize(5000);
        return forward;
    }

    void evaluate(const string& seq, vector<Candidate>& candidates, const vector<size_t>& which) const {
        string rc;
        for (size_t p : which) if (p < candidates.size() && candidates[p].edit == 1000000) {
            if (candidates[p].reverse && rc.empty()) rc = reverse_complement(seq);
            candidates[p].edit = edit_distance(candidates[p].reverse ? rc : seq, candidates[p]);
        }
    }

    Candidate map_long(const string& seq, int& mapq, bool& mapped) const {
        auto forward = gather_long_orientation(seq, false);
        string rc = reverse_complement(seq);
        auto reverse = gather_long_orientation(rc, true);
        forward.insert(forward.end(), reverse.begin(), reverse.end());
        std::sort(forward.begin(), forward.end(), [](const Candidate& a, const Candidate& b) {
            return a.votes > b.votes;
        });
        if (forward.empty()) { mapq = 0; mapped = false; return {}; }
        Candidate best = forward[0];
        int second = 0;
        for (size_t i = 1; i < forward.size(); ++i) {
            if (forward[i].rid != best.rid || forward[i].reverse != best.reverse ||
                std::abs(forward[i].start - best.start) > 500) { second = forward[i].votes; break; }
        }
        double coverage = static_cast<double>(best.qspan) / std::max<size_t>(1, seq.size());
        int absolute = static_cast<int>(std::min(25.0, coverage * 30.0));
        mapq = std::max(0, std::min(60, 2 * (best.votes - second) + absolute - (coverage < .45 ? 20 : 0)));
        mapped = best.qspan >= static_cast<int>(seq.size() * .18) || best.votes >= 12;
        int max_start = std::max(0, static_cast<int>(ref.seqs[best.rid].size()) - 1);
        best.start = std::max(0, std::min(max_start, best.start));
        return best;
    }

    const Reference& reference() const { return ref; }
};

struct Mapping { bool mapped = false; bool proper = false; Candidate c; int mapq = 0; };

static bool compatible(const Candidate& a, int alen, const Candidate& b, int blen, int& span) {
    if (a.rid != b.rid || a.reverse == b.reverse) return false;
    const Candidate& f = a.reverse ? b : a;
    const Candidate& r = a.reverse ? a : b;
    if (f.start > r.start + 40) return false;
    span = std::max(a.start + alen, b.start + blen) - std::min(a.start, b.start);
    return span >= 80 && span <= 1200;
}

static int candidate_cost(const Candidate& c) {
    return c.edit * 10 - std::min(35, c.votes);
}

static Mapping choose_independent(const vector<Candidate>& cs, int read_len, size_t& best_idx) {
    Mapping m;
    int best = std::numeric_limits<int>::max(), second = best;
    best_idx = static_cast<size_t>(-1);
    for (size_t i = 0; i < cs.size(); ++i) if (cs[i].edit < 1000000) {
        int cost = candidate_cost(cs[i]);
        if (cost < best) { second = best; best = cost; best_idx = i; }
        else if (cost < second && (cs[i].rid != cs[best_idx].rid || cs[i].reverse != cs[best_idx].reverse ||
                                  std::abs(cs[i].start - cs[best_idx].start) > 20)) second = cost;
    }
    if (best_idx == static_cast<size_t>(-1)) return m;
    m.c = cs[best_idx];
    m.mapped = m.c.edit <= std::max(18, static_cast<int>(read_len * .30));
    int diff = second == std::numeric_limits<int>::max() ? 100 : std::max(0, second - best);
    int identity_penalty = std::max(0, m.c.edit - std::max(3, read_len / 30)) * 2;
    m.mapq = std::max(0, std::min(60, diff / 2 + std::min(20, m.c.votes) - identity_penalty));
    return m;
}

static void map_pair(const Mapper& mapper, const Read& r1, const Read& r2, Mapping& m1, Mapping& m2) {
    vector<Candidate> c1 = mapper.short_candidates(r1.seq);
    vector<Candidate> c2 = mapper.short_candidates(r2.seq);
    vector<size_t> e1, e2;
    for (size_t i = 0; i < std::min<size_t>(5, c1.size()); ++i) e1.push_back(i);
    for (size_t i = 0; i < std::min<size_t>(5, c2.size()); ++i) e2.push_back(i);

    // Add the strongest mate-compatible candidate for each of several anchors.
    auto rescue = [](const vector<Candidate>& anchors, int alen, const vector<Candidate>& mates, int mlen,
                     vector<size_t>& mate_eval) {
        for (size_t ai = 0; ai < std::min<size_t>(8, anchors.size()); ++ai) {
            int best_votes = -1, second_votes = -1;
            size_t best = static_cast<size_t>(-1), second = static_cast<size_t>(-1);
            for (size_t j = 0; j < mates.size(); ++j) {
                int span;
                if (compatible(anchors[ai], alen, mates[j], mlen, span)) {
                    if (mates[j].votes > best_votes) {
                        second_votes = best_votes; second = best;
                        best_votes = mates[j].votes; best = j;
                    } else if (mates[j].votes > second_votes) {
                        second_votes = mates[j].votes; second = j;
                    }
                }
            }
            if (best != static_cast<size_t>(-1)) mate_eval.push_back(best);
            if (ai < 4 && second != static_cast<size_t>(-1)) mate_eval.push_back(second);
        }
    };
    rescue(c1, r1.seq.size(), c2, r2.seq.size(), e2);
    rescue(c2, r2.seq.size(), c1, r1.seq.size(), e1);
    std::sort(e1.begin(), e1.end()); e1.erase(std::unique(e1.begin(), e1.end()), e1.end());
    std::sort(e2.begin(), e2.end()); e2.erase(std::unique(e2.begin(), e2.end()), e2.end());
    mapper.evaluate(r1.seq, c1, e1);
    mapper.evaluate(r2.seq, c2, e2);

    size_t b1, b2;
    m1 = choose_independent(c1, r1.seq.size(), b1);
    m2 = choose_independent(c2, r2.seq.size(), b2);
    int independent = (m1.mapped ? candidate_cost(m1.c) : 10000) +
                      (m2.mapped ? candidate_cost(m2.c) : 10000);
    int pair_best = std::numeric_limits<int>::max(), pair_second = pair_best, best_span = 0;
    size_t pi = static_cast<size_t>(-1), pj = static_cast<size_t>(-1);
    for (size_t i : e1) for (size_t j : e2) {
        if (c1[i].edit >= 1000000 || c2[j].edit >= 1000000) continue;
        int span;
        if (!compatible(c1[i], r1.seq.size(), c2[j], r2.seq.size(), span)) continue;
        int prior = 62 + std::max(0, 12 - std::abs(span - 350) / 25);
        int score = candidate_cost(c1[i]) + candidate_cost(c2[j]) - prior;
        if (score < pair_best) { pair_second = pair_best; pair_best = score; pi = i; pj = j; best_span = span; }
        else if (score < pair_second) pair_second = score;
    }
    if (pi != static_cast<size_t>(-1) && pair_best <= independent &&
        c1[pi].edit <= std::max(20, static_cast<int>(r1.seq.size() * .30)) &&
        c2[pj].edit <= std::max(20, static_cast<int>(r2.seq.size() * .30))) {
        m1.mapped = m2.mapped = true; m1.proper = m2.proper = true;
        m1.c = c1[pi]; m2.c = c2[pj];
        int pdiff = pair_second == std::numeric_limits<int>::max() ? 100 : std::max(0, pair_second - pair_best);
        int pairq = std::min(60, 18 + pdiff / 3 + std::min(10, (m1.c.votes + m2.c.votes) / 5));
        m1.mapq = std::max(m1.mapq, pairq); m2.mapq = std::max(m2.mapq, pairq);
        (void)best_span;
    }
}

static void normalize_mapping(const Reference& ref, Mapping& m) {
    if (!m.mapped) return;
    int max_start = std::max(0, static_cast<int>(ref.seqs[m.c.rid].size()) - 1);
    m.c.start = std::max(0, std::min(max_start, m.c.start));
}

static void write_record(std::ostream& out, const Read& read, const Mapping& m, const Reference& ref,
                         int mate, bool paired) {
    int flag = 0;
    if (paired) flag |= 0x1 | (mate == 1 ? 0x40 : 0x80);
    if (!m.mapped) {
        flag |= 0x4;
        out << read.name << '\t' << flag << "\t*\t0\t0\t*\t*\t0\t0\t*\t*\n";
        return;
    }
    if (m.c.reverse) flag |= 0x10;
    if (m.proper) flag |= 0x2;
    out << read.name << '\t' << flag << '\t' << ref.names[m.c.rid] << '\t' << (m.c.start + 1)
        << '\t' << m.mapq << '\t' << read.seq.size() << "M\t*\t0\t0\t*\t*\n";
}

int main(int argc, char** argv) {
    try {
        if (argc < 6) {
            std::cerr << "usage: latticemap ref.fa tech reads... out.sam threads\n";
            return 2;
        }
        string ref_path = argv[1], tech = argv[2];
        bool paired = tech == "illumina";
        int expected = paired ? 7 : 6;
        if (argc != expected) throw std::runtime_error("wrong number of input files");
        string reads1 = argv[3], reads2 = paired ? argv[4] : string();
        string output = argv[paired ? 5 : 4];
        int threads = std::max(1, std::atoi(argv[paired ? 6 : 5]));

        Reference ref = read_fasta(ref_path);
        vector<Read> first, second;
        first.reserve(1000000);
        std::exception_ptr read_error;
        std::thread loader([&] {
            try {
                std::ifstream in1(reads1);
                if (!in1) throw std::runtime_error("cannot open reads " + reads1);
                if (paired) {
                    std::ifstream in2(reads2);
                    if (!in2) throw std::runtime_error("cannot open reads " + reads2);
                    Read a, b;
                    while (read_fastq_record(in1, a)) {
                        if (!read_fastq_record(in2, b))
                            throw std::runtime_error("mate files have unequal length");
                        first.push_back(std::move(a)); second.push_back(std::move(b));
                    }
                    if (read_fastq_record(in2, b))
                        throw std::runtime_error("mate files have unequal length");
                } else {
                    Read a;
                    while (read_fastq_record(in1, a)) first.push_back(std::move(a));
                }
            } catch (...) {
                read_error = std::current_exception();
            }
        });
        SeedIndex index;
        try {
            index.build(ref, !paired);
        } catch (...) {
            loader.join();
            throw;
        }
        loader.join();
        if (read_error) std::rethrow_exception(read_error);
        Mapper mapper(ref, index);
        std::cerr << "LatticeMap reads: " << first.size() << "\n";
        vector<Mapping> map1(first.size()), map2(paired ? first.size() : 0);
        std::atomic<size_t> next{0};
        vector<std::thread> workers;
        for (int t = 0; t < threads; ++t) workers.emplace_back([&] {
            while (true) {
                size_t i = next.fetch_add(1, std::memory_order_relaxed);
                if (i >= first.size()) break;
                if (paired) {
                    map_pair(mapper, first[i], second[i], map1[i], map2[i]);
                    normalize_mapping(ref, map1[i]); normalize_mapping(ref, map2[i]);
                } else {
                    bool mapped; int mapq;
                    Candidate c = mapper.map_long(first[i].seq, mapq, mapped);
                    map1[i] = {mapped, false, c, mapq};
                }
            }
        });
        for (auto& worker : workers) worker.join();

        std::ofstream out(output, std::ios::binary);
        if (!out) throw std::runtime_error("cannot create output " + output);
        vector<char> buffer(4 * 1024 * 1024);
        out.rdbuf()->pubsetbuf(buffer.data(), buffer.size());
        for (size_t i = 0; i < first.size(); ++i) {
            write_record(out, first[i], map1[i], ref, 1, paired);
            if (paired) write_record(out, second[i], map2[i], ref, 2, true);
        }
        return out ? 0 : 1;
    } catch (const std::exception& e) {
        std::cerr << "LatticeMap: " << e.what() << '\n';
        return 1;
    }
}

