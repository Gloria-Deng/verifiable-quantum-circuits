// Exact may-nonzero lifetime colouring for the DQI circuit.
// Syndrome qubits are fixed inputs/outputs. Every other qubit starts and must end at zero.
// A scratch interval is the maximal span in which reversible value semantics cannot prove zero.
// Touching intervals are coloured separately because the boundary operation can read both wires.
#include <algorithm>
#include <cassert>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <queue>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using std::string;
using std::vector;

static constexpr int MAXQ = 4096;
static constexpr int MAXR = 8192;

struct Interval {
    int q = -1;
    int64_t start = 0;
    int64_t end = 0;
    int color = -1;
};

struct Reg {
    string name;
    vector<int> qs;
};

static inline bool starts_with(const string &s, const char *p) {
    return s.rfind(p, 0) == 0;
}

static string op_name(const string &line) {
    size_t e = line.find_first_of(" \t\r\n");
    return line.substr(0, e);
}

struct QRefs {
    int n = 0;
    int v[16] = {};
    bool empty() const { return n == 0; }
    int size() const { return n; }
    int operator[](int i) const { return v[i]; }
};

static QRefs q_refs(const string &line) {
    QRefs out;
    for (size_t i = 0; i < line.size(); ++i) {
        if (line[i] != 'q' || (i && !(line[i-1] == ' ' || line[i-1] == '\t'))) continue;
        size_t j = i + 1;
        if (j == line.size() || !std::isdigit((unsigned char)line[j])) continue;
        int v = 0;
        while (j < line.size() && std::isdigit((unsigned char)line[j])) {
            v = v * 10 + (line[j] - '0');
            ++j;
        }
        if (v >= MAXQ) {
            std::cerr << "q index out of range: " << v << "\n";
            std::exit(2);
        }
        if (out.n == 16) { std::cerr << "too many q refs\n"; std::exit(2); }
        out.v[out.n++] = v;
        i = j - 1;
    }
    return out;
}

static string rewrite_qs(const string &line, const vector<int> &map) {
    string out;
    out.reserve(line.size() + 32);
    for (size_t i = 0; i < line.size(); ++i) {
        if (line[i] != 'q' || (i && !(line[i-1] == ' ' || line[i-1] == '\t'))) {
            out.push_back(line[i]);
            continue;
        }
        size_t j = i + 1;
        if (j == line.size() || !std::isdigit((unsigned char)line[j])) {
            out.push_back(line[i]);
            continue;
        }
        int v = 0;
        while (j < line.size() && std::isdigit((unsigned char)line[j])) {
            v = v * 10 + (line[j] - '0');
            ++j;
        }
        if (v < 0 || v >= (int)map.size() || map[v] < 0) {
            std::cerr << "unmapped q" << v << " in " << line << "\n";
            std::exit(3);
        }
        out.push_back('q');
        out += std::to_string(map[v]);
        i = j - 1;
    }
    return out;
}

struct Life {
    vector<char> live = vector<char>(MAXQ, 0);
    vector<char> syndrome = vector<char>(MAXQ, 0);
    vector<int> syndrome_color = vector<int>(MAXQ, -1);
    vector<int64_t> opened = vector<int64_t>(MAXQ, -1);
    vector<Interval> intervals;
    vector<Reg> regs = vector<Reg>(MAXR);
    int64_t ops = 0;
    int max_q = -1;
    int unknown_ops = 0;
    int cond_depth = 0;

    void open_q(int q, int64_t at) {
        if (syndrome[q] || live[q]) return;
        live[q] = 1;
        opened[q] = at;
    }
    void close_q(int q, int64_t at) {
        if (syndrome[q] || !live[q]) return;
        intervals.push_back({q, opened[q], at, -1});
        live[q] = 0;
        opened[q] = -1;
    }
    void metadata(const string &line) {
        string op = op_name(line);
        if (op == "APPEND_TO_REGISTER") {
            int r = -1;
            for (size_t i = 0; i < line.size(); ++i) {
                if (line[i] != 'r' || (i && !(line[i-1] == ' ' || line[i-1] == '\t'))) continue;
                size_t j = i + 1;
                if (j == line.size() || !std::isdigit((unsigned char)line[j])) continue;
                r = std::atoi(line.c_str() + j);
                break;
            }
            if (r < 0 || r >= MAXR) {
                std::cerr << "bad APPEND_TO_REGISTER: " << line << "\n";
                std::exit(2);
            }
            QRefs refs = q_refs(line);
            for (int i = 0; i < refs.n; ++i) {
                int q = refs.v[i];
                regs[r].qs.push_back(q);
                if (!regs[r].name.empty()) {
                    if (syndrome[q]) {
                        std::cerr << "overlapping public register at q" << q << "\n";
                        std::exit(2);
                    }
                    syndrome[q] = 1;
                    live[q] = 1;
                    opened[q] = -1;
                }
            }
        } else if (op == "REGISTER") {
            size_t a = line.find("r");
            size_t b = line.find('"');
            size_t c = line.find('"', b + 1);
            if (a == string::npos || b == string::npos || c == string::npos) {
                std::cerr << "bad REGISTER: " << line << "\n";
                std::exit(2);
            }
            int r = std::atoi(line.c_str() + a + 1);
            regs[r].name = line.substr(b + 1, c - b - 1);
            // Every qubit in a declared register is a persistent public wire. This covers
            // DQI S0..S69, invsqrt x, and chemistry selection/word_* without task-specific IDs.
            for (int q : regs[r].qs) {
                if (syndrome[q]) {
                    std::cerr << "overlapping public register at q" << q << "\n";
                    std::exit(2);
                }
                syndrome[q] = 1;
                live[q] = 1;
                opened[q] = -1;
            }
        }
    }

    void gate(const string &line) {
        string op = op_name(line);
        QRefs q = q_refs(line);
        for (int i = 0; i < q.n; ++i) max_q = std::max(max_q, q.v[i]);
        if (op == "REGISTER" || op == "APPEND_TO_REGISTER") return;
        if (op == "PUSH_CONDITION") { ++cond_depth; ++ops; return; }
        if (op == "POP_CONDITION") {
            if (--cond_depth < 0) { std::cerr << "unbalanced POP_CONDITION\n"; std::exit(2); }
            ++ops;
            return;
        }
        if (op == "X" || op == "X_IF") {
            if (!q.empty()) open_q(q[0], ops);
        } else if ((op == "R" || op == "HMR") && cond_depth == 0) {
            if (!q.empty()) close_q(q[0], ops);
        } else if (op == "CX" || op == "CX_IF") {
            if (q.size() >= 2 && live[q[0]]) open_q(q[1], ops);
        } else if (op == "CCX" || op == "CCX_IF") {
            if (q.size() >= 3 && live[q[0]] && live[q[1]]) open_q(q[2], ops);
        } else if (op == "SWAP" || op == "SWAP_IF") {
            if (q.size() >= 2) std::swap(live[q[0]], live[q[1]]);
            // The nonzero identity follows a swap, not the wire number. Rebuild both intervals.
            if (q.size() >= 2) {
                // This branch is replaced below by the exact swap handler.
            }
        } else if (op == "CSWAP") {
            if (q.size() >= 3 && live[q[0]] && (live[q[1]] || live[q[2]])) {
                live[q[1]] = live[q[2]] = 1;
            }
        } else if (op == "Z" || op == "NEG" || op == "CZ" || op == "CCZ" ||
                   op == "Z_POW" || op == "Z_POW_IF" ||
                   op == "Z_IF" || op == "NEG_IF" || op == "CZ_IF" || op == "CCZ_IF" ||
                   op == "HMR_IF" || op == "R" || op == "HMR" ||
                   op == "PUSH_CONDITION" || op == "POP_CONDITION" ||
                   starts_with(op, "BIT_")) {
            // No reversible value change.
        } else {
            // Unknown quantum operation: conservatively retain every referenced wire.
            for (int i = 0; i < q.n; ++i) open_q(q.v[i], ops);
            ++unknown_ops;
        }
        ++ops;
    }

    // Exact swap handling needs the pre-gate state and the post-gate state. A swap moves
    // nonzero identities, so close the destination's old interval and open the source's new one.
    void gate_exact(const string &line) {
        string op = op_name(line);
        if (op == "SWAP" || op == "SWAP_IF") {
            QRefs q = q_refs(line);
            for (int i = 0; i < q.n; ++i) max_q = std::max(max_q, q.v[i]);
            if (q.size() >= 2) {
                bool a = live[q[0]], b = live[q[1]];
                if (cond_depth > 0 || op == "SWAP_IF") {
                    // A conditional swap may not happen. If liveness differs, both wires can
                    // retain nonzero values, so retain both instead of transferring liveness.
                    if (a != b) {
                        if (!syndrome[q[0]]) open_q(q[0], ops);
                        if (!syndrome[q[1]]) open_q(q[1], ops);
                    }
                } else {
                    if (!syndrome[q[0]]) close_q(q[0], ops);
                    if (!syndrome[q[1]]) close_q(q[1], ops);
                    if (!syndrome[q[0]] && b) open_q(q[0], ops);
                    if (!syndrome[q[1]] && a) open_q(q[1], ops);
                }
                // Syndrome registers keep fixed physical names. If a swap moves their value
                // into scratch, retain both wires as live; this is conservative but exact-safe.
            }
            ++ops;
            return;
        }
        gate(line);
    }
};

int main(int argc, char **argv) {
    if (argc != 3) {
        std::cerr << "usage: dqi_width input.kmx output.kmx\n";
        return 2;
    }
    string inpath = argv[1], outpath = argv[2];
    std::ifstream in(inpath);
    if (!in) { std::cerr << "cannot open input\n"; return 2; }
    Life life;
    string line;
    int64_t lines = 0;
    bool metadata_done = false;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '\n' || line[0] == '\r') continue;
        ++lines;
        string op = op_name(line);
        if (op == "APPEND_TO_REGISTER" || op == "REGISTER") {
            if (metadata_done && op == "APPEND_TO_REGISTER") {
                // Register layout may be emitted next to its declaration; allow it, but REGISTER
                // loads after gates are handled by the same fixed-syndrome rule.
            }
            life.metadata(line);
            continue;
        }
        metadata_done = true;
        life.gate_exact(line);
    }
    in.close();
    for (int q = 0; q <= life.max_q; ++q) {
        if (!life.syndrome[q] && life.live[q]) {
            // The verifier requires scratch to end at zero, but a conservative value trace may
            // not prove it. Retaining that wire through the end is safe and still allows colouring.
            life.intervals.push_back({q, life.opened[q], life.ops, -1});
            life.live[q] = 0;
        }
    }
    vector<int> s_qs;
    for (int q = 0; q <= life.max_q; ++q) if (life.syndrome[q]) s_qs.push_back(q);
    if (s_qs.empty()) {
        std::cerr << "no public qubit registers found\n";
        return 4;
    }
    for (int i = 0; i < (int)s_qs.size(); ++i) life.syndrome_color[s_qs[i]] = i;

    std::sort(life.intervals.begin(), life.intervals.end(), [](const Interval &a, const Interval &b) {
        if (a.start != b.start) return a.start < b.start;
        return a.end < b.end;
    });
    using EndColor = std::pair<int64_t, int>;
    std::priority_queue<EndColor, vector<EndColor>, std::greater<EndColor>> active;
    vector<char> used(MAXQ, 0);
    int colors = 0;
    int64_t peak_at = 0;
    for (Interval &iv : life.intervals) {
        // Inclusive boundary: an operation at iv.start may read a wire whose interval ends there.
        while (!active.empty() && active.top().first < iv.start) {
            used[active.top().second] = 0;
            active.pop();
        }
        int c = 0;
        while (c < MAXQ && used[c]) ++c;
        if (c == MAXQ) { std::cerr << "too many colours\n"; return 2; }
        used[c] = 1;
        iv.color = c;
        if (c + 1 > colors) {
            colors = c + 1;
            peak_at = iv.start;
        }
        active.push({iv.end, c});
    }
    int new_q = (int)s_qs.size() + colors;
    std::cout << "lines=" << lines << " ops=" << life.ops << " max_q=" << life.max_q + 1
              << " syndromes=" << s_qs.size() << " scratch_intervals=" << life.intervals.size()
              << " scratch_colors=" << colors << " peak_at=" << peak_at
              << " new_qubits=" << new_q
              << " unknown_ops=" << life.unknown_ops << "\n";

    vector<int> start_order(life.intervals.size());
    for (int i = 0; i < (int)start_order.size(); ++i) start_order[i] = i;
    std::sort(start_order.begin(), start_order.end(), [&](int a, int b) {
        return life.intervals[a].start < life.intervals[b].start;
    });
    vector<int> end_order(life.intervals.size());
    for (int i = 0; i < (int)end_order.size(); ++i) end_order[i] = i;
    std::sort(end_order.begin(), end_order.end(), [&](int a, int b) {
        return life.intervals[a].end < life.intervals[b].end;
    });

    std::ifstream in2(inpath);
    std::ofstream out(outpath);
    if (!in2 || !out) { std::cerr << "cannot open rewrite files\n"; return 2; }
    vector<char> live(MAXQ, 0), owner(MAXQ, 0);
    vector<int> cur_color(MAXQ, -1), cur_interval(MAXQ, -1);
    for (int q : s_qs) live[q] = 1;
    active = {};
    std::fill(used.begin(), used.end(), 0);
    size_t sp = 0, ep = 0;
    int64_t at = 0;
    int extra_colors = 0;
    vector<char> line_used(MAXQ, 0);
    auto free_colour = [&]() -> int {
        for (int c = 0; c < colors + extra_colors; ++c)
            if (!used[c] && !line_used[c]) return c;
        return -1;
    };
    vector<int> map(MAXQ, -1), touched, parked;
    touched.reserve(16);
    while (std::getline(in2, line)) {
        if (line.empty() || line[0] == '\n' || line[0] == '\r') { out << line << '\n'; continue; }
        string op = op_name(line);
        if (op == "APPEND_TO_REGISTER" || op == "REGISTER") {
            QRefs refs = q_refs(line);
            for (int i = 0; i < refs.n; ++i) {
                int q = refs.v[i];
                map[q] = life.syndrome_color[q];
                touched.push_back(q);
            }
            out << rewrite_qs(line, map) << '\n';
            for (int q : touched) map[q] = -1;
            touched.clear();
            continue;
        }
        while (ep < end_order.size() && life.intervals[end_order[ep]].end < at) {
            int id = end_order[ep++];
            Interval &iv = life.intervals[id];
            if (cur_interval[iv.q] == id) {
                live[iv.q] = 0;
                cur_interval[iv.q] = -1;
            }
        }
        while (!active.empty() && active.top().first < at) {
            int c = active.top().second;
            // Old queue entries for a reused colour are harmless: the smallest end is popped first.
            used[c] = 0;
            active.pop();
        }
        while (sp < start_order.size() && life.intervals[start_order[sp]].start == at) {
            int id = start_order[sp++];
            Interval &iv = life.intervals[id];
            if (used[iv.color]) { std::cerr << "colour conflict at op " << at << "\n"; return 5; }
            used[iv.color] = 1;
            owner[iv.color] = iv.q;
            live[iv.q] = 1;
            cur_color[iv.q] = iv.color;
            cur_interval[iv.q] = id;
            active.push({iv.end, iv.color});
        }
        QRefs refs = q_refs(line);
        for (int i = 0; i < refs.n; ++i) {
            int q = refs.v[i];
            if (map[q] >= 0) continue;
            if (life.syndrome[q]) map[q] = life.syndrome_color[q];
            else if (live[q]) map[q] = (int)s_qs.size() + cur_color[q];
            else {
                int c = free_colour();
                if (c < 0) {
                    if (colors + extra_colors >= MAXQ) { std::cerr << "too many parking wires\n"; return 5; }
                    c = colors + extra_colors++;
                }
                line_used[c] = 1;
                parked.push_back(c);
                map[q] = (int)s_qs.size() + c;
            }
            touched.push_back(q);
        }
        out << rewrite_qs(line, map) << '\n';
        for (int q : touched) map[q] = -1;
        for (int c : parked) line_used[c] = 0;
        touched.clear();
        parked.clear();
        // The reset/swap boundary operation still reads the old nonzero wire. Retire its
        // interval only after emitting that operation; a same-op replacement keeps the new id.
        while (ep < end_order.size() && life.intervals[end_order[ep]].end == at) {
            int id = end_order[ep++];
            Interval &iv = life.intervals[id];
            if (cur_interval[iv.q] == id) {
                live[iv.q] = 0;
                cur_interval[iv.q] = -1;
            }
        }
        ++at;
    }
    out.close();
    std::cout << "final_qubits=" << (int)s_qs.size() + colors + extra_colors
              << " extra_parking=" << extra_colors << "\n";
    std::cout << "wrote=" << outpath << "\n";
    return 0;
}
