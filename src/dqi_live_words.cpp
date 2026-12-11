#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

namespace {
constexpr int lanes = 16;
using Bits = std::array<uint64_t, lanes>;

template <typename T>
T read_at(const uint8_t* address) {
    T value;
    std::memcpy(&value, address, sizeof(value));
    return value;
}

struct Kmb {
    const uint8_t* file;
    uint32_t num_q;
    uint32_t num_b;
    uint64_t num_ops;
    std::array<const uint8_t*, 12> packets{};
    std::vector<uint32_t> syndrome;
    std::vector<uint32_t> mask;

    explicit Kmb(const char* path) {
        int fd = open(path, O_RDONLY);
        struct stat st{};
        if (fd < 0 || fstat(fd, &st) != 0) throw std::runtime_error("Cannot open circuit");
        file = static_cast<const uint8_t*>(mmap(nullptr, st.st_size, PROT_READ, MAP_PRIVATE, fd, 0));
        close(fd);
        if (file == MAP_FAILED || read_at<uint32_t>(file + 16) != 2) throw std::runtime_error("Expected KMB v2");
        num_q = read_at<uint32_t>(file + 20);
        num_b = read_at<uint32_t>(file + 24);
        uint32_t registers = read_at<uint32_t>(file + 28);
        num_ops = read_at<uint64_t>(file + 32);
        std::array<std::vector<uint32_t>, 70> syndrome_words;
        std::array<std::vector<uint32_t>, 4095> mask_words;
        const uint8_t* cursor = file + 104;
        for (uint32_t index = 0; index < registers; ++index) {
            const auto length = read_at<uint64_t>(cursor + 8);
            const auto name_length = read_at<uint32_t>(cursor + 16);
            const auto words = read_at<uint32_t>(cursor + 20);
            std::string name(reinterpret_cast<const char*>(cursor + 24), name_length);
            auto& destination = name[0] == 'S' ? syndrome_words.at(std::stoi(name.substr(1)))
                                              : mask_words.at(std::stoi(name.substr(1)));
            for (uint32_t j = 0; j < words; ++j) {
                destination.push_back(read_at<uint32_t>(cursor + 24 + name_length + 4 * j) & 0x7fffffff);
            }
            cursor += 16 + length;
        }
        for (const auto& word : syndrome_words) syndrome.insert(syndrome.end(), word.begin(), word.end());
        for (const auto& word : mask_words) mask.insert(mask.end(), word.begin(), word.end());
        for (unsigned type = 1; type < packets.size(); ++type) {
            if (read_at<uint64_t>(cursor) != type) throw std::runtime_error("Unexpected KMB packet order");
            packets[type] = cursor + 16;
            cursor += 16 + read_at<uint64_t>(cursor + 8);
        }
    }
};

bool nonzero(const Bits& x) {
    uint64_t joined = 0;
    for (auto word : x) joined |= word;
    return joined != 0;
}

int population(const Bits& x) {
    int result = 0;
    for (auto word : x) result += __builtin_popcountll(word);
    return result;
}

int affine_rank(const std::vector<Bits>& q) {
    std::array<Bits, lanes * 64> basis{};
    std::array<bool, lanes * 64> used{};
    Bits constant;
    constant.fill(~uint64_t{0});
    basis.back() = constant;
    used.back() = true;
    int rank = 0;
    for (auto row : q) {
        for (int limb = lanes - 1; limb >= 0; --limb) {
            while (row[limb]) {
                int pivot = limb * 64 + 63 - __builtin_clzll(row[limb]);
                if (!used[pivot]) {
                    used[pivot] = true;
                    basis[pivot] = row;
                    ++rank;
                    limb = -1;
                    break;
                }
                for (int i = 0; i <= limb; ++i) row[i] ^= basis[pivot][i];
            }
        }
    }
    return rank;
}

void fill_input(std::vector<Bits>& values, const std::vector<uint32_t>& order, const char* path) {
    std::ifstream source(path, std::ios::binary);
    for (int batch = 0; batch < lanes / 4; ++batch) {
        for (auto id : order) source.read(reinterpret_cast<char*>(values[id].data() + 4 * batch), 32);
    }
    if (!source) throw std::runtime_error("Incomplete input samples");
}

struct Peak {
    int live = 0;
    uint64_t at = 0;
    int syndrome = 0;
    void observe(int touched, uint64_t position, int n_syndrome) {
        if (touched > live) {
            live = touched;
            at = position;
            syndrome = n_syndrome;
        }
    }
};

struct Gate {
    uint32_t code, a, c, d, bit, condition;
};
}  // namespace

int main(int argc, char** argv) {
    if (argc != 4 && argc != 5) {
        throw std::runtime_error("Usage: dqi_live_words circuit.kmb syndrome.bin mask.bin [products.bin]");
    }
    const Kmb circuit(argv[1]);
    std::vector<Bits> q(circuit.num_q), b(circuit.num_b);
    fill_input(q, circuit.syndrome, argv[2]);
    fill_input(b, circuit.mask, argv[3]);
    auto restored = q;
    std::vector<uint8_t> live(q.size()), public_wire(q.size());
    for (auto id : circuit.syndrome) public_wire[id] = 1;
    int live_count = 0, live_syndrome = 0;
    for (size_t id = 0; id < q.size(); ++id) {
        live[id] = nonzero(q[id]);
        live_count += live[id];
        live_syndrome += live[id] && public_wire[id];
    }
    Bits active;
    active.fill(~uint64_t{0});
    std::vector<Bits> condition_stack;
    std::mt19937_64 random(841823771);
    auto read = circuit.packets;
    auto pop = [&](unsigned packet) {
        uint32_t value = read_at<uint32_t>(read[packet]);
        read[packet] += 4;
        return value;
    };
    Peak data_peak, gate_peak;
    std::array<uint64_t, 256> hist{};
    std::vector<uint64_t> live_histogram(circuit.num_q + 1);
    uint64_t replacements = 0, reuse = 0;
    uint64_t replacement_shots = 0, reuse_shots = 0;
    uint64_t rank_checks = 0, last_rank = 0;
    Peak rank_peak;
    constexpr uint64_t lookback = 8192;
    std::array<Gate, lookback> history{};
    std::ofstream products;
    if (argc == 5) products.open(argv[4], std::ios::binary);
    for (uint64_t index = 0; index < circuit.num_ops; ++index) {
        uint8_t code = circuit.packets[1][index];
        ++hist[code];
        const unsigned arity = (code >> 4) & 3;
        uint32_t a = 0, c = 0, d = 0, bit = 0;
        switch (arity) {
            case 3: a = pop(2); c = pop(3); d = pop(4); break;
            case 2: a = pop(5); c = pop(6); break;
            case 1: a = pop(7); break;
        }
        if ((code & 0x40) != 0) bit = pop(8);
        Bits enabled = active;
        uint32_t condition_id = 0;
        if ((code & 0x80) != 0) {
            condition_id = pop(9);
            const auto& condition = b[condition_id];
            for (int i = 0; i < lanes; ++i) enabled[i] &= condition[i];
        }
        int touched = live_count;
        if (arity >= 1) touched += !live[a];
        if (arity >= 2) touched += !live[c];
        if (arity >= 3) touched += !live[d];
        gate_peak.observe(touched, index, live_syndrome);
        auto refresh = [&](uint32_t wire) {
            int present = nonzero(q[wire]);
            int change = present - live[wire];
            live[wire] = present;
            live_count += change;
            if (public_wire[wire]) live_syndrome += change;
        };
        if (code == 0x81) {
            condition_stack.push_back(active);
            active = enabled;
        } else if (code == 0x01) {
            active = condition_stack.back();
            condition_stack.pop_back();
        } else {
            switch (code & 0x7f) {
                case 0x11:
                    for (int i = 0; i < lanes; ++i) q[a][i] ^= enabled[i];
                    refresh(a);
                    break;
                case 0x21:
                    for (int i = 0; i < lanes; ++i) q[c][i] ^= q[a][i] & enabled[i];
                    refresh(c);
                    break;
                case 0x31: {
                    Bits product;
                    for (int i = 0; i < lanes; ++i) product[i] = q[a][i] & q[c][i];
                    if (population(product) >= 12) {
                        for (uint32_t wire = 0; wire < circuit.num_q; ++wire) {
                            if (wire == d || !live[wire] || q[wire] != product) continue;
                            const bool existing_control = wire == a || wire == c;
                            if (existing_control) {
                                ++replacements;
                                replacement_shots += population(enabled);
                            } else {
                                ++reuse;
                                reuse_shots += population(enabled);
                            }
                            if (products) {
                                const uint64_t begin = index >= lookback ? index - lookback : 0;
                                const unsigned count = index - begin;
                                products.write(reinterpret_cast<const char*>(&index), sizeof(index));
                                products.write(reinterpret_cast<const char*>(&wire), sizeof(wire));
                                products.write(reinterpret_cast<const char*>(&count), sizeof(count));
                                for (auto previous = begin; previous < index; ++previous) {
                                    const Gate& gate = history[previous % lookback];
                                    products.write(reinterpret_cast<const char*>(&gate), sizeof(gate));
                                }
                                const Gate gate{code, a, c, d, bit, condition_id};
                                products.write(reinterpret_cast<const char*>(&gate), sizeof(gate));
                            }
                            break;
                        }
                    }
                    for (int i = 0; i < lanes; ++i) q[d][i] ^= product[i] & enabled[i];
                    refresh(d);
                    break;
                }
                case 0x22:
                case 0x32: {
                    bool controlled = (code & 0x7f) == 0x32;
                    uint32_t left = controlled ? c : a;
                    uint32_t right = controlled ? d : c;
                    for (int i = 0; i < lanes; ++i) {
                        uint64_t delta = (q[left][i] ^ q[right][i]) & enabled[i];
                        if (controlled) delta &= q[a][i];
                        q[left][i] ^= delta;
                        q[right][i] ^= delta;
                    }
                    refresh(left);
                    refresh(right);
                    break;
                }
                case 0x50:
                    for (int i = 0; i < lanes; ++i) {
                        b[bit][i] = (b[bit][i] & ~enabled[i]) | (random() & enabled[i]);
                    }
                    [[fallthrough]];
                case 0x12:
                    for (int i = 0; i < lanes; ++i) q[a][i] &= ~enabled[i];
                    refresh(a);
                    break;
                case 0x40:
                    for (int i = 0; i < lanes; ++i) b[bit][i] &= ~enabled[i];
                    break;
                case 0x41:
                    for (int i = 0; i < lanes; ++i) b[bit][i] |= enabled[i];
                    break;
                case 0x42:
                    for (int i = 0; i < lanes; ++i) b[bit][i] ^= enabled[i];
                    break;
                case 0: case 6: case 7: case 0x10: case 0x13: case 0x20: case 0x30:
                    break;
                default:
                    throw std::runtime_error("Unrecognized opcode " + std::to_string(code));
            }
        }
        const bool new_peak = live_count > data_peak.live;
        data_peak.observe(live_count, index, live_syndrome);
        if (argc == 4 && live_count >= 880 && (new_peak || index - last_rank >= 25000)) {
            int rank = affine_rank(q);
            if (rank > rank_peak.live) {
                std::cout << "rank_checkpoint " << rank << " at " << index << " live " << live_count << '\n';
            }
            rank_peak.observe(rank, index, live_syndrome);
            last_rank = index;
            ++rank_checks;
        }
        history[index % lookback] = {code, a, c, d, bit, condition_id};
        ++live_histogram[live_count];
    }
    unsigned changed_words = 0;
    unsigned dirty_workspace = 0;
    for (size_t wire = 0; wire < q.size(); ++wire) {
        if (public_wire[wire]) changed_words += q[wire] != restored[wire];
        else dirty_workspace += nonzero(q[wire]);
    }
    std::cout << "circuit_qubits " << q.size() << "\nshots " << lanes * 64
              << "\nvalue_peak " << data_peak.live << " at " << data_peak.at << " syndrome " << data_peak.syndrome
              << "\ngate_peak " << gate_peak.live << " at " << gate_peak.at << " syndrome " << gate_peak.syndrome
              << "\nchanged_syndrome_bits " << changed_words << "\ndirty_workspace_bits " << dirty_workspace << '\n';
    std::cout << "sample_control_replacements " << replacements
              << " mean_cost " << static_cast<double>(replacement_shots) / (lanes * 64)
              << "\nsample_live_product_reuse " << reuse
              << " mean_cost " << static_cast<double>(reuse_shots) / (lanes * 64) << '\n';
    std::cout << "affine_rank_peak " << rank_peak.live << " at " << rank_peak.at
              << " checked " << rank_checks << '\n';
    for (unsigned count = 0; count < live_histogram.size(); ++count) {
        if (live_histogram[count]) std::cout << "live " << count << ' ' << live_histogram[count] << '\n';
    }
    for (unsigned code = 0; code < hist.size(); ++code) {
        if (hist[code]) std::cout << "opcode " << code << ' ' << hist[code] << '\n';
    }
}
