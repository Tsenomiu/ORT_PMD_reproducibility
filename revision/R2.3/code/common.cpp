// Intersect allele-specific, >=3 depth records for a single paired contrast.
// Native binary layout must match the producing C++ process on this host.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

struct Row { uint64_t key; int32_t r, a; };
static_assert(sizeof(Row) == 16, "unexpected record size");
static constexpr uint32_t lengths[] = {
    0, 249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
    159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
    115169878, 107349540, 102531392, 90354753, 81195210, 78077248,
    59128983, 63025520, 48129895, 51304566
};

static void check(bool valid, const string &msg) {
    if (!valid) throw runtime_error(msg);
}

struct Input {
    string id;
    ifstream file;
    Row row{};
    unsigned chr = 0, pos = 0;
    bool active = false, damage = false;

    void advance() {
        const auto prev = row.key;
        if (!file.read(reinterpret_cast<char *>(&row), sizeof(row))) {
            check(file.eof() && !file.bad() && file.gcount() == 0,
                  id + ": truncated or unreadable eligible table");
            check(prev != 0, id + ": empty eligible table");
            active = false;
            return;
        }
        const auto c = row.key >> 40;
        const auto p = (row.key >> 4) & ((uint64_t(1) << 36) - 1);
        const unsigned ref = (row.key >> 2) & 3u, alt = row.key & 3u;
        damage = (ref == 1 && alt == 3) || (ref == 2 && alt == 0);
        if (row.key <= prev || c < 1 || c > 22 || p < 1 || p > lengths[c] ||
            ref == alt || (!damage && (ref ^ alt) == 2) ||
            row.r < 0 || row.a < 0 || int64_t(row.r) + row.a < 3) {
            throw runtime_error(id + ": invalid or non-increasing key " + to_string(row.key));
        }
        chr = static_cast<unsigned>(c);
        pos = static_cast<unsigned>(p);
        active = true;
    }
};

struct Stats {
    uint64_t d = 0, t = 0;
    double dsum = 0, tsum = 0;
    void add(const Input &x) {
        const double f = double(x.row.a) / (int64_t(x.row.r) + x.row.a);
        if (x.damage) { ++d; dsum += f; }
        else { ++t; tsum += f; }
    }
};

int main(int argc, char **argv) {
    try {
        check(argc == 4 || argc == 6, "usage: common common:<contrast> id1 id2 [id3 id4]");
        const string scope = argv[1];
        const map<string, set<string>> expected = {
            {"common:raw_nu_minus_raw_fu", {"nu_raw","fu_raw"}},
            {"common:nu_bamrefine5_minus_rescale5", {"nu_bamrefine5","nu_rescale5"}},
            {"common:rescale5_shift_nu_minus_fu", {"nu_raw","fu_raw","nu_rescale5","fu_rescale5"}},
            {"common:rescale12_shift_nu_minus_fu", {"nu_raw","fu_raw","nu_rescale12","fu_rescale12"}}
        };
        const string person = string(argv[2]).substr(0, 6);
        check(person == "ORT15_" || person == "ORT16_", "unexpected individual");
        check(expected.count(scope) && expected.at(scope).size() == size_t(argc - 2),
              "invalid scope or number of terms");
        auto remaining = expected.at(scope);
        vector<Input> inputs(argc - 2);
        for (size_t i = 0; i < inputs.size(); ++i) {
            auto &x = inputs[i];
            x.id = argv[i + 2];
            check(x.id.compare(0, 6, person) == 0 && remaining.erase(x.id.substr(6)) == 1,
                  "duplicate or unexpected contrast term: " + x.id);
            x.file.open(x.id + ".eligible", ios::binary);
            check(x.file.is_open(), "cannot open " + x.id + ".eligible");
            x.advance();
        }
        map<pair<unsigned, unsigned>, array<Stats, 4>> bins;
        uint64_t nd = 0, nt = 0;
        while (all_of(inputs.begin(), inputs.end(), [](const Input &x) { return x.active; })) {
            uint64_t high = 0;
            for (const auto &x : inputs) high = max(high, x.row.key);
            bool same = true;
            for (auto &x : inputs) {
                while (x.active && x.row.key < high) x.advance();
                if (!x.active || x.row.key != high) same = false;
            }
            if (!same) continue;
            const auto &first = inputs.front();
            auto &block = bins[{first.chr, (first.pos - 1) / 5000000u}];
            if (first.damage) ++nd;
            else ++nt;
            for (size_t i = 0; i < inputs.size(); ++i) {
                block[i].add(inputs[i]);
                inputs[i].advance();
            }
        }
        // Validate the entire file, including data after the final shared key.
        for (auto &x : inputs) while (x.active) x.advance();
        check(nd && nt, "intersection lacks one or both classes");
        cout << setprecision(17);
        for (size_t i = 0; i < inputs.size(); ++i) {
            for (const auto &kv : bins) {
                const auto &s = kv.second[i];
                cout << inputs[i].id << '\t' << scope << '\t'
                     << kv.first.first << ':' << kv.first.second
                     << "\t0\t" << s.d << '\t' << s.dsum << '\t'
                     << s.t << '\t' << s.tsum << '\n';
            }
        }
        cout.flush();
        check(bool(cout), "cannot write common blocks");
        return 0;
    } catch (const exception &e) {
        cerr << "common: " << e.what() << '\n';
        return 1;
    }
}
