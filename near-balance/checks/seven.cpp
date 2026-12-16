// Exact seven-coordinate rounding check. Standard C++17, no dependencies.
// c++ -std=c++17 -O3 seven.cpp -o seven && ./seven
#include <algorithm>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Mask = std::bitset<128>;      // one bit for each possible rounding
using std::min;

int d, x[7], sum[64];               // x[i] is a numerator over 2d
int count[65], bucket[65][64];      // group six-position masks by residue
Mask good[128][7];                  // good[row][q] allows q or q+1 ones
std::uint64_t total, eligible, difficult, obstructions;

bool cover(const std::vector<Mask>& rows, Mask valid, int budget) {
    if (valid.none()) return true;
    if (budget == 0) return false;
    int i = 0;
    while (!valid[i]) ++i;
    // Any cover must include a row ruling out this assignment.
    for (const auto& ok : rows)
        if (!ok[i] && cover(rows, valid & ok, budget-1)) return true;
    return false;
}

void test(int y) {
    ++eligible;
    x[6] = y;
    std::vector<Mask> rows;
    Mask valid;
    valid.set();
    for (int s : {0, y}) {
        for (int i = 0; i < count[s]; ++i) {
            int m = bucket[s][i];
            int q = (sum[m] + s) / (2*d);
            int row = s ? m + 64 : m;
            rows.push_back(good[row][q]);
            valid &= rows.back();
        }
    }
    if (valid.any()) return;
    ++difficult;
    if (!cover(rows, Mask().set(), 7)) return;
    ++obstructions;
    std::cout << "d = " << d << "  numerators";
    for (int v : x) std::cout << " " << v;
    std::cout << "\n";
    if (x[0] != y || (y != d && 4*y != 3*d))
        throw std::runtime_error("unexpected obstruction");
}

void six_positions() {
    // Complementing and reversing replaces x[0]+x[6] by 4d-x[0]-x[6].
    int hi = min(x[5], 2*d-x[0]);
    total += hi;
    // Round up a prefix. Bound the positive and negative row errors
    // separately, using hi instead of the last numerator (rounded down).
    int up = 0, down = hi + sum[63];
    for (int i = 0; i <= 6; ++i) {
        if (up < 3*d && down < 3*d) return;
        if (i < 6) {
            up += 2*d - x[i];
            down -= x[i];
        }
    }
    // A row m on the first six positions must add s = 0 or s = x[6]
    // to have a half-integer sum. 13d - sum[m] is positive.
    std::fill(count, count+hi+1, 0);
    for (int m = 0; m < 64; ++m) {
        int s = (13*d-sum[m]) % (2*d);
        if (s <= hi) bucket[s][count[s]++] = m;
    }
    // The seven rows of a nonsingular basis must be distinct.
    for (int y = 1; y <= hi; ++y)
        if (count[0] + count[y] >= 7) test(y);
}

void visit(int i, int high) {
    if (i == 6) return six_positions();
    for (int a = 1; a <= high; ++a) {
        x[i] = a;
        for (int m = 0; m < (1<<i); ++m)
            sum[m+(1<<i)] = sum[m]+a;
        visit(i+1, a);
    }
}
}

int main() {
    for (int row = 0; row < 128; ++row)
        for (int a = 0; a < 128; ++a) {
            int k = int(std::bitset<7>(a & row).count());
            for (int q = 0; q <= 6; ++q)
                if (k == q || k == q+1) good[row][q].set(a);
        }
    for (d = 1; d <= 32; ++d) visit(0, 2*d-1);
    std::cout << total << " vectors, " << eligible << " after filters, "
              << difficult << " full failure unions, " << obstructions
              << " covers of size at most seven\n";
    if (obstructions != 40) throw std::runtime_error("unexpected cover count");
}
