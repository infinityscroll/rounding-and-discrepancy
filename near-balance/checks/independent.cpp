// Second check for Theorem on six odd sets, using C++17.
// All denominators, no reflection or gcd pruning, enumerating good assignments
// and intersecting up to six row constraints. No external libraries.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <stdexcept>

using Mask = std::uint64_t;
using std::vector;
std::array<int, 6> x;
std::array<int, 64> value;
Mask good[64][7];
int n;
long long checked, difficult;

bool obstruction(const vector<Mask>& sets, Mask valid, int budget) {
    if (!valid) return true;
    if (budget == 0) return false;
    // A cover must violate the first assignment that is still feasible.
    Mask one = valid & (Mask(0) - valid);
    for (Mask ok : sets)
        if (!(one & ok) && obstruction(sets, valid & ok, budget-1)) return true;
    return false;
}

void test(int denom) {
    checked++;
    int m = 1 << n;
    Mask full = ~Mask(0) >> (64-m);
    Mask valid = full;
    vector<Mask> constraints;
    for (int row = 1; row < m; row++) {
        value[row] = value[row & (row-1)] + x[__builtin_ctz(row)];
        int z = value[row];
        if ((z % (2*denom)) != denom) continue;
        Mask ok = good[row][z / (2*denom)];
        if (ok != full) {
            valid &= ok;
            constraints.push_back(ok);
        }
    }
    if (!valid) {
        difficult++;
        if (obstruction(constraints, full, 6)) throw std::runtime_error("found cover");
    }
}

void visit(int denom, int pos, int hi) {
    if (pos == n) return test(denom);
    for (int v = hi; v >= 1; v--) {
        x[pos] = v;
        visit(denom, pos+1, v);
    }
}

int main() {
    const int limit[] = {0,1,1,2,3,6,14};
    for (n=1; n<=6; ++n) {
        for (auto& row : good) std::fill(row, row+7, 0);
        for (int row=1; row<(1<<n); ++row) {
            for (int a=0; a<(1<<n); a++) {
                int k = __builtin_popcount(a & row);
                for (int j=0; j<=6; j++)
                    if (k==j || k==j+1) good[row][j] |= Mask(1) << a;
            }
        }
        checked = difficult = 0;
        for (int denom=1; denom<=limit[n]; ++denom) visit(denom, 0, 2*denom-1);
        std::cout << n << " columns, " << checked << " vectors, "
                  << difficult << " requiring cover search, none obstructed\n";
    }
}
