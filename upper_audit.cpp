// Exact census for the six-colour construction in upper.tex. C++20.
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>

using Mask = std::uint64_t;

namespace {
int colour(int v, int w, int d) {
    // v < w, with z last. A_0,A_1,A_2,B_0,B_1,B_2 have size d.
    int i = v / d % 3, j = w / d % 3;
    bool a = v < 3*d, b = w < 3*d;
    if (w == 6*d) return a ? 3 + (2*i+1)%3 : (2*i)%3;
    if (a != b) {
        if (j == (i+1)%3 && v%d == w%d) return (2*i)%3;
        return 3 + (i+j)%3;
    }
    if (!a) {
        if (i == j && (v%d)/2 == (w%d)/2) return 3 + (2*i+2)%3;
        if (i != j && v%d == w%d) return (i+j+1)%3;
    }
    return (i+j)%3;
}

Mask nb[61][6];
Mask take(Mask &set) {
    Mask first = set & -set;
    set ^= first;
    return first;
}

std::int64_t extend(int start, int last, Mask left, unsigned colours) {
    // Choose a path of four edges, then intersect neighbour sets for the last vertex.
    std::int64_t count = 0;
    if (std::popcount(colours)==2) {
        int c = std::countr_zero(colours), e = std::bit_width(colours)-1;
        return std::popcount(left & nb[last][c] & nb[start][e])
             + std::popcount(left & nb[last][e] & nb[start][c]);
    }
    for (unsigned cs=colours; cs; cs &= cs-1) {
        int c=std::countr_zero(cs);
        Mask choices = nb[last][c] & left;
        while (choices) {
            Mask x=take(choices);
            count += extend(start, std::countr_zero(x), left ^ x, colours ^ (1u<<c));
        }
    }
    return count;
}

std::int64_t count_cycles(int d) {
    int n = 6*d+1;
    for (auto& row : nb) for (auto& set : row) set=0;
    for (int v=0; v<n; ++v) for (int w=v+1; w<n; ++w) {
        int c = colour(v,w,d);
        if (c<0 || c>=6) throw std::logic_error("colour range");
        nb[v][c] |= Mask(1)<<w;
        nb[w][c] |= Mask(1)<<v;
    }
    for (int v=0; v<n; ++v) for (auto set : nb[v])
        if (std::popcount(set)!=d) throw std::logic_error("unbalanced");
    Mask left=(Mask(1)<<n)-1;
    std::int64_t twice=0;
    while (std::popcount(left)>=6) {
        int start=std::countr_zero(take(left));  // minimum vertex
        twice+=extend(start,start,left,63);
    }
    if (twice%2) throw std::logic_error("orientation count");
    return twice/2;
}
}  // namespace

int main() {
    for (int d=2; d<=10; d+=2) std::cout << d << " " << count_cycles(d) << std::endl;
}
