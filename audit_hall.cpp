// Independent audit of the cut lemma. No imports from the candidate checker.
// Build with clang++ -O3 -std=c++17 audit_hall.cpp -o audit-hall
#include <algorithm>
#include <array>
#ifdef NDEBUG
#error This audit requires assertions to be enabled.
#endif
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <utility>
#include <vector>
using namespace std;
using I = uint64_t;
using Pair = pair<int,int>;
using Col = array<int,4>;
using Support = vector<Col>;
using Perm = array<int,6>;
constexpr int E=(1<<15)-1, A=7, B=11; // A,B are vertex sets here
constexpr int reps[]={4060,2012,1884,5907,760,1880,5905,632,662,684,692,920,60,106,120,616,657,7,35,37,44,656,36,3,1,0};
int bit[6][6], vertices[15], kind[E+1]={};
int nb[E+1][6]; // with loops
vector<Perm> perms;
int pc(I x) {return __builtin_popcountll(x);}
int lo(I x) {assert(x); return __builtin_ctzll(x);}
int cut(int S) {
    int g=0;
    for(int e=0;e<15;e++) if(pc(vertices[e]&S)==1) g|=1<<e;
    return g;
}
int relabel(int g,const Perm &p) {
    int h=0;
    for(int i=0;i<6;i++) for(int j=0;j<i;j++)
        if(g&bit[i][j]) h|=bit[p[i]][p[j]];
    return h;
}
int relabel_set(int S,const Perm &p) {
    int T=0;
    for(int i=0;i<6;i++) if(S>>i&1) T|=1<<p[i];
    return T;
}
void setup() {
    int t=0;
    for(int i=0;i<6;i++) for(int j=i+1;j<6;j++) {
        bit[i][j]=bit[j][i]=1<<t;
        vertices[t++]=(1<<i)|(1<<j);
    }
    for(int g=0;g<=E;g++) for(int i=0;i<6;i++) for(int j=0;j<6;j++)
        if(i==j || (bit[i][j]&g)) nb[g][i]|=1<<j;
    Perm p={0,1,2,3,4,5};
    do {
        perms.push_back(p);
        for(int m:reps) {
            int g=relabel(m,p);
            assert(!kind[g]||kind[g]==m);
            kind[g]=m;
        }
    } while(next_permutation(p.begin(),p.end()));
    assert(perms.size()==720 && cut(A)==4060 && cut(B)==13242);
    int n=1;
    for(int i=1;i<=E;i++) n+=bool(kind[i]);
    cout<<"Labelled D graphs: "<<n<<endl;
    for(int m:{4060,2012,1884,1880,920}) {
        for(int S=1;S<64;S+=2) if((m&cut(S))==m)
            assert(S==A || (m==920 && S==B));
        assert((m&cut(A))==m && (m!=920 || (m&cut(B))==m));
        if(m==1880 || m==920) {
            int i0=0, i2=0;
            for(auto p:perms) if(relabel(m,p)==m) {
                i0|=1<<p[0]; i2|=1<<p[2];
            }
            assert(i0==(m==920?51:63) && i2==(m==920?12:63));
        }
    }
}
// forbidden[m][i] contains edges j which, together with i and an edge of m,
// use all six colours. Enumerate triples of disjoint pairs by their union.
struct Conflict {
    int forb[15]={};
    explicit Conflict(int m) {
        for(int i=0;i<15;i++) for(int j=0;j<15;j++)
            for(int k=0;k<15;k++) if((m>>k&1) && (vertices[i]|vertices[j]|vertices[k])==63)
                forb[i]|=1<<j;
    }
    int blocked(int a) const {
        int b=0;
        for(;a;a&=a-1) b|=forb[lo(a)];
        return b;
    }
};
// If N(S) is tight every colour outside S must avoid N(S).
// Returns false for a Hall obstruction or failure of a root requirement.
struct Rules {
    int m,a,b, trigger=-1, k=-1, r=-1, s=-1;
    bool viable(Support &v,int n) const {
        size_t prev;
        do {
            prev=v.size();
            if(!prev) return false;
            bool need=trigger>=0;
            int missing[6]={m,a,r,b,s,-1}; // 01 02 03 12 13 23
            for(auto c:v) {
                if(c[0]==trigger && c[1]==trigger && c[2]==k) need=false;
                missing[0]&=~bit[c[0]][c[1]];
                missing[1]&=~bit[c[0]][c[2]];
                missing[3]&=~bit[c[1]][c[2]];
                if(r>=0) missing[2]&=~bit[c[0]][c[3]];
                if(s>=0) missing[4]&=~bit[c[1]][c[3]];
            }
            if(need) return false;
            for(int rem:missing) if(rem>0) return false;
            for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) {
                int row[6]={}, hop[64]={}, keep[6]={};
                for(auto c:v) row[c[i]]|=1<<c[j];
                int seen=0;
                for(int h=0;h<6;h++) {
                    if(!row[h]) return false;
                    seen|=row[h]; keep[h]=row[h];
                }
                if(seen!=63) return false;
                for(int S=1;S<63;S++) {
                    int y=hop[S]=hop[S&(S-1)]|row[lo(S)];
                    if(pc(y)<pc(S)) return false;
                    if(pc(y)==pc(S)) for(int z=63^S;z;z&=z-1)
                        keep[lo(z)]&=~y;
                }
                if(!equal(row,row+6,keep)) {
                    v.erase(remove_if(v.begin(),v.end(),[&](Col c){
                        return !(keep[c[i]]>>c[j]&1);}),v.end());
                }
            }
        } while(prev!=v.size());
        return true;
    }
};
Support base(int m,int a,int b,int loops,int loopa=63,int loopb=63) {
    Support v;
    for(int i=0;i<6;i++) for(int j=0;j<6;j++) for(int k=0;k<6;k++)
        if((i==j?(loops>>i&1):(bit[i][j]&m)) &&
           (i==k?(loopa>>i&1):(bit[i][k]&a)) &&
           (j==k?(loopb>>j&1):(bit[j][k]&b)))
              v.push_back({i,j,k,0});
    return v;
}
struct Extension {
    // All maximal cliques on the 45 prospective edges of xu,yu,zu,
    // with adjacency iff two edges may coexist. No lattice identities.
    I adj[45];
    Rules rules;
    Support root,buffer;
    vector<Support> valid;
    long long leaves=0;
    Extension(Rules rules,Support v):rules(rules),root(v) {
        for(int i=0;i<45;i++) adj[i]=((I(1)<<45)-1)^(I(1)<<i);
        for(int i:{0,1,2}) {
            int x=i==2?15:0, y=i==0?15:30;
            Conflict F(i==0?rules.m:(i==1?rules.a:rules.b));
            for(int j=0;j<15;j++) for(int k=0;k<15;k++) if(F.forb[j]>>k&1) {
                adj[x+j]^=I(1)<<(y+k);
                adj[y+k]^=I(1)<<(x+j);
            }
        }
    }
    void test(I R) {
        ++leaves;
        int r=R&E, s=(R>>15)&E, t=(R>>30)&E;
        buffer.clear();
        for(auto c:root) {
            int H=nb[r][c[0]]&nb[s][c[1]]&nb[t][c[2]];
            for(;H;H&=H-1) {c[3]=lo(H); buffer.push_back(c);}
        }
        if(rules.viable(buffer,4)) valid.push_back(buffer);
    }
    void bk(I R,I P,I X) {
        if(!(P|X)) {test(R);return;}
        if(!P) return;
        int pivot=lo(P|X), count=pc(adj[pivot]&P);
        for(I u=P|X;u;u&=u-1) {
            int score=pc(adj[lo(u)]&P);
            if(score>count) {pivot=lo(u);count=score;}
        }
        for(I cand=P&~adj[pivot];cand;cand&=cand-1) {
            int v=lo(cand); I b=I(1)<<v;
            bk(R|b,P&adj[v],X&adj[v]);
            P^=b; X|=b;
        }
    }
    bool survives() {
        bk(0,(I(1)<<45)-1,0);
        while(!valid.empty()) {
            int coverage[6][6][6]={};
            for(auto &row:valid) for(auto c:row) coverage[c[0]][c[1]][c[2]]|=1<<c[3];
            auto fails=[&](Col c){return coverage[c[0]][c[1]][c[2]]!=63;};
            size_t old=root.size();
            root.erase(remove_if(root.begin(),root.end(),fails),root.end());
            if(!rules.viable(root,3)) return false;
            if(old==root.size()) return true;
            bool left[6][6][6]={};
            for(auto c:root) left[c[0]][c[1]][c[2]]=true;
            for(auto& row:valid) {
                row.erase(remove_if(row.begin(),row.end(),[&](Col c){
                    return !left[c[0]][c[1]][c[2]];}),row.end());
                if(!rules.viable(row,4)) row.clear();
            }
            valid.erase(remove_if(valid.begin(),valid.end(),[](auto&row){return row.empty();}),valid.end());
        }
        return false;
    }
};
void stage(int m,int loops,int i=-1,int k=-1) {
    auto allowed=[&](int g){
        if(!kind[g]&&g) return false;
        if((m==1880||m==920) && (kind[g]==4060||kind[g]==2012||kind[g]==1884)) return false;
        if(m==920&&kind[g]==1880) return false;
        if(i>=0) return bool(g&bit[i][k]);
        return (g&cut(A)) && (m!=920 || (g&cut(B)));
    };
    vector<int> graphs;
    for(int g=0;g<=E;g++) if(allowed(g)) graphs.push_back(g);
    Conflict ban(m);
    set<Pair> raw, orbit;
    for(int a:graphs) {
        int f=ban.blocked(a);
        for(int b:graphs) if(!(f&b)) {
            auto cols=base(m,a,b,loops);
            if(Rules{m,a,b,i,k}.viable(cols,3)) raw.insert({a,b});
        }
    }
    // Quotient only AFTER the full labelled test. Check closure of survivors.
    for(auto [a,b]:raw) {
        Pair least{a,b};
        for(auto p:perms) if(relabel(m,p)==m && (i<0 || (p[i]==i && p[k]==k))) {
            assert(relabel_set(loops,p)==loops);
            int c=relabel(a,p),d=relabel(b,p);
            assert(raw.count({c,d}) && raw.count({d,c}));
            least=min(least,Pair{c,d}); least=min(least,Pair{d,c});
        }
        orbit.insert(least);
    }
    cout<<"stage "<<m<<" loops="<<loops<<" labelled="<<raw.size()<<" orbits="<<orbit.size();
    if(m==1880&&i==0) {
        assert((orbit==set<Pair>{{1112,28715}}));
        assert((raw==set<Pair>{{1112,28715},{28715,1112}}));
        cout<<" exception (1112,28715)"<<endl; return;
    }
    long long leaves=0; int survivors=0, nskip=0;
    for(auto [a,b]:raw) {
        auto cols=base(m,a,b,loops,(m==920&&i<0&&kind[a]==920)?0:63,(m==920&&i<0&&kind[b]==920)?0:63);
        Rules rules{m,a,b,i,k};
        if(!rules.viable(cols,3)) {++nskip;continue;}
        Extension ext(rules,cols);
        if(ext.survives()) {
            cout<<" survivor "<<a<<","<<b;
            ++survivors;
        }
        leaves+=ext.leaves;
    }
    cout<<" after extra loop bans="<<raw.size()-nskip<<" cliques="<<leaves<<" survivors="<<survivors<<endl;
    assert(!survivors);
}
vector<Pair> exclusive(int P,int Q,bool saturation) {
    vector<Pair> out;
    Conflict F(920);
    int across=cut(P);
    // Enumerate all graphs on the bipartition. Check independent classification.
    for(int a=0;a<=E;a++) if((a&across)==a) {
        int cover=0;
        for(int e=0;e<15;e++) for(int f=0;f<e;f++) for(int g=0;g<f;g++)
            if((vertices[e]|vertices[f]|vertices[g])==63) {
                int M=(1<<e)|(1<<f)|(1<<g);
                if((M&a)==M) cover|=M;
            }
        if(!a || cover!=a) continue;
        int t=kind[a];
        assert(t==4060||t==2012||t==1884||t==1880||t==920||t==656);
        if(t!=656&&t!=920) continue;
        if(t==920) {
            int edge=0;
            for(int i=0;i<6;i++) if(pc(nb[a][i])==2) edge|=1<<i;
            assert(pc(edge)==2 && pc(P&edge)==1);
            if(pc(edge&(A^B))==1) {
                int R=P^edge,H=Q^R;
                assert(pc(H)==2 && ((P&H)==0 || (P&H)==H) && (a&cut(R))==a);
                if(saturation) continue;
            }
        }
        for(int b=0;b<=E;b++) if(!(b&across) && (b&cut(Q)) && !(b&F.blocked(a))) {
            auto v=base(920,a,b,0,0);
            if(Rules{920,a,b}.viable(v,3)) out.push_back({a,b});
        }
    }
    return out;
}
void opposite(bool saturation) {
    auto first=exclusive(A,B,saturation), second=exclusive(B,A,saturation);
    int left=0;
    for(auto [a,b]:first) {
        Conflict F(a), G(b);
        for(auto [s,r]:second) {
            int f=F.blocked(r)|G.blocked(s);
            Support v;
            for(auto c:base(920,a,b,0,0)) for(int l=0;l<6;l++)
                if((bit[c[1]][l]&s) && (c[0]==l || (bit[c[0]][l]&r)) && !(bit[c[2]][l]&f)) {
                    c[3]=l; v.push_back(c);
                }
            if(Rules{920,a,b,-1,-1,r,s}.viable(v,4)) ++left;
        }
    }
    cout<<(saturation?"opposite ":"control without saturation ")<<first.size()<<" x "<<second.size()<<" survivors="<<left<<endl;
    if(saturation) assert(!left);
}
int main() {
    setup();
    for(int m:{4060,2012,1884}) stage(m,0);
    stage(1880,63,0,4); stage(1880,0);
    stage(920,63,2,3); stage(920,51,0,2); stage(920,0);
    opposite(true);
    opposite(false);
}
