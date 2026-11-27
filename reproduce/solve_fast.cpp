// Exact C++17 acceleration of the search in solve.py, for m <= 192.
// Input: q, m, A, B, chi, subtraction table, multiplication table.
// Output: JSON with all solutions, depth counts, and prune counts.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <algorithm>
using namespace std;

struct Bits {
    array<uint64_t,3> w{};
    void set(int j) { w[j/64] |= uint64_t(1) << (j%64); }
    int count() const {
        return __builtin_popcountll(w[0])+__builtin_popcountll(w[1])+__builtin_popcountll(w[2]);
    }
    bool empty() const { return !(w[0]|w[1]|w[2]); }
    Bits intersect(const Bits& b) const {
        Bits r;
        for(int k=0;k<3;++k) r.w[k]=w[k]&b.w[k];
        return r;
    }
    void unite(const Bits& b) { for(int k=0;k<3;++k) w[k]|=b.w[k]; }
    int pop() {
        for(int k=0;k<3;++k) if(w[k]) {
            int j=__builtin_ctzll(w[k]);
            w[k]&=w[k]-1;
            return 64*k+j;
        }
        return -1;
    }
};
struct Domain { int row; Bits bits; };

int q,m;
vector<int> A,B,chi,chosen;
vector<vector<int>> sub,mul;
vector<array<Bits,2>> value_masks;
vector<vector<unsigned char>> mask_choice;
vector<uint64_t> nodes;
uint64_t empty_prunes=0,union_prunes=0;
vector<vector<int>> solutions;

void check_original(const vector<int>& assignment) {
    vector<int> psi(q,0);
    for(int i=0;i<m;++i) {
        int a=A[i],b=assignment[i];
        if(psi[a] || psi[b]) throw runtime_error("repeated endpoint");
        psi[a]=b; psi[b]=a;
    }
    for(int x=1;x<q;++x) {
        if(!psi[x] || psi[psi[x]]!=x || chi[psi[x]]!=-chi[x])
            throw runtime_error("involution check failed");
        for(int y=1;y<q;++y) if(y!=x && y!=psi[x]) {
            int value=mul[sub[x][y]][sub[x][psi[y]]];
            value=mul[value][sub[psi[x]][y]];
            value=mul[value][sub[psi[x]][psi[y]]];
            if(chi[value]!=-1) throw runtime_error("original condition failed");
        }
    }
}

void search(const vector<Domain>& domains,int depth) {
    ++nodes[depth];
    if(domains.empty()) {
        vector<int> assignment(m);
        for(int i=0;i<m;++i) assignment[i]=B[chosen[i]];
        check_original(assignment);
        solutions.push_back(std::move(assignment));
        return;
    }
    size_t best=0;
    for(size_t k=1;k<domains.size();++k)
        if(domains[k].bits.count()<domains[best].bits.count()) best=k;
    int i=domains[best].row;
    Bits values=domains[best].bits;
    while(!values.empty()) {
        int j=values.pop(),vertex=i*m+j;
        vector<Domain> next;
        next.reserve(domains.size()-1);
        Bits all;
        bool failed=false;
        for(size_t k=0;k<domains.size();++k) if(k!=best) {
            int r=domains[k].row;
            unsigned char selector=mask_choice[vertex][r];
            Bits mask;
            if(selector<2) mask=value_masks[vertex][selector];
            Bits candidates=domains[k].bits.intersect(mask);
            if(candidates.empty()) { ++empty_prunes; failed=true; break; }
            next.push_back({r,candidates});
            all.unite(candidates);
        }
        if(failed) continue;
        if(all.count()<int(next.size())) { ++union_prunes; continue; }
        chosen[i]=j;
        search(next,depth+1);
    }
}

int main() {
    try {
        cin >> q >> m;
        if(q<3 || q%2==0 || m!=(q-1)/2 || m>192)
            throw runtime_error("unsupported field size");
        A.resize(m); B.resize(m); chi.resize(q);
        for(int& a:A) cin>>a;
        for(int& b:B) cin>>b;
        for(int& c:chi) cin>>c;
        sub.assign(q,vector<int>(q)); mul=sub;
        for(auto& row:sub) for(int& value:row) cin>>value;
        for(auto& row:mul) for(int& value:row) cin>>value;
        if(!cin) throw runtime_error("incomplete field input");
        value_masks.resize(m*m);
        mask_choice.assign(m*m,vector<unsigned char>(m,2));
        for(int i=0;i<m;++i) for(int j=0;j<m;++j) {
            int a=A[i],b=B[j],v=i*m+j;
            for(int k=0;k<m;++k) {
                int d=B[k],sign=chi[sub[a][d]]*chi[sub[b][d]];
                if(sign==1) value_masks[v][0].set(k);
                if(sign==-1) value_masks[v][1].set(k);
            }
            for(int r=0;r<m;++r) {
                int c=A[r],sign=chi[sub[a][c]]*chi[sub[b][c]];
                mask_choice[v][r]=sign==1 ? 1 : sign==-1 ? 0 : 2;
            }
        }
        chosen.assign(m,-1); nodes.assign(m+1,0);
        vector<Domain> initial;
        Bits full; for(int j=0;j<m;++j) full.set(j);
        for(int i=0;i<m;++i) initial.push_back({i,full});
        search(initial,0);
        sort(solutions.begin(),solutions.end());
        cout << "{\"nodes_by_depth\":[";
        for(size_t i=0;i<nodes.size();++i) { if(i) cout<<','; cout<<nodes[i]; }
        cout << "],\"prunes\":{\"empty_domain\":" << empty_prunes
             << ",\"insufficient_union\":" << union_prunes << "},\"all_solutions_on_squares\":[";
        for(size_t i=0;i<solutions.size();++i) {
            if(i) cout<<',';
            cout<<'[';
            for(int j=0;j<m;++j) { if(j) cout<<','; cout<<solutions[i][j]; }
            cout<<']';
        }
        cout << "]}\n";
    } catch(const exception& e) { cerr<<e.what()<<'\n'; return 1; }
}
