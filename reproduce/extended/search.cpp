// Exhaustive BSW search with square-scaling normalization and proven trace identities.
// Supports q == 3 (mod 4), 7 <= q <= 4095. No probabilistic pruning.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>
using namespace std;
int q,m,DW,FW;
struct Bits {
    array<uint64_t,32> w{};
    void set(int j){w[j/64]|=uint64_t(1)<<(j%64);}
    bool empty()const{for(int k=0;k<DW;++k)if(w[k])return false;return true;}
    int count()const{int n=0;for(int k=0;k<DW;++k)n+=__builtin_popcountll(w[k]);return n;}
    int pop(){for(int k=0;k<DW;++k)if(w[k]){int b=__builtin_ctzll(w[k]);w[k]&=w[k]-1;return 64*k+b;}return -1;}
    Bits intersect(const Bits& b)const{Bits r;for(int k=0;k<DW;++k)r.w[k]=w[k]&b.w[k];return r;}
    void unite(const Bits& b){for(int k=0;k<DW;++k)w[k]|=b.w[k];}
};
struct Domain{int row;Bits bits;};
vector<int>A,B,chi,inv,chosen;
vector<vector<int>>sub,mul;
vector<array<uint64_t,64>>negative_difference;
array<uint64_t,64>negative_chi{};
unordered_map<int,array<Bits,2>>mask_cache;
vector<vector<int>>solutions;
vector<pair<int,int>>selected;
vector<uint64_t>nodes;
uint64_t empty_prunes=0,union_prunes=0,pair_trace_prunes=0,triple_trace_prunes=0;
uint64_t normalization_rejections=0,root_trace_rejections=0,root_branches=0;
bool use_triples=true;
uint64_t probe_rejections=0;

bool pair_trace_zero(int a,int b,int c,int d){
    int negatives=0;
    for(int k=0;k<FW;++k)
        negatives+=__builtin_popcountll(negative_chi[k]^negative_difference[a][k]
                  ^negative_difference[b][k]^negative_difference[c][k]^negative_difference[d][k]);
    for(int t:array<int,5>{0,a,b,c,d}){
        int k=t/64,j=t%64;
        negatives-=((negative_chi[k]^negative_difference[a][k]^negative_difference[b][k]
                    ^negative_difference[c][k]^negative_difference[d][k])>>j)&1;
    }
    return negatives==(q-5)/2;
}
bool triple_trace_zero(int a,int b,int c,int d,int e,int f){
    int negatives=0;
    for(int k=0;k<FW;++k)
        negatives+=__builtin_popcountll(negative_difference[a][k]^negative_difference[b][k]
                  ^negative_difference[c][k]^negative_difference[d][k]
                  ^negative_difference[e][k]^negative_difference[f][k]);
    for(int t:array<int,6>{a,b,c,d,e,f}){
        int k=t/64,j=t%64;
        negatives-=((negative_difference[a][k]^negative_difference[b][k]
                    ^negative_difference[c][k]^negative_difference[d][k]
                    ^negative_difference[e][k]^negative_difference[f][k])>>j)&1;
    }
    // Sum over F_q is -1; the contribution at infinity is +1.
    return negatives==(q-5)/2;
}
array<Bits,2> compatibility_masks(int i,int j){
    int key=i*m+j;
    auto found=mask_cache.find(key);
    if(found!=mask_cache.end())return found->second;
    int a=A[i],b=B[j];array<Bits,2>result;
    for(int l=0;l<m;++l){
        int d=B[l],sign=chi[sub[a][d]]*chi[sub[b][d]];
        if(sign==1)result[0].set(l);
        else if(sign==-1)result[1].set(l);
    }
    mask_cache.emplace(key,result);return result;
}
void validate_leaf(const vector<int>&assignment){
    vector<int>psi(q,0);
    for(int i=0;i<m;++i){
        int a=A[i],b=assignment[i];
        if(psi[a]||psi[b])throw runtime_error("Repeated endpoint");
        psi[a]=b;psi[b]=a;
    }
    for(int x=1;x<q;++x){
        if(psi[psi[x]]!=x||chi[psi[x]]!=-chi[x])throw runtime_error("Invalid involution");
        for(int y=1;y<q;++y)if(y!=x&&y!=psi[x]){
            int v=mul[sub[x][y]][sub[x][psi[y]]];
            v=mul[v][sub[psi[x]][y]];v=mul[v][sub[psi[x]][psi[y]]];
            if(chi[v]!=-1)throw runtime_error("Original hypothesis fails");
        }
    }
}
vector<Domain> constrain(const vector<Domain>& domains,size_t best,int j,bool& failed,
                         bool count_prunes,const pair<int,int>& root){
    int i=domains[best].row,a=A[i],b=B[j];
    auto masks=compatibility_masks(i,j);
    vector<Domain> next;
    next.reserve(domains.size()-1);
    Bits all;
    failed=false;
    for(size_t k=0;k<domains.size();++k)if(k!=best){
        int r=domains[k].row,c=A[r];
        int sign=chi[sub[a][c]]*chi[sub[b][c]];
        Bits candidates;
        if(sign)candidates=domains[k].bits.intersect(masks[sign==1?1:0]);
        Bits kept;
        while(!candidates.empty()){
            int l=candidates.pop(),d=B[l];
            if(!pair_trace_zero(a,b,c,d)){
                if(count_prunes)++pair_trace_prunes;
                continue;
            }
            if(use_triples&&!triple_trace_zero(root.first,root.second,a,b,c,d)){
                if(count_prunes)++triple_trace_prunes;
                continue;
            }
            kept.set(l);
        }
        if(kept.empty()){
            if(count_prunes)++empty_prunes;
            failed=true;
            return next;
        }
        next.push_back({r,kept});
        all.unite(kept);
    }
    if(all.count()<int(next.size())){
        if(count_prunes)++union_prunes;
        failed=true;
    }
    return next;
}
size_t smallest_domain(const vector<Domain>& domains){
    size_t best=0;
    int size=domains[best].bits.count();
    for(size_t k=1;k<domains.size();++k){
        int count=domains[k].bits.count();
        if(count<size){best=k;size=count;}
    }
    return best;
}
bool has_probe_extension(const vector<Domain>& domains,const pair<int,int>& root){
    if(domains.empty())return true;
    size_t best=smallest_domain(domains);
    Bits options=domains[best].bits;
    while(!options.empty()){
        int choice=options.pop();
        bool failed;
        auto next=constrain(domains,best,choice,failed,false,root);
        if(!failed&&has_probe_extension(next,root))return true;
    }
    return false;
}
void search(const vector<Domain>&domains,int depth){
    ++nodes[depth];
    if(domains.empty()){
        vector<int>assignment(m);for(int i=0;i<m;++i)assignment[i]=B[chosen[i]];
        validate_leaf(assignment);solutions.push_back(std::move(assignment));return;
    }
    size_t best=smallest_domain(domains);
    int i=domains[best].row,a=A[i];
    Bits options=domains[best].bits;
    while(!options.empty()){
        int j=options.pop(),b=B[j];
        bool failed;
        auto next=constrain(domains,best,j,failed,true,selected.front());
        if(failed)continue;
        chosen[i]=j;selected.push_back({a,b});search(next,depth+1);selected.pop_back();
    }
}
int main(int argc,char**argv){
    try{
        ios::sync_with_stdio(false);
        cin.tie(nullptr);
        bool prime_field=false;
        for(int i=1;i<argc;++i){
            string option=argv[i];
            if(option=="--no-triples")use_triples=false;
            else if(option=="--prime")prime_field=true;
            else throw runtime_error("Unknown option");
        }
        cin>>q>>m;
        if(q<7||q%4!=3||q>4095||m!=(q-1)/2)throw runtime_error("Unsupported field size");
        DW=(m+63)/64;FW=(q+63)/64;
        A.resize(m);B.resize(m);chi.resize(q);inv.resize(q);
        for(int&v:A)cin>>v;for(int&v:B)cin>>v;for(int&v:chi)cin>>v;for(int&v:inv)cin>>v;
        sub.assign(q,vector<int>(q));mul=sub;
        if(prime_field){
            for(int d=2;d*d<=q;++d)
                if(q%d==0)throw runtime_error("Expected a prime field");
            for(int a=0;a<q;++a)for(int b=0;b<q;++b){
                sub[a][b]=(a-b+q)%q;
                mul[a][b]=a*b%q;
            }
        }else{
            for(auto&row:sub)for(int&v:row)cin>>v;
            for(auto&row:mul)for(int&v:row)cin>>v;
        }
        if(!cin||A.front()!=1)throw runtime_error("Invalid input");
        negative_difference.resize(q);
        for(int a=0;a<q;++a)for(int t=0;t<q;++t)
            if(chi[sub[t][a]]==-1)negative_difference[a][t/64]|=uint64_t(1)<<(t%64);
        for(int t=0;t<q;++t)if(chi[t]==-1)negative_chi[t/64]|=uint64_t(1)<<(t%64);
        chosen.assign(m,-1);nodes.assign(m+1,0);
        for(int j0=0;j0<m;++j0){
            ++root_branches;int b0=B[j0];vector<Domain>initial;Bits all;bool failed=false;
            vector<int> rows;
            rows.reserve(m-1);
            // Try rows where the root inversion cannot pass normalization first.
            vector<int> other_rows;
            for(int i=1;i<m;++i){
                int a=A[i];
                if(q>31 && mul[b0][inv[mul[a][a]]]<b0)rows.push_back(i);
                else other_rows.push_back(i);
            }
            rows.insert(rows.end(),other_rows.begin(),other_rows.end());
            for(int i:rows){
                int a=A[i],left=chi[sub[1][a]]*chi[sub[b0][a]];Bits candidates;
                for(int j=0;j<m;++j){
                    int b=B[j];if(b==b0)continue;
                    if(mul[b][inv[a]]<b0){++normalization_rejections;continue;}
                    if(left*chi[sub[1][b]]*chi[sub[b0][b]]!=-1)continue;
                    if(!pair_trace_zero(1,b0,a,b)){++root_trace_rejections;continue;}
                    candidates.set(j);
                }
                if(candidates.empty()){++empty_prunes;failed=true;break;}
                initial.push_back({i,candidates});all.unite(candidates);
                // A full assignment must extend a compatible assignment on
                // these six rows, so test them before forming more domains.
                if(q>31 && b0!=B.front() && initial.size()==6 && !has_probe_extension(initial,{1,b0})){
                    ++probe_rejections;
                    failed=true;
                    break;
                }
            }
            if(failed)continue;
            if(all.count()<m-1){++union_prunes;continue;}
            chosen[0]=j0;selected={{1,b0}};search(initial,1);
        }
        sort(solutions.begin(),solutions.end());
        cout<<"{\"canonical_solutions_on_squares\":[";
        for(size_t i=0;i<solutions.size();++i){if(i)cout<<',';cout<<'[';
            for(int j=0;j<m;++j){if(j)cout<<',';cout<<solutions[i][j];}cout<<']';}
        cout<<"],\"nodes_by_depth\":[";
        for(size_t i=0;i<nodes.size();++i){if(i)cout<<',';cout<<nodes[i];}
        cout<<"],\"prunes\":{\"empty_domain\":"<<empty_prunes
            <<",\"insufficient_union\":"<<union_prunes<<",\"pair_trace\":"<<pair_trace_prunes
            <<",\"triple_trace\":"<<triple_trace_prunes
            <<",\"root_trace\":"<<root_trace_rejections
            <<",\"probe\":"<<probe_rejections
            <<",\"normalization\":"<<normalization_rejections<<"},\"root_branches\":"<<root_branches
            <<",\"triple_trace_enabled\":"<<(use_triples?"true":"false")<<"}\n";
    }catch(const exception&e){cerr<<e.what()<<'\n';return 1;}
}
