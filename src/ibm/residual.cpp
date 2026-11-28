// For each first-cut mask deferred to this shard, search the other two cuts
// and test four-way assignments under the budget and capacity limits.
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>
using Mask = uint64_t;
using Domain = unsigned;
using State = std::array<Domain,64>;
using Cuts = std::array<Mask,3>;
struct Cell { int row, col; };
static std::vector<Cell> cells;
static std::vector<Mask> profiles;
static std::unordered_set<Mask> present;
static int nr,nv,cap,budget;
static int paint[65536], minfee[65536], pop[16], flags[16];
static Domain compatible[16], initial[8];
static std::vector<int> owner;
static std::ofstream witness;
static uint64_t pairs_checked, triples_checked, nodes;
static void tables(){
    for(int p=1;p<16;p++){
        int flag=0;
        int halves[]={3,5,9};
        for(int k=0;k<3;k++) if((p&halves[k])&&(p&(15^halves[k]))) flag |= 1<<k;
        flags[p]=flag; initial[flag] |= 1u<<p;
        pop[p]=std::popcount((unsigned)p);
        for(int q=1;q<16;q++) if(p&q) compatible[p] |= 1u<<q;
    }
    minfee[0]=10000;
    for(unsigned s=1;s<65536;s++){
        auto rest=s&(s-1); int p=std::countr_zero(s);
        paint[s]=paint[rest]|p;
        minfee[s]=std::min(minfee[rest],pop[p]-1);
    }
}
static bool place(int e,const std::vector<int>& allowed, std::array<std::vector<int>,4>& bins, int& seen){
    for(int k=0;k<4;k++) if((allowed[e]>>k&1)&&!(seen>>k&1)){
        seen|=1<<k;
        if((int)bins[k].size()<cap){ bins[k].push_back(e); owner[e]=k; return true; }
        for(int &prior:bins[k]) if(place(prior,allowed,bins,seen)){ prior=e; owner[e]=k; return true; }
    }
    return false;
}
static bool search(State s){
    nodes++;
    bool change;
    do{
        change=false;
        for(auto [u,v]:cells){
            auto a=s[u]&compatible[paint[s[v]]];
            if(!a) return false;
            auto b=s[v]&compatible[paint[a]];
            if(!b) return false;
            if(a!=s[u] || b!=s[v]) change=true;
            s[u]=a;s[v]=b;
        }
        int lb=0; for(int v=0;v<nv;v++) lb+=minfee[s[v]];
        if(lb>budget) return false;
        if(lb==budget){
            for(int v=0;v<nv;v++) if((s[v]&(1u<<15)) && (s[v]&~(1u<<15))){
                s[v]&=~(1u<<15); change=true;
            }
        }
    }while(change);
    int hist[16]={};
    for(auto [u,v]:cells) hist[paint[s[u]]&paint[s[v]]]++;
    for(int bit=1;bit<16;bit<<=1)
        for(int q=0;q<16;q++) if(q&bit) hist[q]+=hist[q^bit];
    for(int q=0;q<15;q++) if(hist[q]>cap*pop[q]) return false;
    int pick=-1, count=16;
    for(int v=0;v<nv;v++){
        int n=std::popcount(s[v]);
        if(n>1 && n<count){count=n;pick=v;}
    }
    if(pick>=0){
        for(unsigned options=s[pick]; options; options&=options-1){
            State next=s; next[pick]=options&-options;
            if(search(next)) return true;
        }
        return false;
    }
    std::vector<int> allowed;
    for(auto [u,v]:cells) allowed.push_back(paint[s[u]]&paint[s[v]]);
    owner.resize(cells.size());
    std::array<std::vector<int>,4> bins;
    for(int e=0;e<(int)cells.size();e++){ int seen=0; if(!place(e,allowed,bins,seen)) std::abort(); }
    int used[64]={},cost=0,loads[4]={};
    for(int e=0;e<(int)cells.size();e++){
        auto [u,v]=cells[e]; used[u]|=1<<owner[e]; used[v]|=1<<owner[e]; loads[owner[e]]++;
    }
    for(int v=0;v<nv;v++) cost+=pop[used[v]]-1;
    if(cost>budget || *std::max_element(loads,loads+4)>cap) std::abort();
    witness<<"FEASIBLE volume "<<cost<<"\n";
    for(int e=0;e<(int)cells.size();e++) witness<<cells[e].row+1<<" "<<cells[e].col-nr+1<<" "<<owner[e]+1<<"\n";
    return true;
}
static bool check(Mask a,Mask b,Mask c){
    ++triples_checked;
    State s{};
    for(int v=0;v<nv;v++){
        int f=((a>>v)&1) | (((b>>v)&1)<<1) | (((c>>v)&1)<<2);
        s[v]=initial[f];
        if(!s[v]) return false;
    }
    // XOR-translation of the processor labels preserves each unordered bisection.
    // It is transitive on singleton labels, so this pin is safe.
    for(int v=0;v<nv;v++) if(s[v]==initial[0]){s[v]=1u<<1;break;}
    return search(s);
}
// Test a proposed expensive third signature on demand without generating a
// table at its weight. Every component of noncut vertices forces all its
// incident edges to one side. Cut-cut edges are individual free items.
// Requiring every designated cut vertex to actually split only removes
// assignments whose crossing set differs from this mask. The crossing set
// of a real solution always passes, so component packing is a safe filter.
static Mask adjacency[64],active;
static int degrees[64],profile_cutoff;
static std::array<Mask,1<<19> cache_key;
static std::array<unsigned char,1<<19> cache_val;
static bool fits(Mask cut){
    if(std::popcount(cut)<=profile_cutoff) return present.contains(cut);
    Mask x=cut;
    unsigned h=((x^(x>>33))*UINT64_C(0xff51afd7ed558ccd))>>(64-19);
    if(cache_val[h] && cache_key[h]==cut) return cache_val[h]==2;
    Mask remaining=active&~cut;
    std::bitset<513> sizes(1);
    int forced=0,hi=2*cap;
    bool ok=true;
    while(remaining && ok){
        Mask comp=remaining&-remaining,front=comp;
        int edges=0;
        while(front){
            Mask newbits=0;
            while(front){
                auto bit=front&-front;front^=bit;int v=std::countr_zero(bit);
                newbits|=adjacency[v];
                // Every edge with two uncut endpoints is counted on its row.
                edges+=v<nr?degrees[v]:std::popcount(adjacency[v]&cut);
            }
            front=newbits & remaining & ~comp;
            comp|=front;
        }
        remaining &= ~comp;
        // If all neighbours of a purported cut vertex lie in one uncut
        // component, no edge at that vertex can take the other side.
        Mask outside=cut;
        while(outside){
            Mask bit=outside&-outside;outside^=bit;
            if(!(adjacency[std::countr_zero(bit)]&~comp)){ok=false;break;}
        }
        if(edges>hi){ok=false;break;}
        forced+=edges;sizes|=sizes<<edges;
    }
    if(ok){
        int loose=(int)cells.size()-forced,lo=(int)cells.size()-hi;
        ok=false;
        for(int n=std::max(0,lo-loose);n<=std::min<int>(hi,cells.size());n++)if(sizes.test(n)){ok=true;break;}
    }
    cache_key[h]=cut;cache_val[h]=ok?2:1;return ok;
}
static bool extras(Mask left,Mask c,int needed,Mask a,Mask b){
    if(needed==0) return (std::popcount(c)>std::popcount(b)||c>=b) && fits(c) && check(a,b,c);
    while(std::popcount(left)>=needed){
        Mask bit=left&-left; left^=bit;
        if(extras(left,c|bit,needed-1,a,b)) return true;
    }
    return false;
}
#include "../paired/symmetry.h"
static std::unordered_set<Mask> focus;
#include "xor_join.h"
int main(int argc,char**argv){
    if(argc!=11)return 3;
    std::ifstream pending(argv[10]); Mask key;
    if(!pending)return 3;
    while(pending>>std::hex>>key)focus.insert(key);
    if(!pending.eof())return 3;
    size_t shard=std::stoull(argv[8]), count=std::stoull(argv[9]);
    if(!count||shard>=count)return 3;
    int split_weight=std::stoi(argv[7]);
    std::ifstream coo(argv[1]), input(argv[2]); int d=std::stoi(argv[3]),K=std::stoi(argv[4]); budget=std::stoi(argv[5]);
    witness.open(argv[6]); if(!coo || !input || !witness || K<(2*budget)/3) return 3;
    int i,j,nc=0;
    while(coo>>i>>j){ if(i<1||j<1) return 3; nr=std::max(nr,i);nc=std::max(nc,j);cells.push_back({i-1,j-1}); }
    if(!coo.eof()||nr+nc>64||cells.empty()) return 3;
    nv=nr+nc; for(auto &e:cells) e.col+=nr;
    if(cells.size()>512) return 3;
    active=nv==64?~Mask(0):((Mask(1)<<nv)-1);
    profile_cutoff=K;
    for(auto [u,v]:cells){adjacency[u]|=Mask(1)<<v; adjacency[v]|=Mask(1)<<u; degrees[u]++;degrees[v]++;}
    cap=103*((cells.size()+3)/4)/100;
    tables();
    Mask m;
    while(input>>std::hex>>m){ if(std::popcount(m)<d||std::popcount(m)>K||(nv<64 && (m>>nv))) return 3; present.insert(m); }
    if(!input.eof()) return 3;
    profiles.assign(present.begin(),present.end());
    std::sort(profiles.begin(),profiles.end(),[](Mask a,Mask b){
        auto x=std::popcount(a),y=std::popcount(b);return x==y?a<b:x<y;
    });
    find_symmetries();
    bool found=false;
    for(size_t i=0;i<profiles.size()&&!found;i++){
        Mask a=profiles[i]; int x=std::popcount(a); if(3*x>2*budget) break;
        if(x<split_weight) continue;
        if(x==K && 3*K==2*budget){ exact_xor::Join index;found=index.run(K,shard,count);std::cerr<<"xor_leaf_pairs "<<index.leaf_pairs<<"\n";break; }
        if(i%count!=shard || !canonical(a) || !focus.contains(a))continue;
        for(size_t j=i;j<profiles.size()&&!found;j++){
            Mask b=profiles[j];int y=std::popcount(b);
            if(x+2*y>2*budget) break;
            if((2*budget-x)/2>K) return 3;
            ++pairs_checked;
            Mask base=a^b,common=a&b;
            int z=std::popcount(base),emax=std::min(std::popcount(common),(2*budget-x-y-z)/2);
            if(2*budget<x+y+z) continue;
            for(int k=std::max(0,y-z);k<=emax && !found;k++) found=extras(common,base,k,a,b);
        }
    }
    std::cout<<(found?"FEASIBLE":"COVERED_RANGE")<<" budget "<<budget<<" profiles "<<profiles.size()
             <<" shard "<<shard<<"/"<<count<<" symmetries "<<symmetry_maps.size()<<" pairs "<<pairs_checked<<" triples "<<triples_checked<<" CSP_nodes "<<nodes<<"\n";
    witness.flush(); return witness.good()?0:5;
}
