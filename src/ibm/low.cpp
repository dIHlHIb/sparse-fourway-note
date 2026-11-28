// Complete four-way feasibility below a budget, given a complete superset of
// paired-bisection cut masks through K and a valid paired-bisection lower bound d.
#include <algorithm>
#include <array>
#include <bit>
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
static int third_min;
static uint64_t pairs_checked, nodes;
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
static Domain ycut,zcut;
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
        int lb=0, possible_third=0, free_third=0, possible_second=0, free_second=0;
        for(int v=0;v<nv;v++){
            lb+=minfee[s[v]];
            if(s[v]&zcut){
                possible_second++;
                if(minfee[s[v]&zcut]==minfee[s[v]]) free_second++;
            }
            if(s[v]&ycut){
                possible_third++;
                Domain available=s[v]&ycut;
                if(minfee[available]==minfee[s[v]]) free_third++;
            }
        }
        if(possible_second<third_min || lb+std::max(0,third_min-free_second)>budget) return false;
        if(possible_third<third_min || lb+std::max(0,third_min-free_third)>budget) return false;
        for(int v=0;v<nv;v++){
            Domain keep=s[v];
            if(possible_third==third_min && (keep&ycut))keep&=ycut;
            if(possible_second==third_min && (keep&zcut))keep&=zcut;
            for(Domain options=keep;options;options&=options-1){
                int p=std::countr_zero(options);
                if(lb-minfee[s[v]]+pop[p]-1>budget)keep&=~(1u<<p);
            }
            if(!keep)return false;
            if(keep!=s[v]){s[v]=keep;change=true;}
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
struct Component { Mask vertices; int load; };
static Mask neighbours[64],all;
static int degree[64],high;
static uint64_t orientations;
static Domain side[3];
extern "C" void init_halves(int,int,int,const int*,const int*,int);
extern "C" int half_decide(int*,int,int,int*);
#include "free_low.h"
static uint64_t preliminary, free_completed;
static int reject_or_finish(Mask cut,Mask lhs){
    // A forced half is a subset of its final half. Removing edges can only
    // remove split nets and relax the bin capacities, so its exact optimum
    // is a valid lower bound even before the free edges are distributed.
    int forced[2][512],n[2]={},free_edges[512],nf=0;
    for(int e=0;e<(int)cells.size();e++){
        auto [u,v]=cells[e];Mask ends=(Mask(1)<<u)|(Mask(1)<<v);
        if(!(ends&~cut)) free_edges[nf++]=e;
        else{int k=(ends&lhs)?0:1; forced[k][n[k]++]=e;}
    }
    int room=budget-std::popcount(cut);
    // Bounded sequential decisions avoid optimizing a side beyond what the
    // combined budget can possibly allow.
    int first=n[0]>=n[1]?0:1,other=1-first;
    int b0=half_decide(forced[first],n[first],room,nullptr);
    if(b0>room){preliminary++;return -1;}
    int b1=half_decide(forced[other],n[other],room-b0,nullptr);
    if(b1+b0>room){preliminary++;return -1;}
    if(nf>8){
        bounded_branch::Search trial{forced,n,free_edges,nf,room};
        int bounds[2];bounds[first]=b0;bounds[other]=b1;
        int result=trial.solve(0,bounds[0],bounds[1]);
        if(result<0)++free_completed;
        return result;
    }
    for(unsigned m=0;m<(1u<<nf);m++){
        int add=std::popcount(m);
        if(n[0]+add>2*cap || n[1]+nf-add>2*cap)continue;
        int count[]={n[0],n[1]};
        for(int j=0;j<nf;j++){int k=(m>>j&1)?0:1;forced[k][count[k]++]=free_edges[j];}
        int own[2][512];
        int l=half_decide(forced[first],count[first],room-b1,own[first]);
        if(l+b1>room)continue;
        int r=half_decide(forced[other],count[other],room-l,own[other]);
        if(l+r>room)continue;
        int uses[64]={},vol=0,loads[4]={};
        owner.resize(cells.size());
        for(int k=0;k<2;k++)for(int j=0;j<count[k];j++){
            int e=forced[k][j],part=2*k+own[k][e];owner[e]=part;loads[part]++;
            uses[cells[e].row]|=1<<part;uses[cells[e].col]|=1<<part;
        }
        for(int v=0;v<nv;v++)vol+=pop[uses[v]]-1;
        if(vol>budget || *std::max_element(loads,loads+4)>cap) std::abort();
        witness<<"FEASIBLE volume "<<vol<<"\n";
        for(int e=0;e<(int)cells.size();e++)witness<<cells[e].row+1<<" "<<cells[e].col-nr+1<<" "<<owner[e]+1<<"\n";
        return 1;
    }
    free_completed++;return -1;
}
static bool orient(Mask cut,const std::vector<Component>& comps,size_t i,Mask lhs,int l,int r){
    if(l>high||r>high)return false;
    if(i<comps.size()){
        const auto c=comps[i];
        if(orient(cut,comps,i+1,lhs|c.vertices,l+c.load,r))return true;
        return i>0 && orient(cut,comps,i+1,lhs,l,r+c.load);
    }
    orientations++;
    int outcome=reject_or_finish(cut,lhs);
    if(outcome!=0)return outcome>0;
    State s{}; bool pinned[2]={};
    for(int v=0;v<nv;v++){
        if((cut>>v)&1) s[v]=side[2];
        else{
            int k=(lhs>>v)&1?0:1;
            s[v]=side[k];
            if(!pinned[k]){s[v]&=~(1u<<(k?8:2));pinned[k]=true;}
        }
    }
    return search(s);
}
static bool seed(Mask cut){
    std::vector<Component> comps;
    Mask remaining=all&~cut;
    while(remaining){
        Mask comp=remaining&-remaining,front=comp;
        int load=0;
        while(front){
            Mask adjacent=0;
            while(front){
                auto bit=front&-front;front^=bit;int v=std::countr_zero(bit);
                adjacent|=neighbours[v];
                load+=v<nr?degree[v]:std::popcount(neighbours[v]&cut);
            }
            front=adjacent&remaining&~comp;comp|=front;
        }
        if(load>high)return false;
        Mask boundaries=cut;
        while(boundaries){
            auto bit=boundaries&-boundaries;boundaries^=bit;
            if(!(neighbours[std::countr_zero(bit)]&~comp))return false;
        }
        remaining&=~comp;comps.push_back({comp,load});
    }
    std::sort(comps.begin(),comps.end(),[](auto a,auto b){return a.load>b.load;});
    third_min=std::popcount(cut);
    return orient(cut,comps,0,0,0,0);
}
#include "../paired/symmetry.h"
int main(int argc,char**argv){
    if(argc!=10)return 3;
    size_t shard=std::stoull(argv[8]), count=std::stoull(argv[9]);
    if(!count||shard>=count)return 3;
    int split_weight=std::stoi(argv[7]);
    std::ifstream coo(argv[1]), input(argv[2]); int d=std::stoi(argv[3]),K=std::stoi(argv[4]); budget=std::stoi(argv[5]);
    witness.open(argv[6]); if(!coo || !input || !witness || K<(2*budget)/3) return 3;
    int i,j,nc=0;
    while(coo>>i>>j){ if(i<1||j<1) return 3; nr=std::max(nr,i);nc=std::max(nc,j);cells.push_back({i-1,j-1}); }
    if(!coo.eof()||nr+nc>64||cells.empty()) return 3;
    nv=nr+nc; for(auto &e:cells) e.col+=nr;
    cap=103*((cells.size()+3)/4)/100;
    tables();
    if(cells.size()>512)return 3;
    int u[512],v[512];for(size_t e=0;e<cells.size();e++){u[e]=cells[e].row;v[e]=cells[e].col;}
    init_halves(nr,nv,cells.size(),u,v,cap);
    high=2*cap; all=nv==64?~Mask(0):((Mask(1)<<nv)-1);
    for(auto [u,v]:cells){neighbours[u]|=Mask(1)<<v;neighbours[v]|=Mask(1)<<u; degree[u]++;degree[v]++;}
    for(int p=1;p<16;p++){
        if(flags[p]&4)ycut|=1u<<p;
        if(flags[p]&2)zcut|=1u<<p;
        side[(p&3)?((p&12)?2:0):1]|=1u<<p;
    }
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
        Mask a=profiles[i]; if(3*std::popcount(a)>2*budget) break;
        if(std::popcount(a)>=split_weight) continue;
        if(i%count!=shard || !canonical(a))continue;
        ++pairs_checked; found=seed(a);
        if((i&16383)==16383) std::cerr<<"processed "<<i+1<<" orientations "<<orientations<<" nodes "<<nodes<<'\n';
    }
    std::cout<<(found?"FEASIBLE":"COVERED_RANGE")<<" budget "<<budget<<" profiles "<<profiles.size()
             <<" shard "<<shard<<"/"<<count<<" symmetries "<<symmetry_maps.size()<<" pairs "<<pairs_checked<<" orientations "<<orientations<<" half_exclusions "<<preliminary<<" free_complete "<<free_completed<<" CSP_nodes "<<nodes<<"\n";
    witness.flush(); return witness.good()?0:5;
}
