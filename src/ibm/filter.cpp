// Check the first cut by assigning entries to two halves. Write any unresolved
// mask to the pending file for the residual search.
#include <algorithm>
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
struct Cell { int row, col; };
static std::vector<Cell> cells;
static std::vector<Mask> profiles;
static std::unordered_set<Mask> present;
static int nr,nv,cap,budget;
static std::vector<int> owner;
static std::ofstream witness;
static uint64_t pairs_checked;
struct Component { Mask vertices; int load; };
static Mask neighbours[64],all;
static int degree[64],high;
static uint64_t orientations;
extern "C" void init_halves(int,int,int,const int*,const int*,int);
extern "C" int half_decide(int*,int,int,int*);
#include "free_filter.h"
static bool defer_current;
static std::ofstream residual;
static size_t pending_count;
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
    // If both halves exceed complementary thresholds, their sum exceeds room.
    int t0=room/2, t1=room-1-t0;
    int b0=half_decide(forced[first],n[first],t0,nullptr),b1;
    if(b0<=t0){
        b1=half_decide(forced[other],n[other],room-b0,nullptr);
    }else{
        b1=half_decide(forced[other],n[other],t1,nullptr);
        if(b1>t1){++preliminary;return -1;}
        b0=half_decide(forced[first],n[first],room-b1,nullptr);
    }
    if(b0+b1>room){++preliminary;return -1;}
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
        for(int v=0;v<nv;v++)vol+=std::popcount(static_cast<unsigned>(uses[v]))-1;
        if(vol>budget || *std::max_element(loads,loads+4)>cap) std::abort();
        witness<<"FEASIBLE volume "<<vol<<"\n";
        for(int e=0;e<(int)cells.size();e++)witness<<cells[e].row+1<<" "<<cells[e].col-nr+1<<" "<<owner[e]+1<<"\n";
        return 1;
    }
    free_completed++;return -1;
}
static bool orient(Mask cut,const std::vector<Component>& comps,size_t i,Mask lhs,int l,int r){
    if(defer_current || l>high||r>high)return false;
    if(i<comps.size()){
        const auto c=comps[i];
        if(orient(cut,comps,i+1,lhs|c.vertices,l+c.load,r))return true;
        return i>0 && orient(cut,comps,i+1,lhs,l,r+c.load);
    }
    orientations++;
    int outcome=reject_or_finish(cut,lhs);
    if(outcome!=0)return outcome>0;
    // This orientation still needs the original exact pair search.
    defer_current=true;return false;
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
    return orient(cut,comps,0,0,0,0);
}
#include "../paired/symmetry.h"
int main(int argc,char**argv){
    if(argc!=11)return 3;
    residual.open(argv[10]); if(!residual)return 3;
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
    if(cells.size()>512)return 3;
    int u[512],v[512];for(size_t e=0;e<cells.size();e++){u[e]=cells[e].row;v[e]=cells[e].col;}
    init_halves(nr,nv,cells.size(),u,v,cap);
    high=2*cap; all=nv==64?~Mask(0):((Mask(1)<<nv)-1);
    for(auto [u,v]:cells){neighbours[u]|=Mask(1)<<v;neighbours[v]|=Mask(1)<<u; degree[u]++;degree[v]++;}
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
        defer_current=false;++pairs_checked;found=seed(a);
        if(!found && defer_current){residual<<std::hex<<a<<'\n';++pending_count;}
        if((i&16383)==16383) std::cerr<<"processed "<<i+1<<" orientations "<<orientations<<" nodes 0"<<'\n';
    }
    residual.close();if(!residual)return 5;
    std::cerr<<"PENDING "<<pending_count<<"\n";
    std::cout<<(found?"FEASIBLE":"FILTERED_RANGE")<<" budget "<<budget<<" profiles "<<profiles.size()
             <<" shard "<<shard<<"/"<<count<<" symmetries "<<symmetry_maps.size()<<" pairs "<<pairs_checked<<" orientations "<<orientations<<" half_exclusions "<<preliminary<<" free_complete "<<free_completed<<" CSP_nodes 0"<<"\n";
    witness.flush(); return witness.good()?0:5;
}
