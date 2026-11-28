// With locked left/right columns, unassigned column edges may be assigned
// independently within each row. This relaxation is exact at a ternary leaf.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <vector>
namespace bins {
using Bits=uint64_t;
static int nr,nv,capacity,edge_row[512],edge_col[512];
constexpr int bad=10000;
struct Line { Bits cols=0; int degree=0; };
struct Move { int room,line; };
struct Half {
    const int *edges; int n,*output,best;
    bool transpose=false;
    Line lines[64]{};
    int order[64]{},order_count=0,degrees[64]{};
    int row(int e)const{return transpose?edge_col[e]-nr:edge_row[e];}
    int col(int e)const{return transpose?edge_row[e]:edge_col[e]-nr;}
    int line_count()const{return transpose?nv-nr:nr;}
    void prepare(){
        int a[64]={},b[64]={};
        for(int i=0;i<n;i++){int e=edges[i];a[edge_row[e]]++;b[edge_col[e]-nr]++;}
        int left=0,right=0;
        for(int i=0;i<64;i++){left+=a[i]>=2;right+=b[i]>=2;}
        transpose=left<right;
        for(int i=0;i<n;i++){int e=edges[i],r=row(e),c=col(e);lines[r].cols|=Bits(1)<<c;lines[r].degree++;degrees[c]++;}
        for(int i=0;i<64;i++)if(degrees[i]>=2)order[order_count++]=i;
        std::stable_sort(order,order+order_count,[&](int u,int v){return degrees[u]>degrees[v];});
    }
    // Return the exact minimum number of mixed rows given only the two
    // sets of locked columns. Any liberties in unfinished columns make
    // this a lower bound on every completion of a partial column state.
    int rows(Bits left,Bits right,int *target) const {
        int lo=0,hi=0,neutral=0,cuts=0;
        Move decrease[64],increase[64];int down=0,up=0;
        Bits sums=1;
        for(int i=0;i<line_count();i++){
            auto &p=lines[i];int d=p.degree;
            if(!d)continue;
            int l=std::popcount(p.cols&left),r=std::popcount(p.cols&right);
            if(l&&r){cuts++;lo+=l;hi+=d-r;}
            else if(l){lo+=d;hi+=d;if(d>l)decrease[down++]={d-l,i};}
            else if(r){if(d>r)increase[up++]={d-r,i};}
            else{neutral+=d;sums|=sums<<d;}
        }
        int need=n-capacity;
        if(lo>capacity || hi+neutral<need){
            bool reduce=lo>capacity;int delta=reduce?lo-capacity:need-hi-neutral;
            Move *moves=reduce?decrease:increase;int size=reduce?down:up;
            std::sort(moves,moves+size,[](auto a,auto b){return a.room>b.room;});
            for(int j=0;j<size&&delta>0;j++){delta-=moves[j].room;cuts++;}
            if(delta>0)return bad;
        }else{
            // With all neutral rows kept whole, any subset sum t contributes
            // [lo+t,hi+t]. One split neutral row fills any remaining gap.
            int a=std::max(0,need-hi),b=std::min(neutral,capacity-lo);
            Bits window=(b==63?~Bits(0):((Bits(1)<<(b+1))-1))&(~Bits(0)<<a);
            if(!(sums&window))cuts++;
        }
        if(target)reconstruct(left,right,need,cuts,target);
        return cuts;
    }
    void reconstruct(Bits left,Bits right,int need,int cuts,int *target) const{
        // Backtracking is requested only for a successful terminal witness.
        // Min-cost row/load DP is deliberately independent of the formula.
        int dp[65][64],take[65][64];
        for(auto& line:dp)std::fill(line,line+64,bad);
        dp[0][0]=0;
        for(int i=0;i<line_count();i++){
            const auto& p=lines[i];int l=std::popcount(p.cols&left),h=p.degree-std::popcount(p.cols&right);
            for(int w=0;w<=capacity;w++)if(dp[i][w]!=bad)
                for(int x=l;x<=h&&w+x<=capacity;x++){
                    int cost=dp[i][w]+(x>0&&x<p.degree);
                    if(cost<dp[i+1][w+x]){dp[i+1][w+x]=cost;take[i+1][w+x]=x;}
                }
        }
        int w=need;while(w<=capacity&&dp[line_count()][w]!=cuts)w++;
        if(w>capacity)std::abort();
        for(int i=line_count();i--;){target[i]=take[i+1][w];w-=target[i];}
    }
    void visit(int pos,Bits left,Bits right,int mixed,int fixed_l,int fixed_r){
        if(fixed_l>capacity||fixed_r>capacity||mixed>=best)return;
        int cost=mixed+rows(left,right,nullptr);
        if(cost>=best)return;
        if(pos==order_count){
            best=cost;
            if(!output)return;
            int need[64]={};rows(left,right,need);
            for(int i=0;i<n;i++){
                int e=edges[i];Bits bit=Bits(1)<<col(e);
                if(bit&left){output[e]=0;--need[row(e)];}
                else if(bit&right)output[e]=1;
                else output[e]=-1;
            }
            for(int i=0;i<n;i++){int e=edges[i];if(output[e]<0){
                if(need[row(e)]>0){output[e]=0;--need[row(e)];}else output[e]=1;}}
            return;
        }
        int c=order[pos];Bits b=Bits(1)<<c;
        visit(pos+1,left|b,right,mixed,fixed_l+degrees[c],fixed_r);
        if(left||right)visit(pos+1,left,right|b,mixed,fixed_l,fixed_r+degrees[c]);
        visit(pos+1,left,right,mixed+1,fixed_l,fixed_r);
    }
};
}
extern "C" void init_halves(int rows,int vertices,int n,const int*u,const int*v,int cap){
    if(vertices>64||cap<1||cap>63||n>512)std::abort();
    bins::nr=rows;bins::nv=vertices;bins::capacity=cap;
    std::copy(u,u+n,bins::edge_row);std::copy(v,v+n,bins::edge_col);
}
extern "C" int half_decide(int* edges,int n,int cutoff,int* owner){
    if(n>2*bins::capacity||cutoff<0)return cutoff+1;
    if(n<=bins::capacity){if(owner)for(int i=0;i<n;i++)owner[edges[i]]=0;return 0;}
    bins::Half s{edges,n,owner,cutoff+1};s.prepare();s.visit(0,0,0,0,0,0);return s.best;
}
