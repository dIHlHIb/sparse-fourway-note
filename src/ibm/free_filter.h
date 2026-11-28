// Assign every remaining edge between two cut lines to one coarse half.
// Removing entries from a feasible assignment never increases its bisection cost.
namespace bounded_branch {
struct Search {
    int (*forced)[512], *count, *edges, size, room;
    unsigned calls=0;
    static constexpr unsigned call_limit=48;
    // -1 proves exclusion, 0 sends the cut mask to the residual search.
    int solve(int slot, int bound0, int bound1){
        if(count[0]>2*cap || count[1]>2*cap || bound0+bound1>room)return -1;
        if(++calls>call_limit)return 0;
        if(slot==size){
            int labels[2][512];
            int a=half_decide(forced[0],count[0],room-bound1,labels[0]);
            if(a+bound1>room)return -1;
            int b=half_decide(forced[1],count[1],room-a,labels[1]);
            if(a+b>room)return -1;
            owner.resize(cells.size());
            for(int k=0;k<2;k++)for(int i=0;i<count[k];i++)owner[forced[k][i]]=2*k+labels[k][forced[k][i]];
            int colors[64]={},loads[4]={},volume=0;
            for(size_t i=0;i<cells.size();i++){
                int p=owner[i];if(p<0||p>3)std::abort();
                colors[cells[i].row]|=1<<p;colors[cells[i].col]|=1<<p;++loads[p];
            }
            for(int i=0;i<nv;i++)volume+=std::popcount(static_cast<unsigned>(colors[i]))-1;
            if(volume>budget||*std::max_element(loads,loads+4)>cap)std::abort();
            witness<<"FEASIBLE volume "<<volume<<'\n';
            for(size_t i=0;i<cells.size();i++)witness<<cells[i].row+1<<' '<<cells[i].col-nr+1<<' '<<owner[i]+1<<'\n';
            return 1;
        }
        int preferred=count[0]>count[1]?1:0;
        for(int turn=0;turn<2;turn++){
            int k=preferred^turn;
            if(count[k]>=2*cap)continue;
            forced[k][count[k]++]=edges[slot];
            int bound[2]={bound0,bound1};
            bound[k]=half_decide(forced[k],count[k],room-bound[1-k],nullptr);
            int result=solve(slot+1,bound[0],bound[1]);
            --count[k];
            if(result>=0)return result;
        }
        return -1;
    }
};
}
