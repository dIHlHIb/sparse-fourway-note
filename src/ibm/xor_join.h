// In the tight equal-weight case every feasible third signature is A xor B.
// Index frequent coordinates first. Every compatible prefix triple is visited.
namespace exact_xor {
struct Entry { unsigned key; Mask value; };
struct Node { size_t begin,end; std::array<int,16> children{}; bool leaf; };
struct Tree {
    std::vector<Entry> entries;
    std::vector<Node> nodes;
    int build(size_t first,size_t last,int level) {
        int index=static_cast<int>(nodes.size());
        nodes.push_back({first,last,{},last-first<=12 || level==6});
        if(!nodes[index].leaf){
            unsigned shift=20-4*level;
            size_t p=first;
            while(p<last){
                unsigned nibble=(entries[p].key>>shift)&15;
                size_t q=p+1;
                while(q<last && ((entries[q].key>>shift)&15)==nibble)++q;
                int child=build(p,q,level+1);
                nodes[index].children[nibble]=child;
                p=q;
            }
        }
        return index;
    }
    void finish(){
        std::sort(entries.begin(),entries.end(),[](Entry a,Entry b){return a.key<b.key;});
        build(0,entries.size(),0);
    }
};
struct Join {
    Tree first,all;
    std::unordered_set<Mask> selected;
    int weight;
    uint64_t leaf_pairs=0;
    bool accept(Mask a,Mask b,Mask c){
        if(a>b || b>c || std::popcount(a)!=weight || std::popcount(b)!=weight || std::popcount(c)!=weight) return false;
        return check(a,b,c);
    }
    bool walk(int ia,int ib,int ic){
        const Node& a=first.nodes[ia];const Node& b=all.nodes[ib];const Node& c=all.nodes[ic];
        size_t na=a.end-a.begin,nb=b.end-b.begin,nc=c.end-c.begin;
        if(!na||!nb||!nc)return false;
        if(a.leaf || b.leaf || c.leaf || std::min({na*nb,na*nc,nb*nc})<=96){
            if(na<=nc && nb<=nc){
                for(size_t i=a.begin;i<a.end;++i)for(size_t j=b.begin;j<b.end;++j){
                    Mask x=first.entries[i].value,y=all.entries[j].value,z=x^y;
                    ++leaf_pairs;
                    if(x<=y && y<=z && std::popcount(z)==weight && present.contains(z) && accept(x,y,z))return true;
                }
            }else if(na<=nb){
                for(size_t i=a.begin;i<a.end;++i)for(size_t k=c.begin;k<c.end;++k){
                    Mask x=first.entries[i].value,z=all.entries[k].value,y=x^z;
                    ++leaf_pairs;
                    if(x<=y && y<=z && std::popcount(y)==weight && present.contains(y) && accept(x,y,z))return true;
                }
            }else{
                for(size_t j=b.begin;j<b.end;++j)for(size_t k=c.begin;k<c.end;++k){
                    Mask y=all.entries[j].value,z=all.entries[k].value,x=y^z;
                    ++leaf_pairs;
                    if(x<=y && y<=z && selected.contains(x) && accept(x,y,z))return true;
                }
            }
            return false;
        }
        for(int u=0;u<16;++u)if(a.children[u])
            for(int v=0;v<16;++v)if(b.children[v] && c.children[u^v])
                if(walk(a.children[u],b.children[v],c.children[u^v]))return true;
        return false;
    }
    bool run(int k,size_t shard,size_t count){
        weight=k;
        std::array<size_t,64> frequency{};
        for(Mask x:profiles)if(std::popcount(x)==k){
            for(Mask m=x;m;m&=m-1)++frequency[std::countr_zero(m)];
        }
        std::array<int,64> order{};
        for(int i=0;i<64;++i)order[i]=i;
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){return frequency[a]>frequency[b];});
        unsigned lookup[8][256]{};
        for(int s=0;s<24;s++){
            int j=order[s];
            for(int v=0;v<256;v++)if(v&(1<<(j%8)))lookup[j/8][v]|=1u<<(23-s);
        }
        for(size_t i=0;i<profiles.size();i++){
            Mask m=profiles[i];if(std::popcount(m)!=k)continue;
            unsigned key=0;
            for(int j=0;j<8;j++)key|=lookup[j][(m>>(8*j))&255];
            all.entries.push_back({key,m});
            if(i%count==shard && canonical(m) && focus.contains(m)){first.entries.push_back({key,m});selected.insert(m);}
        }
        first.finish();all.finish();
        return walk(0,0,0);
    }
};
} // namespace exact_xor
