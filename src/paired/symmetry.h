// Canonical first cut under the automorphisms verified on this exact input.
// Processor reorderings have already ordered the three cuts by (weight,mask).
// Among true solutions pick the lexicographically least sorted tuple of cuts
// in its graph orbit. Its first mask is canonical. No symmetry is assumed from
// a matrix name or from a relaxed profile table being closed under relabelling.
static std::vector<std::vector<int>> symmetry_maps;
static void find_symmetries(){
    Mask rows[64]={};
    for(auto [u,v]:cells)rows[u]|=Mask(1)<<v;
    for(int rev=0;rev<2;rev++)for(int swap=0;swap<2;swap++){
        if((!rev&&!swap)||(swap && 2*nr!=nv))continue;
        std::vector<int> map(nv);
        for(int v=0;v<nv;v++){
            bool col=v>=nr;int j=col?v-nr:v, size=col?nv-nr:nr;
            if(rev)j=size-1-j;
            map[v]=(col!=bool(swap)?nr:0)+j;
        }
        bool valid=true;
        for(auto [u,v]:cells){
            int a=map[u],b=map[v];if(a>b)std::swap(a,b);
            if(!(rows[a]&(Mask(1)<<b))){valid=false;break;}
        }
        if(valid)symmetry_maps.push_back(map);
    }
}
static bool canonical(Mask a){
    for(const auto& map:symmetry_maps){
        Mask other=0;
        for(Mask m=a;m;m&=m-1)other|=Mask(1)<<map[std::countr_zero(m)];
        if(other<a)return false;
    }
    return true;
}
