// List exact shard membership relative to the frozen (overapproximating) table.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>
using Mask=uint64_t;
struct Counts { int raw=0, canonical=0; };
int main(int argc,char **argv){
    if(argc!=5 && argc!=7)return 2;
    int split=std::stoi(argv[3]),budget=std::stoi(argv[4]);
    std::ifstream coordinates(argv[1]), table(argv[2]);
    if(!coordinates||!table)return 3;
    std::set<std::pair<int,int>> points;
    int i,j,rows=0,cols=0;
    while(coordinates>>i>>j){
        points.emplace(i-1,j-1);rows=std::max(rows,i);cols=std::max(cols,j);
    }
    if(!coordinates.eof()||rows+cols>64||points.empty())return 4;
    std::vector<std::array<std::array<Mask,256>,8>> sym;
    for(int reverse=0;reverse<2;reverse++)for(int transpose=0;transpose<2;transpose++){
        if((!reverse&&!transpose)||(transpose&&rows!=cols))continue;
        bool valid=true;
        for(auto [r,c]:points){
            if(reverse){r=rows-1-r;c=cols-1-c;}
            if(transpose)std::swap(r,c);
            if(!points.count({r,c})){valid=false;break;}
        }
        if(!valid)continue;
        std::array<std::array<Mask,256>,8> perm{};
        for(int x=0;x<rows+cols;x++){
            bool column=x>=rows;int y=x-(column?rows:0);
            if(reverse)y=(column?cols:rows)-1-y;
            if(column!=bool(transpose))y+=rows;
            for(int b=0;b<256;b++)if(b&(1<<(x%8)))perm[x/8][b]|=Mask(1)<<y;
        }
        sym.push_back(perm);
    }
    std::array<std::vector<Mask>,65> by;
    Mask v;while(table>>std::hex>>v)by[std::popcount(v)].push_back(v);
    if(!table.eof())return 5;
    Counts stats[2][96][65]{};
    size_t pos=0;
    if(argc==5)std::cout<<"lane\tshard\tmodulus\tweight\traw\tcanonical\n";
    else std::cout<<"global_index\tweight\tmask_hex\n";
    for(int w=0;3*w<=2*budget;w++){
        auto &a=by[w];std::sort(a.begin(),a.end());a.erase(std::unique(a.begin(),a.end()),a.end());
        int lane=w<split?0:1,mod=lane?96:24;std::string name=lane?"high":"low";
        for(Mask x:a){
            size_t ix=pos++;int shard=int(ix%mod);
            auto &bucket=stats[lane][shard][w];bucket.raw++;
            bool good=true;
            for(const auto &perm:sym){
                Mask image=0;
                for(size_t byte=0;byte<8;byte++)image|=perm[byte][(x>>(8*byte))&255];
                if(image<x){good=false;break;}
            }
            if(!good)continue;
            bucket.canonical++;
            if(argc==7&&name==argv[5]&&shard==std::stoi(argv[6]))
                std::cout<<ix<<'\t'<<w<<'\t'<<std::hex<<x<<std::dec<<'\n';
        }
    }
    if(argc==5)for(int k=0;k<2;k++)for(int s=0;s<(k?96:24);s++)for(int w=0;3*w<=2*budget;w++){
        const auto &z=stats[k][s][w];if(z.raw)std::cout<<(k?"high":"low")<<'\t'<<s<<'\t'<<(k?96:24)<<'\t'<<w<<'\t'<<z.raw<<'\t'<<z.canonical<<'\n';
    }
    std::cerr<<"profiles "<<pos<<" symmetries "<<sym.size()<<'\n';
}
