// Enumerate a superset of balanced cut signatures. A column marked as cut
// may end up entirely on one side in the row assignment.
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>
using U=uint64_t;
static U rows[64],cols[64];
static int nr,nc,nz,hi,lo,K,deg[64],cd[64],order[64];
static uint64_t nodes, leaves;
static std::unordered_set<U> masks;
static std::ofstream out;
static int cnt(U x){return std::popcount(x);}
static U lowbit(U x){return x&-x;}

// In remaining pure-free rows all cells must go to one side or the other.
// All split rows allow every left load in an integer interval, independently.
static bool possible(U mono,int least,int most){
    if(least>hi||most<0) return false;
    std::bitset<513> q(1);
    while(mono){auto bit=lowbit(mono);mono^=bit;q|=q<<deg[std::countr_zero(bit)];}
    for(int n=std::max(0,lo-most); n<=hi-least;n++) if(q.test(n))return true;
    return false;
}
struct Leaf {
    U mixedcols;
    int left[64],right[64];
    void pick(U options,U split,int spare){
        int least=0,most=0;
        U mono=0;
        for(int i=0;i<nr;i++){
            U bit=U(1)<<i;
            if(split&bit){
                if(deg[i]<2) return;
                int l=std::max(1,left[i]), h=std::min(deg[i]-1,deg[i]-right[i]);
                if(l>h) return;
                least+=l;most+=h;
            }else if(left[i]){least+=deg[i];most+=deg[i];}
            else if(!right[i]) mono|=bit;
        }
        if(possible(mono,least,most)){
            U mask=split|(mixedcols<<nr);
            if(masks.insert(mask).second){
                if(masks.size()>2100000) {std::cerr<<"INCOMPLETE profile limit\n";std::exit(3);}
                out<<std::hex<<mask<<'\n';if(!out)std::exit(5);
            }
        }
        if(!spare) return;
        while(options){
            U bit=lowbit(options);options^=bit;
            pick(options,split|bit,spare-1);
        }
    }
};
static bool overload(U a,U b,U mixedA,U mixedB,int fixedA,int fixedB,int spare){
    for(int k=0;k<2;k++){
        U lean=k?(mixedB&~mixedA):(mixedA&~mixedB);
        U exclusive=k?b:a;
        int extra[64],n=0,excess=(k?fixedB:fixedA)-hi;
        while(lean){
            U bit=lowbit(lean); lean^=bit;
            int i=std::countr_zero(bit);
            int size=deg[i]-cnt(rows[i]&exclusive);
            if(size){extra[n++]=size;excess+=size;}
        }
        if(excess>0){
            std::sort(extra,extra+n,std::greater<int>());
            for(int j=0;excess>0;j++){
                if(--spare<0) return true;
                excess-=extra[j];
            }
        }
    }
    return false;
}
static void dfs(int level,U a,U b,U mix,U ra,U rb,int fa,int fb,int ccut){
    nodes++;
    if((nodes&0x3ffffff)==0) std::cerr<<"nodes "<<nodes<<" leaves "<<leaves<<" distinct "<<masks.size()<<'\n';
    int spare=K-ccut-cnt(ra&rb);
    if(spare<0||fa>hi||fb>hi)return;
    if(level>=4 && overload(a,b,ra,rb,fa,fb,spare))return;
    if(level==nc){
        leaves++;
        Leaf leaf{};leaf.mixedcols=mix;
        U options=0;
        for(int i=0;i<nr;i++){
            leaf.left[i]=cnt(rows[i]&a); leaf.right[i]=cnt(rows[i]&b);
            if(deg[i]>=2 && leaf.left[i]!=deg[i] && leaf.right[i]!=deg[i]) options|=U(1)<<i;
        }
        leaf.pick(options&~(ra&rb),ra&rb,spare);
        return;
    }
    int j=order[level];U bit=U(1)<<j;
    dfs(level+1,a|bit,b,mix,ra|cols[j],rb,fa+cd[j],fb,ccut);
    if(a||b)dfs(level+1,a,b|bit,mix,ra,rb|cols[j],fa,fb+cd[j],ccut);
    if(spare && cd[j]>=2)dfs(level+1,a,b,mix|bit,ra,rb,fa,fb,ccut+1);
}
int main(int argc,char**argv){
    if(argc!=4)return 3;
    std::ifstream file(argv[1]);out.open(argv[3]);K=std::stoi(argv[2]);
    if(!file||!out)return 3;
    int i,j;
    while(file>>i>>j){
        if(i<=0||j<=0||i>=64||j>=64)return 3;
        nr=std::max(nr,i);nc=std::max(nc,j);
        U col=U(1)<<(j-1);
        if(rows[i-1]&col)return 3;
        rows[i-1]|=col;cols[j-1]|=U(1)<<(i-1);nz++;
    }
    if(!file.eof()||nr+nc>64||nz>512||!nz)return 3;
    for(int i=0;i<nr;i++)if(!(deg[i]=cnt(rows[i])))return 3;
    for(int j=0;j<nc;j++){if(!(cd[j]=cnt(cols[j])))return 3;order[j]=j;}
    std::stable_sort(order,order+nc,[](int a,int b){return cd[a]>cd[b];});
    hi=std::min(nz,2*(103*((nz+3)/4)/100));lo=nz-hi;
    dfs(0,0,0,0,0,0,0,0,0);
    out.close();if(!out)return 5;
    std::cerr<<"COMPLETE nodes="<<nodes<<" leaves="<<leaves<<" profiles="<<masks.size()<<'\n';
}
