// Cross-check all labeled internal configurations without any symmetry reduction.
// Breadth-first numbering, with the first vertex on the last internal level marked.
// Compile with g++ -O3 -std=c++20 -march=native cross.cpp -o cross
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;

void audit(int d,int m,int depth,int p,int q){
    int branches=d-1, nodes=0, tier=1, target=0;
    for(int j=0;j<depth;++j){
        target=nodes;
        nodes+=tier;
        tier*=branches;
    }
    const int n=nodes*m;
    assert(n<=18 && d<=9 && m<=4 && p<q && q<=100000);
    const int end=1<<n;
    vector<unsigned> nbr(n);
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        int a=i/m,b=j/m;
        if(a==b || (i%m==j%m && (a-1)/branches==b)){
            nbr[i]|=1u<<j;
            nbr[j]|=1u<<i;
        }
    }
    constexpr uint64_t scale=100000000000ULL;
    const unsigned marked=((1u<<m)-1)<<(m*target);
    vector<uint64_t> x(end),y(end);
    // The total scaled rate per row is at most (18*12+4)*100000.
    // The numerator is at most that rate times scale, below 2^62.
    for(int step=1;step<=2000;step++){
        for(unsigned s=1;s<(unsigned)end;s++){
            uint64_t tot=p*popcount(s&marked);
            uint64_t num=tot*scale;
            for(int i=0;i<n;++i){
                unsigned b=1u<<i;
                int w=(s&b)?q:p*popcount(nbr[i]&s);
                tot+=w;
                num+=w*x[s^b];
            }
            y[s]=num/tot;
            assert(y[s]>=x[s] && y[s]<=scale);
        }
        x.swap(y);
        if(tier*x[1]>scale){
            cout<<"T"<<d<<" K"<<m<<" depth "<<depth<<" "<<end
                <<" states, "<<step<<" updates, mean at least "
                <<tier*x[1]<<"/"<<scale<<endl;
            return;
        }
    }
    assert(false);
}
int main(){
    audit(3,2,3,46249,100000);
    audit(3,3,2,9963,25000);
    audit(3,4,2,32023,100000);
    audit(4,2,2,8031,25000);
    audit(4,3,2,2607,10000);
    audit(5,2,2,23749,100000);
    audit(6,2,2,18981,100000);
    audit(9,2,2,1197,10000);
}
