// Reversible byte rearrangement for the integer witness. No geometry or rates are inferred.
// Build with g++ -std=c++20 -O2 shuffle.cpp. Use "pack" or "unpack" and stdin/stdout.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using u32=std::uint32_t;
using u64=std::uint64_t;
static_assert(std::endian::native==std::endian::little);
static bool pack;

[[noreturn]] void bad(){std::cerr<<"Unexpected witness format\n"; std::exit(1);}
void read_bytes(void* p, size_t n){
    if(!std::cin.read(static_cast<char*>(p),n))bad();
}
void write_bytes(const void* p, size_t n){
    if(!std::cout.write(static_cast<const char*>(p),n))bad();
}

template<size_t n> std::array<u32,n> copy_header(){
    std::array<u32,n> a;
    read_bytes(a.data(),4*n);
    write_bytes(a.data(),4*n);
    return a;
}

// Group equal byte positions. Arithmetic on unsigned values is modulo 2^32 or 2^64.
template<class T,size_t columns, class Transform>
void blocks(size_t n, Transform change){
    using row=std::array<T,columns>;
    static_assert(sizeof(row)==sizeof(T)*columns);
    constexpr size_t batch=1u<<18;
    std::vector<row> records(batch);
    std::vector<unsigned char> bytes(batch*sizeof(row));
    while(n>0){
        const size_t m=std::min(n,batch);
        if(pack){
            read_bytes(records.data(),m*sizeof(row));
            for(size_t i=0;i<m;i++)change(records[i]);
        }else read_bytes(bytes.data(),m*sizeof(row));
        for(size_t j=0;j<columns;j++){
            for(size_t k=0;k<sizeof(T);k++){
                const size_t off=(j*sizeof(T)+k)*m;
                for(size_t i=0;i<m;i++){
                    if(pack)bytes[off+i]=static_cast<unsigned char>(records[i][j]>>(8*k));
                    else {
                        if(k==0)records[i][j]=0;
                        records[i][j]|=T(bytes[off+i])<<(8*k);
                    }
                }
            }
        }
        if(pack)write_bytes(bytes.data(),m*sizeof(row));
        else {
            for(size_t i=0;i<m;i++)change(records[i]);
            write_bytes(records.data(),m*sizeof(row));
        }
        n-=m;
    }
}
template<size_t cols>
void decisions(u32 n,unsigned start,unsigned stop){
    u32 next=0;
    blocks<u32,cols>(n,[&](auto& r){
        u32 pos=pack?r[0]:next+r[0];
        if(pos<next || pos>=std::numeric_limits<int>::max())bad();
        r[0]=pack?pos-next:pos;
        next=pos+1;
        for(unsigned j=start;j<stop;j++){
            u32& x=r[j];
            if(pack){
                if(!x || x>=(1u<<17))bad();
                x=std::has_single_bit(x)?u32(std::countr_zero(x)):x+17;
            }else {
                if(x>=(1u<<17)+17)bad();
                x=x<17?(1u<<x):x-17;
            }
        }
    });
}
int main(int argc,char**argv){
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    if(argc!=2)bad();
    pack=std::string(argv[1])=="pack";
    if(!pack && std::string(argv[1])!="unpack")bad();
    auto a=copy_header<8>();
    if(!a[0] || a[0]>16 || a[3]>40000000)bad();
    blocks<u64,1>(a[3],[](auto& r){
        u64& x=r[0];
        x=pack?((x<<1)^(0-(x>>63))):((x>>1)^(0-(x&1)));
    });
    for(u32 k=1;k<=a[0];k++){
        auto n=copy_header<3>();
        decisions<4>(n[0],2,3);
        decisions<4>(n[1],1,4);
        decisions<2>(n[2],0,0);
    }
    if(std::cin.peek()!=std::char_traits<char>::eof() || !std::cin.eof())bad();
    if(!std::cout.flush())bad();
}
