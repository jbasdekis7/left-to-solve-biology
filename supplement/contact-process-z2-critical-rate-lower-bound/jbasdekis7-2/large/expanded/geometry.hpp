#pragma once
// Geometry for the independent large-certificate checker.
// No search, packed geometry, floating arithmetic or numerical dependencies.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <numeric>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Assertions are required
#endif
using namespace std;
using code = uint64_t;
using i64 = int64_t;
using wide = __int128;
constexpr int max_k=16, max_d=4*max_k;
int levels, rows, scale, cutoff, span_limit;
int site_price=4, diameter_price=6;
static_assert(endian::native == endian::little && sizeof(int)==4);

template<class T> void read_into(T* a, size_t n) {
    if(n) assert(fread(a, sizeof(T), n, stdin) == n);
}
int read_int() { int x; read_into(&x,1); return x; }
static_assert(sizeof(int64_t)==8);
template<class T> vector<T> batch(int n) {
    assert(n>=0 && n < 50000000);
    vector<T> a(n);
    read_into(a.data(),n);
    return a;
}
string decimal(wide x) {
    if(x<0) return "-" + decimal(-x);
    if(x<10) return string(1,char('0'+x));
    return decimal(x/10)+char('0'+x%10);
}
int bit(int i) { return 1<<i; }
int count(int mask) { return popcount(unsigned(mask)); }
int first(int mask) { assert(mask>0); return countr_zero(unsigned(mask)); }

struct Point {
    int x, y;
    bool operator==(Point r) const { return x==r.x && y==r.y; }
    int distance(Point r) const { return (x-r.x)*(x-r.x)+(y-r.y)*(y-r.y); }
};
const Point dirs[]={{-1,0},{1,0},{0,-1},{0,1}};
struct Shape {
    Point a[max_k+1]{};
    int n;
    int all() const { return bit(n)-1; }
    Shape(code c) : n(0) {
        int w = c>>56;
        c &= (code(1)<<56)-1;
        while(c) {
            int j=countr_zero(c);
            assert(n<max_k+1 && w>0);
            a[n++]={j%w, j/w};
            c &= c-1;
        }
    }
    code canonical(int removed=0) const {
        int keep=all()^removed;
        if(!keep) return 0;
        int l=100, r=-100, u=100, v=-100;
        for(int i=keep;i;i&=i-1) {
            Point p=a[first(i)];
            l=min(l,p.x); r=max(r,p.x); u=min(u,p.y); v=max(v,p.y);
        }
        int w=r-l+1,h=v-u+1;
        assert(w+h<=15 && w*h<=56);
        code least=~code(0);
        // Test just those orientations with the narrower dimension as width.
        for(int swap=0;swap<2;swap++) {
            if((!swap && w>h) || (swap && h>w)) continue;
            code b00=0,b01=0,b10=0,b11=0;
            int width=swap?h:w, height=swap?w:h;
            for(int i=keep;i;i&=i-1) {
                Point p=a[first(i)];
                int x=swap?p.y-u:p.x-l, y=swap?p.x-l:p.y-u;
                b00|=code(1)<<(x+y*width);
                b01|=code(1)<<((width-1-x)+y*width);
                b10|=code(1)<<(x+(height-1-y)*width);
                b11|=code(1)<<((width-1-x)+(height-1-y)*width);
            }
            least=min({least,b00,b01,b10,b11});
        }
        return (code(min(w,h))<<56)|least;
    }
    bool admissible() const {
        int spanx=0, spany=0;
        for(int i=0;i<n;i++) for(int j=0;j<i;j++) {
            spanx=max(spanx,abs(a[i].x-a[j].x));
            spany=max(spany,abs(a[i].y-a[j].y));
            int left=cutoff-site_price*n;
            if(left<0 || diameter_price*diameter_price*a[i].distance(a[j])>left*left) return false;
        }
        return n<=levels && spanx+spany<=span_limit;
    }
    template<class F> int arrows(F emit) {
        int degree=0;
        for(int i=0;i<n;i++) for(auto d:dirs) {
            Point p={a[i].x+d.x,a[i].y+d.y};
            if(find(a,a+n,p)!=a+n) continue;
            a[n++]=p;
            emit(*this);
            n--;
            degree++;
        }
        return degree;
    }
};

vector<code> family;
int offset[max_k+2];
vector<int> slot;
unsigned hash_code(code c) {
    c ^= c>>32; c *= 0xd6e8feb86659fd93ULL; c ^= c>>32;
    return c;
}
int locate(code c, int insert=-1) {
    unsigned mask=slot.size()-1, p=hash_code(c)&mask;
    while(slot[p]!=-1 && family[slot[p]]!=c) p=(p+1)&mask;
    if(insert>=0) {
        assert(slot[p]==-1);
        slot[p]=insert;
    }
    return slot[p];
}
void unique_codes(vector<code>& v) {
    sort(v.begin(),v.end());
    v.erase(unique(v.begin(),v.end()),v.end());
}
void generate() {
    vector<code> sets[max_k+1];
    sets[0]={0}; sets[1]={(code(1)<<56)|1};
    for(int k=1;k<levels;k++) {
        auto& out=sets[k+1];
        for(code c:sets[k]) Shape(c).arrows([&](const Shape& child) {
            if(child.admissible()) out.push_back(child.canonical());
        });
        unique_codes(out); out.shrink_to_fit();
    }
    for(int k=levels;k>=2;k--) {
        auto& out=sets[k-1];
        out.reserve(out.size()+k*sets[k].size());
        for(code c:sets[k]) {
            Shape s(c);
            for(int i=0;i<k;i++) out.push_back(s.canonical(bit(i)));
        }
        unique_codes(out);
        out.shrink_to_fit();
    }
    size_t total=0;
    for(const auto& layer:sets) total+=layer.size();
    assert(total==size_t(rows));
    family.reserve(rows);
    slot.assign(bit_ceil(2*unsigned(rows)),-1);
    for(int k=0;k<=levels;k++) {
        offset[k]=family.size();
        for(code c:sets[k]) {
            int j=family.size();
            family.push_back(c);
            locate(c,j);
        }
        vector<code>().swap(sets[k]);
    }
    offset[levels+1]=family.size();
    assert(family.size()==size_t(rows));
}
