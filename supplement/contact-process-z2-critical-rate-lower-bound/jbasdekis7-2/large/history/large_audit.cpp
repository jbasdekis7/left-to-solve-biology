// Independent replay for variable square-lattice families.
// Build and run via the instructions in README.md.
#include "geometry.hpp"
#include "sorted_arrows.hpp"

struct PairChoice { int pos,site,mask,mode; };
struct TripleChoice { int pos,mask[3]; };
struct MonoChoice { int pos,site; };
static_assert(sizeof(PairChoice)==16 && sizeof(TripleChoice)==16 && sizeof(MonoChoice)==8);
int p,q,flags;
i64 deletions=0, arrows=0, exterior=0, relaxed=0, direct_count=0, indirect_count=0, double_indirect=0;
i64 modes[4]={}, groups[4]={}, omitted_zero=0;
wide row_mass=0, exterior_mass=0, charge=0, discountable=0;
wide positive_rows=0, positive_boundary=0, tested=0, tested_sites=0;
vector<i64> h;
vector<wide> net;

struct Table {
    // The index s is the maximum number of indirect arrows from any
    // unavailable site. Only two singleton groups can have s=2.
    struct Row {
        int grouped[2][2];      // s, then recovery and indirect
        int singleton[3][9][3]; // s, t, then recovery, direct and indirect
    };
    static_assert(sizeof(Row)==85*sizeof(int));
    int index[max_d+1][max_d+1][max_d+1]={};
    vector<Row> data;
    // With entry bonuses the boundary slack removes all dependence on
    // the indirect multiplicity. Index by singleton marker, then t.
    struct Entry { int coefficients[9][3]; };
    static_assert(sizeof(Entry)==27*sizeof(int));
    vector<Entry> entries;
    void read(){
        size_t total=0;
        const bool extended=flags&16;
        for(int d=extended?0:4;d<=4*(levels-int(extended));d+=2){
            if(d==2)continue;
            for(int m=0;m<=d;m++)
                for(int v=0;v<=d;v++){
                    int nmin=(v+3)/4;
                    index[d][m][v]=int(total)-nmin;
                    total+=levels-nmin+1;
                }
        }
        if(extended){
            entries.resize(total*((flags&32)?3:2));
            read_into(entries.data(),entries.size());
            for(const Entry& r:entries)
                for(const auto& triple:r.coefficients)
                    for(int w:triple)assert(0<=w && w<=scale);
            return;
        }
        data.resize(total);
        read_into(data.data(),total);
        for(const Row& r:data){
            for(auto& pair:r.grouped)for(int w:pair)assert(0<=w && w<=scale);
            for(auto& by_t:r.singleton)for(auto& triple:by_t)for(int w:triple)assert(0<=w && w<=scale);
        }
    }
    array<int,3> weights(int d,int m,int v,int n,int width,int t,int s)const{
        bool both=width==1;
        assert((d>=4 || (d==0 && (flags&16))) && d%2==0 && d<=4*levels);
        assert(0<=m && m<=d && 0<=v && v<=d && v<=4*n && n<=levels);
        assert(0<=t && t<=8 && 0<=s && s<=(both?2:1));
        int pos=index[d][m][v]+n;
        assert(pos>=0);
        const int* f=nullptr;
        if(flags&16){
            int count_rows=(flags&32)?3:2;
            int row=(flags&32)&&2<=width&&width<=3?2:int(both);
            assert(d<=4*(levels-1) && width>0 && width<=levels);
            f=entries.at(size_t(pos)*count_rows+row).coefficients[t];
        }else{
            assert(size_t(pos)<data.size());
            if(!both){
                assert(t==0);
                const int* g=data[pos].grouped[s];
                return {g[0],0,g[1]};
            }
            f=data[pos].singleton[s][t];
        }
        return {f[0],f[1],f[2]};
    }
} table;

struct Column {
    Shape x;
    int one[max_k+1];
    int eligible=0;
    int site=-1, other=0;
    explicit Column(code key):x(key){
        for(int i=0;i<x.n;i++){
            one[i]=locate(x.canonical(bit(i)));
            if(one[i]>=0) eligible|=bit(i);
        }
        assert(eligible!=0);
    }
    int target(int removed)const{
        int j=locate(x.canonical(removed));
        assert(j>=0);
        return j;
    }
    void default_pair(){
        if(count(eligible)==1){
            site=first(eligible);
            array<pair<int,int>,max_k+1> order;
            for(int i=0;i<x.n;i++)order[i]={x.a[i].distance(x.a[site]),i};
            sort(order.begin(),order.begin()+x.n);
            for(int i=x.n-1;i>=1;i--){
                other|=bit(order[i].second);
                if(locate(x.canonical(other))>=0)return;
            }
            abort();
        }
        int best=0;
        for(int i=0;i<x.n;i++)if(one[i]>=0)
            for(int j=i+1;j<x.n;j++)if(one[j]>=0){
                int separation=x.a[i].distance(x.a[j]);
                if(separation>best){best=separation;site=i;other=bit(j);}
            }
    }
    struct Direct { int extension,base,other; };
    int direct(Direct* out)const{
        bool both=count(other)==1;
        assert(both || ((flags&16) && count(other)==2));
        int used=0;
        for(int side=both?0:1;side<2;side++){
            int part=side?other:bit(site);
            int base=target(part);
            int rest_group=side?bit(site):other;
            // Build W plus the remaining singleton, and spare a slot for
            // z. Enumerate every directed arrow into every target site.
            Shape candidate(0);
            int opposite=0;
            for(int j=0;j<x.n;j++){
                if(part&bit(j))continue;
                if(rest_group&bit(j))opposite=bit(candidate.n);
                candidate.a[candidate.n++]=x.a[j];
            }
            assert(opposite && candidate.n<max_k+1);
            candidate.n++;
            for(int a=part;a;a&=a-1)for(Point v:dirs){
                int hit=first(a);
                Point source={x.a[hit].x+v.x,x.a[hit].y+v.y};
                if(find(x.a,x.a+x.n,source)!=x.a+x.n)continue;
                candidate.a[candidate.n-1]=source;
                if(!candidate.admissible())continue;
                int full=locate(candidate.canonical());
                if(full<0)continue;
                int rest=locate(candidate.canonical(opposite));
                assert(rest>=0 && used<8);
                out[used++]={full,base,rest};
            }
        }
        return used;
    }
    void recover(i64 z,int mode,int common){
        int hits=bit(site)|other;
        int w=x.all()^hits;
        int free=w&eligible;
        Direct terms[8];
        bool both=count(other)==1;
        bool direct_ok=both || ((flags&16) && count(other)==2);
        int extra=(mode&1) && direct_ok ? direct(terms):0;
        struct Via { int x,source; };
        Via via[8];
        int nvia=0,multiplicity=0;
        if(mode&2){
            int singles=bit(site)|(both?other:0);
            for(int left=w&~eligible;left;left&=left-1){
                int source=first(left),start=nvia;
                for(int i=singles;i;i&=i-1){
                    int xsite=first(i);
                    if(x.a[xsite].distance(x.a[source])==1){
                        assert(nvia<8);
                        via[nvia++]={xsite,source};
                    }
                }
                multiplicity=max(multiplicity,nvia-start);
            }
        }
        assert(multiplicity<=(both?2:1));
        assert(extra+nvia<=(both?8:12));
        if(!free && !extra && !nvia)return;
        if(z>0){
            tested+=z;
            tested_sites+=wide(z)*count(w);
        }
        // Count all edges from W into the complement of W, edges extending
        // outside X and edges whose W endpoint may be relaxed.
        int d=0,m=0,valid=0;
        for(int s=w;s;s&=s-1){
            int i=first(s);
            int leave=4,outside=4;
            for(int j=0;j<x.n;j++)if(x.a[i].distance(x.a[j])==1){
                outside--;
                if(w&bit(j))leave--;
            }
            d+=leave;
            m+=outside;
            if(free&bit(i))valid+=leave;
        }
        auto [rw,dw,iw]=table.weights(d,m,valid,count(free),count(other),extra,multiplicity);
        wide a=wide(z)*p*rw, b=wide(z)*p*dw, g=wide(z)*p*iw;
        for(int s=free;s;s&=s-1){
            int i=first(s),del=bit(i);
            net[one[i]]+=a;
            net[target(del|hits)]+=a;
            net[target(del|bit(site))]-=a;
            net[target(del|other)]-=a;
            relaxed++;
        }
        for(int i=0;i<extra;i++){
            auto r=terms[i];
            net[common]+=b;
            net[r.extension]+=b;
            net[r.base]-=b;
            net[r.other]-=b;
            direct_count++;
        }
        for(int i=0;i<nvia;i++){
            // T_w^x=f(W)+f(X-x-w)-f(W-w)-f(X-x).
            auto [goal,source]=via[i];
            net[common]-=g;
            net[target(bit(goal)|bit(source))]-=g;
            net[target(hits|bit(source))]+=g;
            net[one[goal]]+=g;
            indirect_count++;
        }
        if(multiplicity==2)double_indirect++;
    }
    void apply(i64 z,const PairChoice* pair,const TripleChoice* tri,const MonoChoice* mono){
        int r=tri?3:(mono?1:2);
        int mask[3]={};
        if(tri)copy_n(tri->mask,3,mask);
        else if(mono){
            assert(0<=mono->site && mono->site<x.n);
            mask[0]=bit(mono->site);
        }else{
            if(pair){
                assert(0<=pair->site && pair->site<x.n);
                site=pair->site;
                other=pair->mask;
                modes[pair->mode]++;
            }else default_pair();
            mask[0]=bit(site);
            mask[1]=other;
        }
        int full=0,singletons=0;
        for(int j=0;j<r;j++){
            assert(mask[j]>0 && !(mask[j]&~x.all()) && !(mask[j]&full));
            full|=mask[j];
            singletons+=count(mask[j])==1;
        }
        assert(singletons>=1);
        groups[r]++;
        i64 wrong=r==2?-z:z;
        if(wrong>0){
            charge+=wrong;
            if(singletons>=2)discountable+=wrong;
        }
        wide value=wide(z)*p*scale;
        int deleted[8]={},common=-1;
        for(int s=1;s<bit(r);s++){
            int del=deleted[s&(s-1)]|mask[first(s)];
            deleted[s]=del;
            int j=count(del)==1 ? one[first(del)] : target(del);
            assert(j>=0);
            net[j]+=(count(s)%2 ? value:-value);
            if(s==3)common=j;
        }
        if(r==2 && pair)recover(z,pair->mode,common);
    }
};

template<class Row> void check_order(const vector<Row>& a){
    int prev=-1;
    for(auto r:a){assert(prev<r.pos);prev=r.pos;}
}
template<class Row> const Row* consume(const vector<Row>& a,size_t& next,int position){
    return next<a.size() && a[next].pos==position ? &a[next++]:nullptr;
}
void layer(int k){
    int np=read_int(),nt=read_int(),ns=read_int();
    auto pairs=batch<PairChoice>(np);
    auto triples=batch<TripleChoice>(nt);
    auto monos=batch<MonoChoice>(ns);
    check_order(pairs);check_order(triples);check_order(monos);
    for(auto c:pairs)assert(0<=c.mode && c.mode<=3);
    int n=offset[k+1]-offset[k];
    SortedArrows out(size_t(n)*k*4);
    for(int j=offset[k];j<offset[k+1];j++){
        Shape x(family[j]);
        assert(x.n==k && x.canonical()==family[j] && x.admissible());
        row_mass+=wide(k)*(h[j]<0?-wide(h[j]):wide(h[j]));
        for(int i=0;i<k;i++){
            int b=locate(x.canonical(bit(i)));
            assert(offset[k-1]<=b && b<offset[k]);
            net[b]+=wide(h[j])*scale*q;
            deletions++;
        }
        int d=x.arrows([&](const Shape& y){
            code key=y.canonical();
            int b=locate(key);
            if(b>=0)net[b]+=wide(h[j])*p*scale;
            else out.append(key,h[j]);
        });
        arrows+=d;
        if(h[j]>0){
            positive_rows+=wide(k)*h[j];
            positive_boundary+=wide(d)*h[j];
        }
        net[j]-=wide(h[j])*scale*(i64(k)*q+i64(p)*d);
    }
    int position=0;
    size_t a=0,b=0,c=0;
    out.replay([&](code key,i64 z){
        auto pair=consume(pairs,a,position);
        auto tri=consume(triples,b,position);
        auto mono=consume(monos,c,position);
        assert(!tri || !mono);
        if(z || pair || tri || mono){
            Column col(key);
            assert(col.x.n==k+1);
            col.apply(z,pair,tri,mono);
            exterior_mass+=z<0?-wide(z):wide(z);
        }else omitted_zero++;
        position++;
    });
    assert(a==pairs.size() && b==triples.size() && c==monos.size());
    exterior+=position;
    cerr<<"layer "<<k<<" rows "<<n<<" exterior "<<position
        <<" CPU time "<<clock()/CLOCKS_PER_SEC<<"s"<<endl;
}

int main(){
    levels=read_int();span_limit=read_int();cutoff=read_int();rows=read_int();
    p=read_int();q=read_int();int shift=read_int();flags=read_int();
    assert(3<=levels && levels<=max_k && 2<=span_limit && span_limit<=12);
    if(cutoff>100) {
        assert(cutoff<100000000);
        site_price=cutoff/1000000;
        diameter_price=cutoff/10000%100;
        cutoff%=10000;
        assert(0<site_price && 0<diameter_price);
    }
    assert(site_price*levels<=cutoff && 3<=rows && rows<=40000000);
    assert(0<p && p<q && q<10000000 && 8<=shift && shift<=20);
    assert(flags==126 || flags==62 || flags==30 || (0<=flags && flags<16 && (flags&3)!=3));
    scale=bit(shift);
    table.read();
    generate();
    cerr<<"generated "<<family.size()-1<<" nonempty shapes"<<endl;
    h=batch<i64>(rows);
    net.resize(rows);
    wide mass=0;
    for(i64 x:h)mass+=x<0?-wide(x):wide(x);
    assert(h.front()==0 && mass>0 && mass<=(wide(1)<<56));
    // At most 64*2^56 per birth sum, including intermediate sort records.
    // A conservative absolute bound on the reported numerator is
    // 2^56 * 2^24 * 2^20 * (32+64*(2+7+16*4+12*4)) * 16 * 8 < 2^121.
    for(int k=1;k<=levels;k++)layer(k);
    assert(fgetc(stdin)==EOF && !ferror(stdin));
    assert(charge>=discountable && discountable>=0);
    wide upper=charge*p*scale;
    for(int k=1;k<=levels;k++)for(int j=offset[k];j<offset[k+1];j++)
        upper+=max(net[j],net[j]*k);
    cout<<"deletions "<<deletions<<" arrows "<<arrows<<" exterior "<<exterior<<endl;
    cout<<"mono "<<groups[1]<<" pair "<<groups[2]<<" triple "<<groups[3]
        <<" zero columns omitted "<<omitted_zero<<endl;
    assert(groups[1]+groups[2]+groups[3]+omitted_zero==exterior);
    cout<<"pair mode 0 "<<modes[0]<<" mode 1 "<<modes[1]
        <<" mode 2 "<<modes[2]<<" mode 3 "<<modes[3]<<endl;
    cout<<"relaxations "<<relaxed<<" direct arrows "<<direct_count
        <<" indirect arrows "<<indirect_count<<" twice "<<double_indirect<<endl;
    cout<<"row mass "<<decimal(row_mass)<<" exterior mass "<<decimal(exterior_mass)<<endl;
    assert(positive_rows<=row_mass && positive_boundary<=4*positive_rows);
    assert(tested+charge<=exterior_mass && tested_sites<=(levels-1)*tested);
    cout<<"positive row mass "<<decimal(positive_rows)
        <<" positive boundary mass "<<decimal(positive_boundary)<<endl;
    cout<<"tested exterior mass "<<decimal(tested)
        <<" tested vacancy mass "<<decimal(tested_sites)<<endl;
    cout<<"rate "<<p<<"/"<<q<<" mass "<<decimal(mass)<<" charge "<<decimal(charge)
        <<" two singleton hits "<<decimal(discountable)<<" upper "<<decimal(upper)<<endl;
    cout<<"charge x8 "<<decimal(8*charge)<<" upper x8 "<<decimal(8*upper)<<endl;
    if(upper>=0){cerr<<"The upper sum is not negative"<<endl;return 2;}
    cout<<"Strictly negative upper sum verified"<<endl;
}
