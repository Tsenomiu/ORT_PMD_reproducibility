// ORT R2.3: paired observations at panel coordinates, stored BAM qualities only.
// C++14, -O3 -lz. No remapping, pileup, BAQ, or genotype calls.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <zlib.h>

using namespace std;
using U = uint64_t;
using ByteT = unsigned char;
static const int L[] = {0,249250621,243199373,198022430,191154276,180915260,
    171115067,159138663,146364022,141213431,135534747,135006516,133851895,
    115169878,107349540,102531392,90354753,81195210,78077248,59128983,
    63025520,48129895,51304566};
static void need(bool good, const char *why) { if(!good) throw runtime_error(why); }
static inline uint32_t word(const ByteT *p) {
    return uint32_t(p[0])|(uint32_t(p[1])<<8)|(uint32_t(p[2])<<16)|(uint32_t(p[3])<<24);
}
static inline int32_t sint(const ByteT *p) {return int32_t(word(p));}

struct Entry {U key; int32_t ac,eas;};
static_assert(sizeof(Entry)==16,"panel ABI");
struct Panel {
    ifstream f;
    Entry next{};
    bool live=false;
    U prev=0,keys=0,positions=0;
    int chr=0;
    vector<ByteT> mask;
    explicit Panel(const string &s):f(s,ios::binary){
        need(f.is_open(),"open panel"); advance();
    }
    void advance(){
        live=bool(f.read((char*)&next,sizeof next));
        if(!live){need(f.eof()&&!f.bad()&&f.gcount()==0,"short panel");return;}
        need(next.key>prev,"unsorted or repeated panel key");
        prev=next.key;
    }
    void select(int c){
        if(c==chr)return;
        need(c==chr+1&&c<=22,"unexpected chromosome transition");
        chr=c;
        mask.assign(size_t(L[c]),0);
        U n=0;
        while(live&&(next.key>>40)==U(c)){
            U p=(next.key>>4)&((U(1)<<36)-1);
            unsigned r=(next.key>>2)&3,a=next.key&3;
            need(p>=1&&p<=U(L[c])&&r!=a,"invalid panel allele/position");
            auto &v=mask[p-1];
            if(!v)++positions;
            v|=ByteT((1u<<r)|(1u<<a)); // BAM sequence codes: A=1 C=2 G=4 T=8
            ++n;++keys;advance();
        }
        need(n>0,"missing panel chromosome");
    }
};

struct Read {
    vector<ByteT> bytes;
    int tid=-1,pos=-1,n=0,flag=0,mq=0,nc=0,nl=0;
    const ByteT *cigar() const {return bytes.data()+32+nl;}
    const ByteT *seq() const {return cigar()+4*nc;}
    const ByteT *qual() const {return seq()+(n+1)/2;}
    void parse(){
        const auto p=bytes.data();
        tid=sint(p);pos=sint(p+4);nl=p[8];mq=p[9];
        nc=word(p+12)&65535;flag=word(p+12)>>16;n=sint(p+16);
        need(n>=0&&nl>=1&&32ULL+nl+4ULL*nc+(U(n)+1)/2+n<=bytes.size(),
             "invalid BAM record lengths");
        need(bytes[31+nl]==0&&tid>=-1&&pos>=-1,"invalid BAM record");
        need((flag&4)||(tid>=0&&pos>=0&&nc&&n),"mapped read lacks position, CIGAR or SEQ");
    }
    pair<int,int> locus() const {return {tid<0?2147483647:tid,pos};}
    // Compare every invariant core field except the indexing bin. Aux tags may differ.
    int compare(const Read &b) const {
        const auto a0=bytes.data(),b0=b.bytes.data();
        int x=memcmp(a0,b0,10);
        if(x)return x;
        x=memcmp(a0+12,b0+12,20);
        if(x)return x;
        return memcmp(a0+32,b0+32,nl+4*nc+(n+1)/2);
    }
};

using Dict=vector<pair<string,int>>;
struct Source {
    gzFile file=nullptr;
    Dict refs;
    vector<Read> rows;
    Read pending;
    bool live=false;
    size_t size=0;
    string path;
    bool extract(void *p,int length,bool eof_ok=false){
        if(length==0)return true;
        int n=gzread(file,p,unsigned(length));
        if(n==length)return true;
        int err=0;string msg=gzerror(file,&err);
        if(eof_ok&&n==0&&gzeof(file)&&(err==Z_OK||err==Z_STREAM_END))return false;
        throw runtime_error("truncated BAM or decompression error: "+path+" "+msg);
    }
    int integer(){ByteT buf[4];extract(buf,4);return sint(buf);}
    bool read_one(Read &r){
        ByteT buf[4];if(!extract(buf,4,true))return false;
        int length=sint(buf);need(length>=32&&length<(1<<26),"bad BAM block length");
        r.bytes.resize(length);extract(r.bytes.data(),length);r.parse();
        need(r.tid<int(refs.size()),"BAM reference index");
        return true;
    }
    explicit Source(const string &s):path(s){
        file=gzopen(s.c_str(),"rb");need(file!=nullptr,"open BAM");
        need(gzbuffer(file,1<<20)==0,"zlib buffer");
        char magic[4];extract(magic,4);need(!memcmp(magic,"BAM\1",4),"not BAM");
        int t=integer();need(t>=0&&t<(1<<26),"header length");
        vector<char> txt(t);extract(txt.data(),t);
        int nr=integer();need(nr>=22&&nr<1000000,"reference count");
        for(int i=0;i<nr;i++){
            int k=integer();need(k>=2&&k<=4096,"contig name");
            vector<char> name(k);extract(name.data(),k);
            need(name.back()==0,"contig terminator");
            int l=integer();
            refs.emplace_back(string(name.data()),l);
            if(i<22)need(refs.back().first==to_string(i+1)&&l==L[i+1],"not GRCh37 1..22");
        }
        live=read_one(pending);
    }
    ~Source(){if(file)gzclose(file);}
    void finish(){
        need(!live,"extra reads");
        int result=gzclose(file);file=nullptr;need(result==Z_OK,"BAM close/CRC");
    }
    bool group(){
        size=0;
        if(!live)return false;
        auto site=pending.locus();
        do{
            if(size==rows.size())rows.emplace_back();
            swap(rows[size++],pending);
            need(size<1000000,"excessive number of reads at one coordinate");
            live=read_one(pending);
            if(live)need(site<=pending.locus(),"BAM not coordinate sorted");
        }while(live&&site.first!=2147483647&&pending.locus()==site);
        return true;
    }
    void order(){
        sort(rows.begin(),rows.begin()+size,[](const Read &a,const Read &b){return a.compare(b)<0;});
        for(size_t j=1;j<size;j++){
            const Read &x=rows[j-1],&y=rows[j];
            if(!x.compare(y))need(!memcmp(x.qual(),y.qual(),x.n),"ambiguous same-key record reorder");
        }
    }
};

struct Stats {
    U all=0,mp=0,mq=0,missing=0,pre=0,post=0,down=0,up=0,high=0,low=0;
    void note(unsigned x,unsigned y){
        ++all;
        if(x==255||y==255){mp+=x==255;mq+=y==255;++missing;return;}
        pre+=x>=20;post+=y>=20;
        if(x>=20){if(y>=20)++high;else ++down;}
        else {if(y>=20)++up;else ++low;}
    }
    void add(const Stats &s){
        all+=s.all;mp+=s.mp;mq+=s.mq;missing+=s.missing;pre+=s.pre;
        post+=s.post;down+=s.down;up+=s.up;high+=s.high;low+=s.low;
    }
    void emit(ostream &o,const string &id,const string &c,const string &scope)const{
        need(pre>0&&all==missing+high+low+down+up&&pre==high+down&&post==high+up,
             "empty chromosome or inconsistent counts");
        o<<id<<'\t'<<c<<'\t'<<scope<<'\t'<<all<<'\t'<<mp<<'\t'<<mq<<'\t'
         <<missing<<'\t'<<all-missing<<'\t'<<pre<<'\t'<<post<<'\t'<<down<<'\t'
         <<up<<'\t'<<setprecision(16)<<100.0*down/pre<<'\t'<<high<<'\t'<<low<<'\n';
    }
};
struct Comparison {
    Stats s[3][23][2]{};
    U ambiguous=0;
    void observe(const Read &r,const array<const ByteT*,3> &after,int nw,const Panel &panel){
        int c=r.tid+1,q=0;
        int64_t p=r.pos;
        auto seq=r.seq(),qual=r.qual();
        for(int j=0;j<r.nc;j++){
            auto code=word(r.cigar()+4*j);
            int len=code>>4,op=code&15;
            need(len>0&&op<=8,"unsupported CIGAR operation");
            bool shared=(op==0||op==7||op==8);
            bool ref=shared||op==2||op==3;
            bool query=shared||op==1||op==4;
            if(query)need(len<=r.n-q,"CIGAR exceeds read");
            if(ref)need(p+len<=L[c],"CIGAR exceeds chromosome");
            if(shared)for(int k=0;k<len;k++){
                ByteT mask=panel.mask[p+k];
                if(!mask)continue;
                int index=q+k;
                unsigned b=(seq[index/2]>>((index&1)?0:4))&15;
                if(!b||(b&(b-1))){++ambiguous;continue;}
                for(int w=0;w<nw;w++){
                    auto &v=s[w][c];
                    v[0].note(qual[index],after[w][index]);
                    if(mask&b)v[1].note(qual[index],after[w][index]);
                }
            }
            if(ref)p+=len;
            if(query)q+=len;
        }
        need(q==r.n,"CIGAR query length");
    }
};
int main(int argc,char **argv)try{
    need(argc==7||argc==8,"usage: bq panel.bin library outprefix raw.bam 5.bam 12.bam [10.bam]");
    string lib=argv[2],prefix=argv[3];
    need(lib=="ORT15_fu"||lib=="ORT16_fu"||lib=="ORT15_nu"||lib=="ORT16_nu","library ID");
    int nw=argc-5;
    need((lib.substr(6)=="nu")==(nw==3),"wrong rescaling window count");
    int windows[]={5,12,10};
    Panel panel(argv[1]);
    vector<unique_ptr<Source>> bam;
    for(int j=4;j<argc;j++){
        bam.emplace_back(new Source(argv[j]));
        need(bam.front()->refs==bam.back()->refs,"reference dictionary mismatch");
    }
    auto &raw=*bam[0];
    Comparison comp;
    U reads=0,kept=0,reordered=0;
    while(raw.group()){
        bool mismatch=false;
        for(int w=1;w<=nw;w++){
            auto &other=*bam[w];
            need(other.group()&&raw.size==other.size&&raw.rows[0].locus()==other.rows[0].locus(),
                 "read coordinates or multiplicity differ");
            for(size_t j=0;j<raw.size&&!mismatch;j++)
                mismatch=raw.rows[j].compare(other.rows[j])!=0;
        }
        if(mismatch){
            need(raw.size>1,"read identity or alignment differs");
            ++reordered;
            for(auto &b:bam)b->order();
        }
        for(size_t j=0;j<raw.size;j++){
            auto &r=raw.rows[j];
            array<const ByteT*,3> after{};
            for(int w=0;w<nw;w++){
                auto &t=bam[w+1]->rows[j];
                if(mismatch)need(!r.compare(t),"reordered group identity or alignment mismatch");
                after[w]=t.qual();
            }
            ++reads;
            if(r.tid<0||r.tid>=22||r.mq<30||(r.flag&(4|256|512|1024)))continue;
            need(!(r.flag&1),"unexpected paired read: overlap handling required");
            ++kept;
            if(r.tid+1!=panel.chr)panel.select(r.tid+1);
            comp.observe(r,after,nw,panel);
        }
    }
    for(auto &b:bam)b->finish();
    need(!panel.live&&panel.chr==22&&panel.keys>0&&kept>0,"incomplete panel or BAM");
    ofstream out(prefix+".tsv"),qc(prefix+".qc.tsv");
    need(out&&qc,"output open error");
    out<<"id\tchr\tscope\tn_obs\tmissing_pre\tmissing_post\tmissing_either\tcomparable\tpre_pass\tpost_pass\tdown\tup\tdown_pct\tsame_high\tsame_low\n";
    for(int w=0;w<nw;w++){
        string id=lib+"_rescale"+to_string(windows[w]);
        for(int k=0;k<2;k++){
            Stats total;
            for(int c=1;c<=22;c++){
                const auto &x=comp.s[w][c][k];
                x.emit(out,id,to_string(c),k?"panel":"all");total.add(x);
            }
            total.emit(out,id,"ALL",k?"panel":"all");
        }
    }
    qc<<"library\twindows\treads\tfiltered_reads\tkept_reads\tambiguous_observations\ttied_reorders\tpanel_keys\tpanel_positions\n";
    qc<<lib<<'\t'<<nw<<'\t'<<reads<<'\t'<<reads-kept<<'\t'<<kept<<'\t'
      <<comp.ambiguous<<'\t'<<reordered<<'\t'<<panel.keys<<'\t'<<panel.positions<<'\n';
    out.close();qc.close();need(out.good()&&qc.good(),"output write error");
    return 0;
}catch(const exception &e){cerr<<"bq: "<<e.what()<<'\n';return 1;}
