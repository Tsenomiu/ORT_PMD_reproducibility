// Reuse exact.cpp's parser, SNP classes, binning primitives and eligible ABI.
// The historical audit's independent BAM gate is not part of external runs.
#define main archived_audit_main
#include "exact.cpp"
#undef main
#include <sstream>
static_assert(sizeof(Site)==16,"unsupported record layout");
struct Target { int32_t chr,pos,r,a; };
static const int length37[] = {
    0,249250621,243199373,198022430,191154276,180915260,171115067,159138663,
    146364022,141213431,135534747,135006516,133851895,115169878,107349540,
    102531392,90354753,81195210,78077248,59128983,63025520,48129895,51304566
};

// The primary analysis needs panel rows before exact-key deduplication.
void prepare() {
    ofstream raw("targets.bin",ios::binary), part;
    need(raw.good(),"target index");
    int last=0, ref=-1;
    Key prev{};
    for (Rows rows(cin); rows.has; rows.next()) {
        int c=rows.key.first, p=rows.key.second;
        const auto &v=rows.v;
        need(v.size()==7 && p<=length37[c],"panel columns/GRCh37 position");
        int r=base(v[2]), a=base(v[3]);
        need(r>=0 && a>=0 && r!=a && (rows.key!=prev || ref==r),"panel alleles");
        need(v[4].size()<=4 && v[5]=="5008" && num(v[4])<=5008,"AC/AN");
        if(c!=last){
            need(c==last+1,"missing panel chromosome");
            if(last){part.close();need(part.good(),"panel write");}
            part.open(to_string(c)+".tsv");
            last=c;
        }
        Target target{c,p,r,a};
        raw.write(reinterpret_cast<const char*>(&target),sizeof target);
        for(size_t j=0;j<v.size();++j)part<<(j?"\t":"")<<v[j];
        part<<'\n';
        prev=rows.key; ref=r;
    }
    raw.close(); part.close();
    need(last==22 && raw.good() && part.good(),"incomplete panel");
}

void process(const string &id,const string &archive) {
    ifstream index("targets.bin",ios::binary), old(archive);
    ofstream eligible(id+".eligible",ios::binary), counts(id+".counts");
    need(index && eligible && counts,"state files");
    if(!archive.empty()){
        string header; getline(old,header);
        need(header=="CHR\tPOS\tREF\tALT\tDP\tREF_COUNT\tALT_COUNT\tALT_FRAC\tCLASS","archive header");
    }
    istringstream empty;
    Rows x(archive.empty() ? static_cast<istream&>(empty) : old);
    Target m{};
    auto advance=[&](){
        if(index.read(reinterpret_cast<char*>(&m),sizeof m))return true;
        need(index.eof() && !index.bad() && !index.gcount(),"truncated index");
        return false;
    };
    bool active=advance();
    map<Key,Counts> bins[2];
    const string dna="ACGT";
    counts<<"CHR\tPOS\tREF\tALT\tDP\tREF_COUNT\tALT_COUNT\tORIGINAL_ALT_COUNT\n";
    Rows y(cin);
    while(y.has){
        Key k=y.key;
        while(active && Key(m.chr,m.pos)<k)active=advance();
        need(active && Key(m.chr,m.pos)==k,"off-panel pileup");
        Call call;
        call.set(y.v);
        need(call.valid && call.dp<=10000 && call.dr<=10000,"invalid DP/AD");
        for(int n:call.ad)need(n<=10000,"invalid AD");
        auto row=y.v;
        y.next();
        while(y.has && y.key==k){
            need(y.v==row,"conflicting pileup observations");
            y.next();
        }
        Key block(k.first,(k.second-1)/5000000);
        vector<Site> shared;
        int seen=0,mask=0;
        auto emit=[&](int r,int a){
            need(r>=0 && a>=0 && (mask&(1<<(4*r+a))),"off-panel archived key");
            int code=4*r+a;
            need(call.ref==r,"REF mismatch");
            need(call.ad[a]>=0 || call.other==0,"unresolved symbolic depth");
            int dr=call.dr,da=max(0,call.ad[a]),cl=cls(r,a);
            counts<<k.first<<'\t'<<k.second<<'\t'<<dna[r]<<'\t'<<dna[a]<<'\t'
                  <<call.dp<<'\t'<<dr<<'\t'<<da<<'\t'<<call.firstdepth<<'\n';
            bins[0][block].add(cl,dr,da);
            if(!(seen&(1<<code))){
                bins[1][block].add(cl,dr,da);
                seen|=1<<code;
                if(cl!=2 && dr+da>=3){
                    uint64_t key=(uint64_t(k.first)<<40)|(uint64_t(k.second)<<4)|code;
                    shared.push_back({key,dr,da});
                }
            }
        };
        do {
            mask|=1<<(4*m.r+m.a);
            if(archive.empty())emit(m.r,m.a);
            active=advance();
        }while(active && Key(m.chr,m.pos)==k);
        while(x.has && x.key==k){
            need(x.v.size()==9 && num(x.v[4])==call.dp && num(x.v[5])==call.dr,"archived DP/REF");
            emit(base(x.v[2]),base(x.v[3]));
            x.next();
        }
        need(mask==seen,"archive missing panel keys");
        sort(shared.begin(),shared.end(),[](const Site& a,const Site& b){return a.key<b.key;});
        for(const auto &s:shared)eligible.write(reinterpret_cast<const char*>(&s),sizeof s);
    }
    need(!x.has,"unmatched archive");
    counts.close(); eligible.close();
    need(counts.good() && eligible.good(),"state write");
    cout<<setprecision(17);
    for(int u=0;u<2;u++)for(const auto &item:bins[u]){
        cout<<id<<'\t'<<(u?"unique":"primary")<<'\t'<<item.first.first<<':'<<item.first.second;
        item.second.print(cout); cout<<'\n';
    }
    cout.flush(); need(cout.good(),"block write");
}

int main(int argc,char **argv)try{
    ios::sync_with_stdio(false);cin.tie(nullptr);
    if(argc==2 && string(argv[1])=="prepare")prepare();
    else if(argc==4 && string(argv[1])=="scan")process(argv[2],argv[3]);
    else throw runtime_error("usage: portable prepare | portable scan ID ARCHIVE");
    return 0;
}catch(const exception &e){cerr<<e.what()<<endl;return 1;}
