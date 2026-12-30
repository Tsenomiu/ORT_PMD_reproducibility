// ORT R2.4. Independent arithmetic implementation of TKGWV2 v1.0b HRC.
#include <bits/stdc++.h>
#include <openssl/sha.h>
using namespace std;
using L=long long;
const int SCALE=100000;
const string states[]={"raw","trim5","bamrefine5","rescale5"};
const string samples[]={"ORT15_nu","ORT16_nu","ORT15_fu","ORT16_fu"};
const string groups[]={"nu_nu","fu_fu","15nu_16fu","16nu_15fu"};
const int sides[][2]={{0,1},{2,3},{0,3},{1,2}};
const string panels[]={"native","shared","shared_tv"};
const string out="review/";
void require(bool b,const string &s){if(!b)throw runtime_error(s);}
bool base(char c){return c=='A'||c=='C'||c=='G'||c=='T';}
bool purine(char c){return c=='A'||c=='G';}
struct Site {
    int pos,maf; unsigned char chr; char a,b;
    bool operator<(const Site& s)const{return chr==s.chr?pos<s.pos:chr<s.chr;}
};
struct Lines{
    FILE *f; char buf[1024],*part[7];
    Lines(const string &p){f=fopen(p.c_str(),"r");require(f!=nullptr,p);setvbuf(f,nullptr,_IOFBF,1<<20);}
    ~Lines(){fclose(f);}
    bool next(int n){
        if(!fgets(buf,sizeof buf,f)){require(!ferror(f),"read failure");return false;}
        int i=0;char *s=buf;
        while(*s){
            while(*s&&*s<=' ')s++;
            if(!*s)break;
            if(i>=n)throw runtime_error("excess columns");
            part[i++]=s;while(*s>' ')s++;
            if(*s)*s++=0;
        }
        if(i!=n)throw runtime_error("missing fields");return true;
    }
    Site locus(){
        char *q=nullptr;long c=strtol(part[0],&q,10);
        if(*q||c<1||c>22)throw runtime_error("not autosomal");
        long c2=strtol(part[1],&q,10);
        if(c2!=c||*q!='_')throw runtime_error("bad variant ID");
        long p=strtol(q+1,&q,10);
        if(*q||p<1||p>250000000)throw runtime_error("bad variant position");
        return {(int)p,0,(unsigned char)c,0,0};
    }
};
vector<Site> refdata;
void loadfreq(const string &path){
    Lines f(path);require(f.next(6)&&string(f.part[4])=="MAF","FRQ header");
    refdata.reserve(80000000);L fixed=0,bad=0;
    while(f.next(6)){
        auto s=f.locus();char *end=nullptr;
        s.a=f.part[2][0];s.b=f.part[3][0];
        const double p=strtod(f.part[4],&end);
        if(*end||!isfinite(p)||p<0||p>=1||!base(s.a)||!base(s.b)||s.a==s.b||f.part[2][1]||f.part[3][1]){
            ++bad;s.maf=0;
        }else{
            s.maf=(int)nearbyint(p*SCALE);
            if(s.maf==0||s.maf==SCALE){s.maf=0;++fixed;}
        }
        refdata.push_back(s);
    }
    require(!refdata.empty(),"empty reference");
    if(!is_sorted(refdata.begin(),refdata.end()))sort(refdata.begin(),refdata.end());
    L ambiguous=0;
    for(size_t i=1;i<refdata.size();++i)if(!(refdata[i-1]<refdata[i])){
        refdata[i-1].maf=refdata[i].maf=0;++ambiguous;
    }
    ofstream q(out+"frequency.tsv");q<<"rows\tfixed\tinvalid\tduplicate_extra_rows_excluded\n"<<refdata.size()<<'\t'<<fixed<<'\t'<<bad<<'\t'<<ambiguous<<'\n';
    cerr<<"EAS reference loaded: "<<refdata.size()<<", duplicate exclusions "<<ambiguous<<endl;
}
vector<uint8_t> calls[16];
struct Log {L lines=0,noRef=0,fixed=0,missing=0,outside=0,pass=0;string iid;};
Log logs[16];
string name(int i){return samples[i/4]+"_"+states[i%4];}
void loadone(const string &dir,int i){
    string id=name(i),path=dir+"/"+id;
    Lines m(path+".map");ifstream ped(path+".ped",ios::binary);
    require(ped.good(),id+" PED open");string fid,father,mother,sex,trait;
    Log &q=logs[i];ped>>fid>>q.iid>>father>>mother>>sex>>trait;
    require(q.iid==id||(i%4==2&&q.iid==samples[i/4]),"sample ID "+id+" received "+q.iid);
    auto &c=calls[i];c.assign(refdata.size(),0);
    size_t k=0;Site last={};char *end=nullptr;
    auto allele=[&](){int ch;do{ch=ped.get();}while(ch>=0&&ch<=32);
        if(ch<0)throw runtime_error("truncated PED "+id);
        if(ped.peek()>32){while(ped.peek()>32)ped.get();return char('?');}
        return char(ch);};
    while(m.next(4)){
        Site s=m.locus();long pp=strtol(m.part[3],&end,10);
        if(*end||pp!=s.pos||!(last<s))throw runtime_error("unsorted/duplicate MAP or bad coordinate "+id+" "+m.part[1]);
        last=s;++q.lines;char a=allele(),b=allele();
        if(a!=b)throw runtime_error("not pseudo-haploid "+id);
        if(a=='0'){++q.missing;continue;}
        while(k<refdata.size()&&refdata[k]<s)++k;
        if(k==refdata.size()||s<refdata[k]){++q.noRef;continue;}
        const auto &r=refdata[k];
        if(!r.maf){++q.fixed;continue;}
        if(a!=r.a&&a!=r.b){++q.outside;continue;}
        c[k]=a==r.a?1:2;++q.pass;
    }
    string extra;require(!(ped>>extra)&&ped.eof()&&q.pass>0,"PED/MAP length invalid "+id);
    require(q.lines==q.missing+q.noRef+q.fixed+q.outside+q.pass,"accounting "+id);
}
// Bin by reference probability and both calls. Each chromosome remains separate.
struct Bin {
    int p1,p2,match;
    array<L,23> n{};
};
struct Panel {
    SHA256_CTX h;
    unordered_map<int,Bin> bins;
    L n=0,c0=0,tv=0;
    Panel(){SHA256_Init(&h);}
    void add(const Site& s,int a,int b,bool isTv){
        int key=s.maf*4+(a-1)*2+(b-1);
        auto &z=bins[key];z.p1=(a==1?s.maf:SCALE-s.maf);z.p2=(b==1?s.maf:SCALE-s.maf);
        z.match=(a==b);++z.n[0];++z.n[s.chr];++n;c0+=a!=b;tv+=isTv;
        unsigned pos=s.pos;
        uint8_t tag[7]={s.chr,uint8_t(pos>>24),uint8_t(pos>>16),uint8_t(pos>>8),uint8_t(pos),uint8_t(s.a),uint8_t(s.b)};
        SHA256_Update(&h,tag,7);
    }
    string digest(){
        uint8_t md[32];SHA256_Final(md,&h);ostringstream os;
        for(auto a:md)os<<hex<<setw(2)<<setfill('0')<<(int)a;return os.str();
    }
    // Reconstruct both directions of the original inner leave-one-marker-out mean,
    // re-estimating all sums after each outer autosome omission.
    void calc(int omit,const string &label,ostream &est){
        L total=0,mism=0,w1=0,w2=0;
        for(auto &e:bins){
            auto &z=e.second;L k=z.n[0]-(omit?z.n[omit]:0);
            total+=k;mism+=k*(1-z.match);w1+=k*(SCALE-z.p1);w2+=k*(SCALE-z.p2);
        }
        require(total>1&&w1>SCALE&&w2>SCALE,"insufficient observations");
        long double v=0;
        for(auto &e:bins){
            auto &z=e.second;L k=z.n[0]-(omit?z.n[omit]:0);
            long double mismatch=(mism-(1-z.match))*SCALE;
            v+=k*((1-mismatch/(w1-(SCALE-z.p1)))+(1-mismatch/(w2-(SCALE-z.p2))));
        }
        long double hrc=v/(2*total);
        require(isfinite(hrc),"bad HRC");
        est<<label<<'\t'<<omit<<'\t'<<total<<'\t'<<mism<<'\t'<<total-mism<<'\t'<<setprecision(17)<<hrc<<'\n';
    }
};
Panel res[4][4][3];
void pairgroup(int g){
    int l=sides[g][0]*4,r=sides[g][1]*4;
    for(size_t i=0;i<refdata.size();i++){
        const auto &s=refdata[i];if(!s.maf)continue;
        bool tv=purine(s.a)!=purine(s.b);
        bool common=true;
        for(int t=0;t<4;t++){
            int a=calls[l+t][i],b=calls[r+t][i];
            if(a&&b)res[g][t][0].add(s,a,b,tv);
            else common=false;
        }
        if(common)for(int t=0;t<4;t++){
            int a=calls[l+t][i],b=calls[r+t][i];
            res[g][t][1].add(s,a,b,tv);
            if(tv)res[g][t][2].add(s,a,b,tv);
        }
    }
}
int main(int argc,char **argv){
  try{
    require(argc==3,"args peds frequency");loadfreq(argv[2]);
    for(int first=0;first<16;first+=4){
        vector<future<void>> pool;
        for(int j=first;j<first+4;j++)pool.emplace_back(async(launch::async,loadone,string(argv[1]),j));
        for(auto &f:pool)f.get();
        cerr<<"Finished calls "<<first+4<<"/16"<<endl;
    }
    ofstream qc(out+"sample_qc.tsv");
    qc<<"sample\tiid\trows\tmissing\tno_reference\tfixed_or_excluded\tother_allele\tpass\n";
    for(int i=0;i<16;i++){
        auto &z=logs[i];qc<<name(i)<<'\t'<<z.iid<<'\t'<<z.lines<<'\t'<<z.missing<<'\t'<<z.noRef<<'\t'<<z.fixed<<'\t'<<z.outside<<'\t'<<z.pass<<'\n';
    }
    vector<future<void>> pool;
    for(int g=0;g<4;g++)pool.emplace_back(async(launch::async,pairgroup,g));
    for(auto &f:pool)f.get();
    ofstream ps(out+"panels.tsv"),est(out+"estimates.tsv"),bins(out+"components.tsv");
    ps<<"group\tstate\tpanel\tn\tcounts0\tcounts4\tsha256\tn_transversions\n";
    est<<"group\tstate\tpanel\tomit\tn\tcounts0\tcounts4\thrc\n";
    bins<<"group\tstate\tpanel\tp1_1e5\tp2_1e5\tmatch";
    for(int i=1;i<=22;i++)bins<<"\tchr"<<i;
    bins<<'\n';
    for(int g=0;g<4;g++)for(int t=0;t<4;t++)for(int p=0;p<3;p++){
        Panel &u=res[g][t][p];string label=groups[g]+"\t"+states[t]+"\t"+panels[p];
        require(res[g][t][1].tv==res[g][t][2].n&&res[g][t][2].tv==res[g][t][2].n,"transversion nesting");
        ps<<label<<'\t'<<u.n<<'\t'<<u.c0<<'\t'<<u.n-u.c0<<'\t'<<u.digest()<<'\t'<<u.tv<<'\n';
        for(int j=0;j<=22;j++)u.calc(j,label,est);
        for(auto &e:u.bins){
            auto &z=e.second;bins<<label<<'\t'<<z.p1<<'\t'<<z.p2<<'\t'<<z.match;
            for(int k=1;k<=22;k++)bins<<'\t'<<z.n[k];
            bins<<'\n';
        }
    }
    ps.close();est.close();bins.close();qc.close();
    require(ps&&est&&bins&&qc,"output error");
  }catch(const exception& e){cerr<<e.what()<<endl;return 1;}
  return 0;
}
