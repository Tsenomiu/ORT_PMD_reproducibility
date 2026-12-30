// Project-internal ORT R2.3 read-only audit.  No genotype calling.
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <map>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <iomanip>
#include <algorithm>
using namespace std;
using ll = long long;
using Key = pair<int,int>;
void need(bool b,const string &s){if(!b)throw runtime_error(s);}
int num(const string& s){
    if(s.empty()) throw runtime_error("empty integer");
    ll x=0;
    for(char c:s){ if(c<'0'||c>'9')throw runtime_error("bad integer: "+s);
      x=x*10+c-'0'; if(x>2147483647)throw runtime_error("integer out of range"); }
    return int(x);
}
int base(const string& s){
    if(s.size()!=1)return -1;
    switch(s[0]){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return -1;}
}
vector<string> split(const string& s,char d='\t'){
    vector<string> v;size_t i=0;
    while(true){auto j=s.find(d,i);v.emplace_back(s,i,j-i);if(j==string::npos)return v;i=j+1;}
}
int cls(int r,int a){
    if((r==1&&a==3)||(r==2&&a==0))return 0;
    if(r!=a&&r%2!=a%2)return 1;
    return 2;
}
struct Marker {int chr,pos,mask,n;};
void panel(const string& file,const string& dest){
    ifstream in(file);ofstream out(dest,ios::binary);
    need(bool(in)&&bool(out),"panel open");
    string line; Marker m{0,0,0,0};ll rows=0,repeats=0,coords=0,unique=0,multi=0;
    auto flush=[&](){if(m.chr){out.write((const char*)&m,sizeof m);coords++;multi+=__builtin_popcount(unsigned(m.mask))>1;}};
    while(getline(in,line)){
        auto v=split(line);need(v.size()==6,"panel columns");
        int c=num(v[1]),p=num(v[3]),r=base(v[4]),a=base(v[5]);
        need(c>=1&&c<=22&&p>0&&r>=0&&a>=0&&r!=a&&Key(c,p)>=Key(m.chr,m.pos),"panel key/order");
        if(c!=m.chr||p!=m.pos){flush();m={c,p,0,0};}
        int bit=1<<(4*r+a); if(m.mask&bit)repeats++;else unique++;
        m.mask|=bit;m.n++;rows++;
    }
    flush();out.close();
    need(in.eof()&&out.good()&&m.chr==22,"panel end");
    cout<<"rows\tunique_keys\trepeated_keys\tpositions\tmultiple_distinct_keys\n"
        <<rows<<'\t'<<unique<<'\t'<<repeats<<'\t'<<coords<<'\t'<<multi<<'\n';
}
struct Rows {
    istream& in;
    Key key{0,0};bool has=false;vector<string> v;
    Rows(istream& in):in(in){next();}
    void next(){
        string line;if(!getline(in,line)){need(in.eof(),"read failed");has=false;return;}
        v=split(line);need(v.size()>=4,"row columns");
        Key k{num(v[0]),num(v[1])};need(k.first>=1&&k.first<=22&&k.second>0&&key<=k,"order");
        key=k;has=true;
    }
};
struct Counts {
    ll covered=0,ns[3]={};double sums[3]={};
    void add(int cl,int r,int a){
        covered+=r+a>=1;
        if(r+a>=3){ns[cl]++;sums[cl]+=double(a)/(r+a);}
    }
    void print(ostream& o)const{
        o<<'\t'<<covered<<'\t'<<ns[0]<<'\t'<<sums[0]<<'\t'<<ns[1]<<'\t'<<sums[1];
    }
};
struct Summary {
    ll rows=0,loci=0,no_bcf=0,extra_bcf=0,no_panel=0,repeat=0,multi=0,omitted=0,sym=0;
    ll dup_tsv=0,dup_bcf=0,conflict=0,bcf_ref=0,bad_ad=0,ref_change=0,old_not_ad1=0;
    ll oldmatch=0,oldmiss=0,changed=0,eligible_changed=0,wrong=0,wrong_eligible=0;
    ll misreads=0,missedreads=0,loss=0,gain=0,lost3=0,gained3=0,nonfirst=0,unknown=0;
    ll dchange=0,tchange=0;
    Counts archived,common,aligned,uniq;
    void print(ostream& o)const{
        for(ll v:{rows,loci,no_bcf,extra_bcf,no_panel,repeat,multi,omitted,sym,dup_tsv,dup_bcf,conflict,bcf_ref,bad_ad,ref_change,old_not_ad1,
              oldmatch,oldmiss,changed,eligible_changed,wrong,wrong_eligible,misreads,missedreads,loss,gain,lost3,gained3,nonfirst,unknown,dchange,tchange})o<<'\t'<<v;
        for(auto x:{archived,common,aligned,uniq})x.print(o);
    }
};
struct Call{
    int ref=-1,dr=-1,first=-1,firstdepth=-1,dp=-1,other=0;
    int ad[4]={-1,-1,-1,-1};
    bool valid=false;string alts,source;
    void set(const vector<string>& v){
        need(v.size()==6,"bcf columns");
        ref=base(v[2]);alts=v[3];source=v[5];
        if(ref<0||v[4]=="."||source.find('.')!=string::npos)return;
        dp=num(v[4]);
        auto a=split(alts,','),d=split(source,',');
        if(a.size()+1!=d.size())return;
        dr=num(d[0]);first=base(a[0]);firstdepth=num(d[1]);
        for(size_t j=0;j<a.size();j++){
            int z=base(a[j]),k=num(d[j+1]);
            if(z==-1){other+=k;continue;}
            if(z==ref||ad[z]>=0)return;
            ad[z]=k;
        }
        valid=true;
    }
};
struct Site{uint64_t key; int32_t r,a;};
void scan(const string& tab,const string& idx,const string& prefix,const string& name){
    map<Key,Counts> primary,unique;
    ofstream blocks(name+".bins"),eligible(name+".eligible",ios::binary),counts(name+".counts");
    need(blocks&&eligible&&counts,"output");
    counts<<"CHR\tPOS\tREF\tALT\tDP\tREF_COUNT\tALT_COUNT\tORIGINAL_ALT_COUNT\n";
    vector<Site> batch;
    ifstream vc(name+".verified");
    int c0,p0,r1,a1,dr1,da1,checked=0;
    map<uint64_t,pair<int,int>> verified;
    while(vc>>c0>>p0>>r1>>a1>>dr1>>da1)
        verified[(uint64_t(c0)<<40)|(uint64_t(p0)<<4)|uint64_t(4*r1+a1)]={dr1,da1};
    need(vc.eof()&&!verified.empty(),"validation input");

    ifstream t(tab),p(idx,ios::binary);ofstream out(prefix+".tsv"),ex(prefix+".examples.tsv");
    need(t&&p&&out&&ex,"open");string header;getline(t,header);
    need(header=="CHR\tPOS\tREF\tALT\tDP\tREF_COUNT\tALT_COUNT\tALT_FRAC\tCLASS","TSV header");
    Rows x(t),y(cin);
    array<Summary,23> stats{};
    Marker m;bool have=bool(p.read((char*)&m,sizeof m));
    ex<<"chr\tpos\tref\tpanel_alt\told_ref\told_alt\tobserved_alts\tAD\tmapped_alt\treason\n";
    map<string,int> quota;
    while(x.has||y.has){
        Key k=(!y.has||(x.has&&x.key<y.key))?x.key:y.key;
        auto &s=stats[k.first];
        while(have&&Key(m.chr,m.pos)<k)have=bool(p.read((char*)&m,sizeof m));
        int mask=(have&&Key(m.chr,m.pos)==k)?m.mask:0;
        if(!x.has||x.key!=k){s.extra_bcf++;while(y.has&&y.key==k)y.next();continue;}
        s.loci++;s.multi+=__builtin_popcount(unsigned(mask))>1;
        if(mask)s.repeat+=m.n>__builtin_popcount(unsigned(mask));
        bool found=y.has&&y.key==k,conflicting=false;
        Call b;
        if(found){
            b.set(y.v);auto first=y.v;y.next();
            while(y.has&&y.key==k){s.dup_bcf++;if(y.v!=first)conflicting=true;y.next();}
            if(conflicting)s.conflict++;
        }
        int seen=0;batch.clear();
        while(x.has&&x.key==k){
            const auto& v=x.v;need(v.size()==9,"TSV columns");
            int r=base(v[2]),a=base(v[3]),r0=num(v[5]),a0=num(v[6]);
            int cl=(r>=0&&a>=0)?cls(r,a):2;
            int bit=(r>=0&&a>=0&&r!=a)?(1<<(r*4+a)):0;
            bool dup=(seen&bit)!=0;
            seen|=bit;s.dup_tsv+=dup;s.rows++;
            s.archived.add(cl,r0,a0);
            string reason;
            int aa=-1;
            if(!found){s.no_bcf++;reason="missing_BCF";}
            else if(!(mask&bit)){s.no_panel++;reason="not_panel_key";}
            else if(conflicting){reason="conflicting_BCF";}
            else if(!b.valid){s.bad_ad++;reason="invalid_AD";}
            else if(b.ref!=r){s.bcf_ref++;reason="ref_mismatch";}
            else if(b.dr!=r0||b.dp!=num(v[4])){s.ref_change++;reason="DP_or_REF_changed";}
            else if(b.ad[a]<0&&b.other>0){s.sym++;reason="unresolved_symbolic_depth";}
            else {
                aa=max(0,b.ad[a]);
                s.old_not_ad1+=b.firstdepth!=a0;
                s.oldmatch+=b.first==a;
                s.oldmiss+=b.first!=a;
                s.nonfirst+=b.first!=a&&aa>0;
                bool was=r0+a0>=3&&cl!=2,now=r0+aa>=3&&cl!=2;
                if(b.first!=a&&b.firstdepth==a0&&a0>0){
                    s.wrong++;s.wrong_eligible+=was;s.misreads+=a0;s.missedreads+=aa;
                    reason=was?(cl==0?"eligible_wrong_D":"eligible_wrong_T"):"other_wrong";
                }
                if(a0!=aa){
                    s.changed++;s.eligible_changed+=was;
                    s.dchange+=was&&cl==0;s.tchange+=was&&cl==1;
                    if(reason.empty())reason="different_count";
                }
                s.loss+=r0+a0>0&&r0+aa==0;s.gain+=r0+a0==0&&r0+aa>0;
                s.lost3+=was&&!now;s.gained3+=!was&&now;
                s.common.add(cl,r0,a0);s.aligned.add(cl,r0,aa);
                if(!dup)s.uniq.add(cl,r0,aa);
                uint64_t code=(uint64_t(k.first)<<40)|(uint64_t(k.second)<<4)|uint64_t(4*r+a);
                Key block(k.first,(k.second-1)/5000000);
                primary[block].add(cl,r0,aa);
                if(!dup){
                    if(verified.count(code)){
                        need(verified.at(code)==make_pair(r0,aa),"independent BAM depth mismatch "+name);
                        checked++;
                    }
                    unique[block].add(cl,r0,aa);
                    if(now)batch.push_back({code,r0,aa});
                }
                counts<<v[0]<<'\t'<<v[1]<<'\t'<<v[2]<<'\t'<<v[3]<<'\t'<<b.dp<<'\t'<<r0<<'\t'<<aa<<'\t'<<a0<<'\n';
            }
            if(aa<0)s.unknown++;
            if(!reason.empty()&&quota[reason]++<12)
                ex<<k.first<<'\t'<<k.second<<'\t'<<v[2]<<'\t'<<v[3]<<'\t'<<r0<<'\t'<<a0<<'\t'<<b.alts<<'\t'<<b.source<<'\t'<<aa<<'\t'<<reason<<'\n';
            x.next();
        }
        if(batch.size()>1)sort(batch.begin(),batch.end(),[](const Site& a,const Site& b){return a.key<b.key;});
        for(const auto &site:batch)eligible.write((const char*)&site,sizeof site);
        s.omitted+=__builtin_popcount(unsigned(mask&~seen));
    }
    out<<setprecision(17);
    need(checked==int(verified.size()),"unseen validation row");
    blocks<<setprecision(17);
    for(int u=0;u<2;u++)for(const auto& item:(u?unique:primary)){
        blocks<<name<<'\t'<<(u?"unique":"primary")<<'\t'<<item.first.first<<':'<<item.first.second;
        item.second.print(blocks);blocks<<'\n';
    }
    blocks.close();eligible.close();counts.close();
    need(blocks.good()&&eligible.good()&&counts.good(),"failed write");
    cerr<<"matched distinct independently checked target alleles "<<checked<<endl;
    out<<"chr\trows\tloci\tno_bcf\textra_bcf_loci\tno_panel\tpanel_repeat_loci\tpanel_multi_loci\tomitted_keys\tsymbolic_unknown\tdup_tsv\tdup_bcf\tconflict_loci\tbcf_ref\tbad_ad\tref_or_dp_change\told_not_ad1\tfirst_same\tfirst_other\tchanged\teligible_changed\twrong_positive\twrong_eligible\twrong_reads\tmissed_reads\tlost1\tgained1\tlost3\tgained3\tnonfirst_support\tunknown\tD_changed\tT_changed";
    for(string mode:{"archive","resolved","exact","unique"})
        for(string field:{"covered","D","Dsum","T","Tsum"})out<<'\t'<<mode<<'_'<<field;
    out<<'\n';
    for(int c=1;c<=22;c++){need(stats[c].rows>0,"missing chromosome");out<<c;stats[c].print(out);out<<'\n';}
    out.close();ex.close();need(out.good()&&ex.good(),"write error");
}
int main(int argc,char**argv)try{
    ios::sync_with_stdio(false);cin.tie(nullptr);
    if(argc==4&&string(argv[1])=="panel")panel(argv[2],argv[3]);
    else if(argc==6&&string(argv[1])=="scan")scan(argv[2],argv[3],argv[4],argv[5]);
    else throw runtime_error("args");
    return 0;
}catch(const exception& e){cerr<<e.what()<<endl;return 1;}
