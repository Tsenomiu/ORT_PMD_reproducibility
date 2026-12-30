// ORT AF + BQ20: exact sites, frequency pooling and effective depth diagnostic.
#include <algorithm>
#include <vector>
#include <array>
#include <map>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <zlib.h>
using namespace std;
using U=uint64_t;
struct Marker{U key;int32_t ac,eas;};
static_assert(sizeof(Marker)==16,"key layout");
void require(bool ok,const string &s){if(!ok)throw runtime_error(s);}
int b(char c){switch(c){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:throw runtime_error("not SNP");}}
int cl(int r,int a){if((r==1&&a==3)||(r==2&&a==0))return 0;if((r^a)!=2)return 1;return 2;}
U key(int c,int pos,int r,int a){
 if(c<1||c>22||pos<1||pos>250000000||r==a)throw runtime_error("locus");
 return (U(c)<<40)|(U(pos)<<4)|(r*4+a);
}
int number(const char*p){
 int n=0;if(!*p)throw runtime_error("blank integer");
 for(;*p;++p){if(*p<'0'||*p>'9'||n>250000000)throw runtime_error("number");n=10*n+*p-'0';}
 return n;
}
void split(char*line,char**v,int n){
 v[0]=line;int i=1;
 for(char*p=line;*p;p++)if(*p=='\t'){*p=0;if(i>=n)throw runtime_error("long row");v[i++]=p+1;}
 if(i!=n)throw runtime_error("short row");
}
void build(int chr,const string& pre){
 ofstream file(pre+".bin",ios::binary),log(pre+".panel.tsv");require(file&&log,"build outputs");
 unsigned long n=0,dup=0,conf=0,unique=0,loci=0,multi=0;int prev=0;
 map<U,Marker> g;
 auto flush=[&](){
   if(g.empty())return;
   loci++;multi+=g.size()>1;
   for(auto &x:g){file.write((char*)&x.second,sizeof(Marker));unique++;}
   g.clear();
 };
 char buf[512];char* v[7];
 while(cin.getline(buf,sizeof buf)){
   split(buf,v,7);
   int c=number(v[0]),p=number(v[1]),an=number(v[5]),ac=number(v[4]);
   if(c!=chr||p<prev||an!=5008||ac<0||ac>an||strlen(v[2])!=1||strlen(v[3])!=1)
       throw runtime_error("unexpected BCF build or denominator at "+to_string(c)+":"+to_string(p)+" AN="+to_string(an));
   if(p!=prev)flush();
   prev=p;n++;
   char* tail=nullptr;double e=strtod(v[6],&tail);
   if(tail==v[6]||*tail||!isfinite(e)||e<0||e>1)throw runtime_error("invalid EAS_AF");
   int ec=int(llround(e*1e9));
   if(fabs(e-ec/1e9)>1e-11)throw runtime_error("EAS precision");
   U k=key(c,p,b(*v[2]),b(*v[3]));
   auto x=g.emplace(k,Marker{k,ac,ec});
   if(!x.second){
     dup++;auto &m=x.first->second;
     if(m.ac!=ac||m.eas!=ec){m.ac=m.eas=-1;conf++;}
   }
 }
 require(cin.eof()&&n>0,"failed BCF stream");
 flush();file.close();
 log<<chr<<'\t'<<n<<'\t'<<unique<<'\t'<<loci<<'\t'<<multi<<'\t'<<dup<<'\t'<<conf<<'\n';log.close();
 require(file&&log,"panel write");
}

struct Bin{long n[2]={};double s[2]={};};
void counts(const string &name,const string &fn,const string &pre){
 gzFile f=gzopen(fn.c_str(),"rb");require(f!=nullptr,"count open");gzbuffer(f,1<<18);
 char row[512],*v[8];
 require(gzgets(f,row,sizeof row)&&string(row)=="CHR\tPOS\tREF\tALT\tDP\tREF_COUNT\tALT_COUNT\tORIGINAL_ALT_COUNT\n","header");
 ofstream out(pre+".freq.tsv"),qc(pre+".freq_qc.tsv"),eff(pre+".effective.tsv");
 out<<setprecision(17)<<"id\tref\tchr\tcode\tD\tDsum\tT\tTsum\n";
 eff<<"id\tchr\tloci\tref_alt_depth\tcovered\n";
 ifstream panel("panel.bin",ios::binary);
 require(panel&&out&&qc&&eff,"I/O");
 map<int,Bin> bins[2];int chr=0;
 long long rows=0,repeats=0,n[2]={},excluded[2]={},covered=0,ev=0,cv=0,loci=0;
 double sums[2]={},excluded_sum[2]={};
 auto flush=[&](){
    if(!chr)return;
    eff<<name<<'\t'<<chr<<'\t'<<loci<<'\t'<<ev<<'\t'<<cv<<'\n';
    loci=ev=cv=0;
    for(int z=0;z<2;z++){
       for(const auto& it:bins[z]){const auto &d=it.second;
          out<<name<<'\t'<<(z?"EAS":"global")<<'\t'<<chr<<'\t'<<it.first<<'\t'<<d.n[0]<<'\t'<<d.s[0]<<'\t'<<d.n[1]<<'\t'<<d.s[1]<<'\n';}
       bins[z].clear();
    }
 };
 Marker m;bool more=bool(panel.read((char*)&m,sizeof m));
 U prev=0;int seen=0,prevdr=0,prevr=-1;
 Marker keys[16]={};int mask=0;
 int lastdepth[16]={};
 while(gzgets(f,row,sizeof row)){
   split(row,v,8);rows++;
   int c=number(v[0]),p=number(v[1]),r=b(*v[2]),a=b(*v[3]),dr=number(v[5]),da=number(v[6]);
   U k=key(c,p,r,a),pos=k>>4;int i=k&15;
   if(pos!=prev){
     if(pos<prev)throw runtime_error("sort");
     if(chr!=c){flush();require(chr+1==c,"missing chromosome");chr=c;}
     while(more&&(m.key>>4)<pos)more=bool(panel.read((char*)&m,sizeof m));
     seen=mask=0;
     while(more&&(m.key>>4)==pos){keys[m.key&15]=m;mask|=1<<(m.key&15);more=bool(panel.read((char*)&m,sizeof m));}
     prev=pos;prevr=r;prevdr=dr;loci++;ev+=dr;cv+=(dr>0);
   }
   if(prevdr!=dr||prevr!=r||!(mask&(1<<i)))throw runtime_error("key/REF mismatch");
   if(seen&(1<<i)){require(lastdepth[i]==da,"inconsistent repeat");repeats++;continue;}
   lastdepth[i]=da;
   if(da&&dr==0&&!(seen&(1<<16))){cv++;seen|=1<<16;}
   ev+=da;seen|=1<<i;covered+=dr+da>0;
   int z=cl(r,a);
   if(z==2||dr+da<3)continue;
   double frac=double(da)/(dr+da);
   n[z]++;sums[z]+=frac;
   if(keys[i].ac<0){excluded[z]++;excluded_sum[z]+=frac;continue;}
   for(int j=0;j<2;j++){auto &d=bins[j][j?keys[i].eas:keys[i].ac];d.n[z]++;d.s[z]+=frac;}
 }
 require(chr==22&&gzeof(f)&&gzclose(f)==Z_OK,"truncated");flush();
 qc<<"id\trows\tduplicates\tcovered\tD\tDsum\tT\tTsum\tD_excluded\tDsum_excluded\tT_excluded\tTsum_excluded\n"<<setprecision(17);
 qc<<name<<'\t'<<rows<<'\t'<<repeats<<'\t'<<covered<<'\t'<<n[0]<<'\t'<<sums[0]<<'\t'<<n[1]<<'\t'<<sums[1]<<'\t'<<excluded[0]<<'\t'<<excluded_sum[0]<<'\t'<<excluded[1]<<'\t'<<excluded_sum[1]<<'\n';
 out.close();qc.close();eff.close();require(out&&qc&&eff,"write failed");
}
int main(int argc,char**argv)try{
 ios::sync_with_stdio(false);cin.tie(nullptr);
 if(argc==4&&string(argv[1])=="build")build(number(argv[2]),argv[3]);
 else if(argc==5&&string(argv[1])=="counts")counts(argv[2],argv[3],argv[4]);
 else throw runtime_error("mode");
 return 0;
}catch(const exception& e){cerr<<e.what()<<endl;return 1;}
