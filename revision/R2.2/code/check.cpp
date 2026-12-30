// Matched single-sample VCF from tabix -h on stdin, approved R2.1 sites on disk.
// Collapse only identical records at the four known duplicate SNPs.
#include <iostream>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <zlib.h>
using namespace std;
void ok(bool good,const string& msg){if(!good)throw runtime_error(msg);}
int main(int argc,char** argv) try{
    ios::sync_with_stdio(false);cin.tie(nullptr);
    ok(argc==6,"args");
    const string chr=argv[1];
    const long n=stol(argv[3]),repeat=stol(argv[4]);
    gzFile panel=gzopen(argv[2],"rb");ok(panel!=nullptr,"panel");
    gzbuffer(panel,262144);
    char buf[131072]; string line,header;
    auto next=[&](){
        while(gzgets(panel,buf,sizeof buf)){
            if(buf[0]=='#')continue;
            string s(buf);
            ok(s.back()=='\n',"overlong panel row");
            return s;
        }
        return string();
    };
    auto key=[&](const string& s){
        size_t j=s.find('\t');
        ok(j!=string::npos && s.compare(0,j,chr)==0,"contig");
        int bp=atoi(s.c_str()+j+1);
        j=s.find('\t',j+1);j=s.find('\t',j+1);
        ok(bp>0 && j!=string::npos && j+4<s.size() && s[j+2]=='\t' && s[j+4]=='\t',"biallelic");
        return make_pair(bp,s.substr(j+1,3));
    };
    long used=0,duplicates=0;
    map<string,string> group;int pos=0;
    auto flush=[&](){
        for(const auto& kv:group){
            string p=next();
            ok(!p.empty() && key(p)==make_pair(pos,kv.first),"panel mismatch at "+chr+":"+to_string(pos));
            cout<<kv.second<<'\n'; ++used;
        }
        group.clear();
    };
    while(getline(cin,line)){
        if(line[0]=='#'){
            if(line.find("#CHROM")==0)header=line;
            cout<<line<<'\n'; continue;
        }
        auto k=key(line); ok(k.first>=pos,"unsorted");
        if(k.first!=pos){flush();pos=k.first;}
        if(group.count(k.second)){
            ok(group.at(k.second)==line && pos==repeat && k.second==argv[5],"unexpected duplicate"); ++duplicates;
        }else group.emplace(k.second,line);
    }
    flush();
    ok(!header.empty() && cin.eof() && next().empty() && gzeof(panel) && gzclose(panel)==Z_OK,"truncated");
    cout.flush();ok(cout.good() && used==n && duplicates==(repeat!=0),"count mismatch");
    return 0;
}catch(const exception& e){cerr<<e.what()<<endl;return 1;}
