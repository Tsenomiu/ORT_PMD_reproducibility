// Coordinate merge for ORT. Input 0 is the panel, then a comparator and ten targets per person.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
void check(bool ok,const string& msg){ if(!ok) throw runtime_error(msg); }
constexpr int width=11, stride=width+1, N=1+2*width;
struct Row {
    string line, key;
    int pos=0;
    bool eligible=false;
    void parse(int c,bool panel){
        size_t p=line.find('\t');
        check(p!=string::npos && stoi(line.substr(0,p))==c,"wrong chromosome");
        pos=atoi(line.c_str()+p+1);
        for(int j=0;j<2;++j) p=line.find('\t',p+1);
        check(p!=string::npos && p+4<line.size() && line[p+2]=='\t' && line[p+4]=='\t',"not biallelic SNP");
        key=line.substr(p+1,3);
        check(string("ACGT").find(key[0])!=string::npos && string("ACGT").find(key[2])!=string::npos && key[0]!=key[2],"invalid allele");
        if(panel){
            p=line.find("\tAF=");
            if(p==string::npos) p=line.find(";AF=");
            check(p!=string::npos,"missing panel AF");
            char* end=nullptr;
            const char* start=line.c_str()+p+4;
            double f=strtod(start,&end);
            check(end!=start && (*end==';'||*end=='\t'||!*end) && f>=0 && f<=1,"invalid AF");
            eligible=(f>0 && f<1);
        }
    }
};
struct Source {
    ifstream in;
    long rows=0, unique=0, repeated=0;
    int last=0;
    string header;
    Row row;
    bool active=false;
    void advance(int c,bool panel){
        if((active=bool(getline(in,row.line)))){
            row.parse(c,panel);
            check(row.pos>=last && row.pos>0,"unsorted VCF");
            last=row.pos;
            ++rows;
        }else check(in.eof() && !in.bad(),"truncated file");
    }
};
string signature(const string& s,bool panel){
    if(panel){
        auto a=s.find("\tAF=");
        if(a==string::npos) a=s.find(";AF=");
        return s.substr(a+4,s.find_first_of(";\t",a+4)-(a+4));
    }
    size_t p=0;
    for(int n=0;n<8;++n){ p=s.find('\t',p);check(p!=string::npos,"short study record");++p; }
    // Stronger than comparing called GT alone: preserve FORMAT and all sample fields.
    return s.substr(p);
}
struct Key {
    array<int,N> n{};
    array<string,N> line;
    array<bool,N> conflict{};
    bool eligible=false;
};
int main(int argc,char** argv) try{
    check(argc==2,"expected chromosome");
    int c=stoi(argv[1]);
    array<Source,N> src;
    array<ofstream,N+1> dest;
    ofstream audit("exceptions.tsv"),stats("stats.tsv"),dataset("datasets.tsv");
    audit.exceptions(ios::failbit|ios::badbit);
    stats.exceptions(ios::failbit|ios::badbit);
    dataset.exceptions(ios::failbit|ios::badbit);
    for(int j=0;j<N;++j){
        auto& f=src[j];
        f.in.open("raw"+to_string(j)+".vcf");
        check(f.in.good(),"opening input "+to_string(j));
        while(f.in.peek()=='#'){
            string h; getline(f.in,h);f.header+=h+'\n';
        }
        check(f.header.find("#CHROM\tPOS\tID\tREF\tALT")!=string::npos,"missing header");
        f.advance(c,j==0);
    }
    for(int j=0;j<N+1;++j){
        dest[j].exceptions(ios::failbit|ios::badbit);
        dest[j].open("common"+to_string(j)+".vcf");
        int source=j%stride==0 ? 0 : (j>stride ? j-1:j);
        dest[j]<<src[source].header;
    }
    long shared[2]={},eligible[2]={},absent[2]={},conflicts[2]={},dups[2]={};
    long union_size=0;
    while(true){
        int bp=2147483647;
        for(auto& f:src) if(f.active) bp=min(bp,f.row.pos);
        if(bp==2147483647) break;
        map<string,Key> group;
        for(int j=0;j<N;++j){
            auto& f=src[j];
            while(f.active && f.row.pos==bp){
                auto& z=group[f.row.key];
                if(++z.n[j]==1){
                    ++f.unique;
                    if(j==0) z.eligible=f.row.eligible;
                    z.line[j]=move(f.row.line);
                }else{
                    ++f.repeated;
                    if(signature(z.line[j],j==0)!=signature(f.row.line,j==0))z.conflict[j]=true;
                }
                f.advance(c,j==0);
            }
        }
        for(auto& kv:group){
            Key& z=kv.second;
            ++union_size;
            bool note=false;
            for(int j=0;j<N;++j) if(z.n[j]!=1)note=true;
            if(note){
                audit<<c<<'\t'<<bp<<'\t'<<kv.first<<'\t'<<(z.n[0]?int(z.eligible):-1);
                for(int j=0;j<N;++j) audit<<'\t'<<z.n[j];
                audit<<'\t';
                for(int j=0;j<N;++j) if(z.conflict[j]) audit<<j<<',';
                audit<<'\n';
            }
            for(int i=0;i<2;++i){
                bool missing=!z.n[0], conflict=z.conflict[0], dup=z.n[0]>1;
                for(int j=i*width+1;j<=i*width+width;++j){
                    missing|=!z.n[j]; conflict|=z.conflict[j];dup|=z.n[j]>1;
                }
                if(missing){++absent[i];continue;}
                if(conflict){++conflicts[i];continue;}
                ++shared[i]; if(z.eligible)++eligible[i]; if(dup)++dups[i];
                dest[i*stride]<<z.line[0]<<'\n';
                for(int j=1;j<=width;++j) dest[i*stride+j]<<z.line[i*width+j]<<'\n';
            }
        }
    }
    for(auto& f:dest)f.close();
    for(int j=0;j<N;++j)dataset<<j<<'\t'<<src[j].rows<<'\t'<<src[j].unique<<'\t'<<src[j].repeated<<'\n';
    for(int i=0;i<2;++i){
        check(shared[i]+absent[i]+conflicts[i]==union_size,"key accounting");
        stats<<i<<'\t'<<union_size<<'\t'<<absent[i]<<'\t'<<conflicts[i]<<'\t'<<dups[i]<<'\t'<<shared[i]<<'\t'<<eligible[i]<<'\n';
    }
    audit.close();stats.close();dataset.close();
    return 0;
}catch(const exception& e){cerr<<e.what()<<'\n';return 1;}
