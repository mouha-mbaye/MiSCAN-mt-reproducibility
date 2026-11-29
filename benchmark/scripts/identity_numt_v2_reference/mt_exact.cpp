// Resolve only tiles too close for the linear bound. Coordinates in query and tile.
#include <algorithm>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using std::string;

std::unordered_map<string,string> read_fasta(const char *file) {
    std::ifstream stream(file);
    std::unordered_map<string,string> r;
    string id,line;
    while(std::getline(stream,line)) {
        if(line.empty()) continue;
        if(line[0]=='>') id=line.substr(1,line.find_first_of(" \t")-1);
        else r[id]+=line;
    }
    return r;
}
bool dna(char c) { return c=='A'||c=='C'||c=='G'||c=='T'; }
string rc(string s) {
    std::reverse(s.begin(),s.end());
    for(char &c:s) c=c=='A'?'T':c=='C'?'G':c=='T'?'A':c=='G'?'C':'N';
    return s;
}
struct Result { int best,q0,t0,t1; string q,t; };
Result exact(const string &q,const string &t) {
    // State k<100 records exact P; state 100 absorbs all P>=100.
    // Maximise 5M−4T. Local start is available from state zero everywhere.
    constexpr int kmax=100,kdim=kmax+1, bottom=-1000000;
    const int stride=kdim*(t.size()+1);
    std::vector<int> prev(stride,bottom), cur(stride,bottom);
    std::vector<char> trace(stride*(q.size()+1),0);
    for(size_t j=0;j<=t.size();++j) prev[j*kdim]=0;
    int best=bottom,ei=0,ej=0;
    for(size_t i=1;i<=q.size();++i) {
        cur[0]=0;
        for(size_t j=1;j<=t.size();++j) {
            int base=j*kdim;
            bool inc=dna(q[i-1])&&dna(t[j-1]);
            int delta=inc&&q[i-1]==t[j-1]?1:-4;
            cur[base]=0;
            for(int k=1;k<=100;++k) {
                int ans=prev[base-kdim+k-int(inc)]+delta;
                char via=inc?1:2;
                if(inc&&k==100&&prev[base-kdim+k]+delta>ans) {
                    ans=prev[base-kdim+k]+delta; via=2;
                }
                if(prev[base+k]-4>ans) { ans=prev[base+k]-4; via=3; }
                if(cur[base-kdim+k]-4>ans) { ans=cur[base-kdim+k]-4; via=4; }
                cur[base+k]=ans;
                trace[i*stride+base+k]=via;
            }
            if(cur[base+100]>best) { best=cur[base+100];ei=i;ej=j; }
        }
        prev.swap(cur);
    }
    if(best<0) return {best,0,0,0,"",""};
    int i=ei,j=ej,k=100;
    string a,b;
    while(k) {
        char v=trace[i*stride+j*kdim+k];
        if(v==1||v==2) { a+=q[--i];b+=t[--j];k-=v==1; }
        else if(v==3) { a+=q[--i];b+='-'; }
        else if(v==4) { a+='-';b+=t[--j]; }
        else throw std::runtime_error("invalid traceback");
    }
    std::reverse(a.begin(),a.end());
    std::reverse(b.begin(),b.end());
    return {best,i,j,ej,a,b};
}
int main(int argc,char **argv) {
    if(argc!=4) return 2;
    auto q=read_fasta(argv[1]), g=read_fasta(argv[2]);
    auto mt=g.at("NC_012920.1_circular2");
    auto r=rc(mt);
    std::ifstream tiles(argv[3]);
    string line;
    std::getline(tiles,line);
    struct Task {string id;int strand,lo,hi;};
    std::vector<Task> tasks;
    while(std::getline(tiles,line)) {
        std::istringstream s(line);
        Task t;
        int a,v,th;
        if(!(s>>t.id>>t.strand>>t.lo>>t.hi>>a>>v>>th))return 3;
        if(a==0) tasks.push_back(t);
    }
    std::vector<Result> out(tasks.size());
    #pragma omp parallel for schedule(dynamic)
    for(size_t j=0;j<tasks.size();++j) {
        const auto &t=tasks[j];
        out[j]=exact(q.at(t.id),(t.strand==0?mt:r).substr(t.lo,t.hi-t.lo));
    }
    std::cout<<"query\tstrand_index\tstart0\tend0\tmax_5M_minus_4T_P100\tq0\tt0\tt1\tqseq\ttseq\n";
    for(size_t j=0;j<tasks.size();++j) {
        auto t=tasks[j]; auto d=out[j];
        std::cout<<t.id<<'\t'<<t.strand<<'\t'<<t.lo<<'\t'<<t.hi<<'\t'<<d.best<<'\t'
                 <<d.q0<<'\t'<<t.lo+d.t0<<'\t'<<t.lo+d.t1<<'\t'<<d.q<<'\t'<<d.t<<'\n';
    }
}
