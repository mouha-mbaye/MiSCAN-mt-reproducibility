// Upper bound for the C1-P predicate on both strands of the whole circular rCRS.
// score = 100(5M - 4T) + aP. Every C1-P path scores >=100a.
// Smith-Waterman with linear gap runs (upper-bound objective, not S32).
#include <algorithm>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <array>
using std::string;

struct Record { string id, seq; };
std::vector<Record> read_fasta(const char *path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error(path);
    std::vector<Record> result;
    string line;
    while (std::getline(file,line)) {
        if (!line.empty() && line[0]=='>') result.push_back({line.substr(1,line.find_first_of(" \t",1)-1),""});
        else if (!line.empty()) result.back().seq+=line;
    }
    return result;
}
bool dna(char c) { return c=='A'||c=='C'||c=='G'||c=='T'; }
string rc(string s) {
    std::reverse(s.begin(),s.end());
    for (auto &c:s) c=c=='A'?'T':c=='C'?'G':c=='T'?'A':c=='G'?'C':'N';
    return s;
}
int sw(const string &que,const string &target,int bonus,int match=100,int cost=400) {
    std::vector<int> prev(target.size()+1), cur(target.size()+1);
    int high=0;
    std::array<int,256> subs;
    for (char q:que) {
        for (char s:string("ACGTN")) subs[(unsigned char)s]=(dna(q)&&dna(s))?
            ((q==s?match:-cost)+bonus):-cost;
        for (size_t j=1;j<=target.size();++j) {
            int v=std::max({0, prev[j-1]+subs[(unsigned char)target[j-1]], prev[j]-cost, cur[j-1]-cost});
            cur[j]=v;
            high=std::max(high,v);
        }
        prev.swap(cur);
    }
    return high;
}
int main(int argc,char **argv) {
    if (argc!=3 && argc!=4) return 2;
    auto q=read_fasta(argv[1]), mt=read_fasta(argv[2]);
    if(mt.size()!=1 || mt[0].seq.size()!=33138) return 3;
    const auto &f=mt[0].seq;
    for (char c:f) if (!dna(c) && c!='N') return 4;
    string r=rc(f);
    if (argc==4 && string(argv[3])=="--preference-bound") {
        // An alignment with I>=b/100 and P>=100 has 100M-bT+aP >= 100a.
        std::vector<std::array<int,4>> result(q.size());
        #pragma omp parallel for schedule(dynamic)
        for (size_t i=0;i<q.size();++i) {
            for (int b:{93,98}) {
                for (int a:{5,10,15,25}) {
                    int plus=sw(q[i].seq,f,a,100-b,b),minus=sw(q[i].seq,r,a,100-b,b);
                    result[i]={b,a,plus,minus};
                    if(std::max(plus,minus)<100*a) break;
                }
                if(std::max(result[i][2],result[i][3])<100*result[i][1]) break;
            }
        }
        std::cout<<"query\tb\ta\tmax_plus\tmax_minus\tminimum_high_identity\n";
        for(size_t i=0;i<q.size();++i) {
            const auto &x=result[i];
            std::cout<<q[i].id<<'\t'<<x[0]<<'\t'<<x[1]<<'\t'<<x[2]<<'\t'<<x[3]<<'\t'<<100*x[1]<<'\n';
        }
        return 0;
    }
    if (argc==4) {
        if (string(argv[3])!="--tile") return 5;
        // A C1-P path consumes at most T<=floor(5L/4) target bases. The
        // consecutive start tiles and their right extensions cover all such paths.
        constexpr size_t step=128, size=16569;
        std::vector<std::vector<std::array<int,6>>> result(q.size());
        #pragma omp parallel for schedule(dynamic)
        for(size_t index=0;index<q.size();++index) {
            const string &seq=q[index].seq;
            for(int strand=0;strand<2;++strand) for(size_t lo=0;lo<size;lo+=step) {
                size_t hi=std::min(lo+step,size)+5*seq.size()/4;
                string tile=(strand==0?f:r).substr(lo,hi-lo);
                int winner=0, maximum=0;
                for(int a:{100,60,140,35,200,20,250}) {
                    maximum=sw(seq,tile,a);
                    if(maximum<100*a) { winner=a; break; }
                }
                result[index].push_back({strand,int(lo),int(hi),winner,maximum,100*winner});
            }
        }
        std::cout<<"query\tstrand_index\tstart0\tend0\ta\tmax_score\tminimum_qualified\n";
        for(size_t i=0;i<q.size();++i)
            for(const auto &z:result[i]) {
                std::cout<<q[i].id;
                for(int v:z) std::cout<<'\t'<<v;
                std::cout<<'\n';
            }
        return 0;
    }
    std::vector<std::vector<std::array<int,4>>> output(q.size());
    #pragma omp parallel for schedule(dynamic)
    for (size_t i=0;i<q.size();++i) {
        for (int a: {100,60,140,200}) {
            auto plus=sw(q[i].seq,f,a),minus=sw(q[i].seq,r,a);
            output[i].push_back({a,plus,minus,100*a});
            if (std::max(plus,minus)<100*a) break;
        }
    }
    std::cout<<"query\ta\tmax_plus\tmax_minus\tminimum_qualified\n";
    for (size_t i=0;i<q.size();++i)
        for (const auto &x:output[i])
            std::cout<<q[i].id<<'\t'<<x[0]<<'\t'<<x[1]<<'\t'<<x[2]<<'\t'<<x[3]<<'\n';
}
