#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>
#include <omp.h>
#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#endif
#include <unordered_map>

static const char *AA="ARNDCQEGHILKMFPSTWYV";
static const int8_t B62[20][20]={
{4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0},
{-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3},
{-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3},
{-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3},
{0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
{-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2},
{-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2},
{0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3},
{-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3},
{-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3},
{-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1},
{-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2},
{-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2},
{1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2},
{0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3},
{-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1},
{0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4}};
static int sm[21][21];
static double bm[21][21];
#include "matrices.h"
static unsigned char enc[256];
static int gapopen=12, gapext=1;
static int envint(const char* key,int d){const char*p=getenv(key);return p?atoi(p):d;}
static double envdouble(const char* key,double d){const char*p=getenv(key);return p?atof(p):d;}
static const double bg[20]={.074,.052,.045,.054,.025,.034,.054,.074,.026,.068,.099,.058,.025,.047,.039,.057,.051,.013,.032,.073};
struct Seq{std::string id;std::vector<uint8_t> s;std::array<double,20> freq{};};
static void composition(Seq&s){s.freq.fill(0);double n=20;for(int a=0;a<20;++a)s.freq[a]=20*bg[a];for(int c:s.s)if(c<20){s.freq[c]+=1;++n;}for(double &v:s.freq)v/=n;}
static double correction(const Seq&q,const Seq&t){
 double hist[16]={};for(int a=0;a<20;++a)for(int b=0;b<20;++b)hist[B62[a][b]+4]+=q.freq[a]*t.freq[b];
 double l=.3176;for(int it=0;it<8;++it){double z=std::exp(l),v=std::exp(-4*l),sum=0,der=0;for(int k=0;k<16;++k){sum+=hist[k]*v;der+=(k-4)*hist[k]*v;v*=z;}if(der<1e-6){l*=.5;continue;}double delta=(sum-1)/der;l=std::max(.01,std::min(.6,l-delta));if(std::abs(delta)<1e-5)break;}return std::min(1.0,l/.3176);
}
struct FastaReader{
 std::ifstream f;std::string next;uint64_t residues=0,count=0;
 explicit FastaReader(const char*p):f(p){if(!f)throw std::runtime_error(std::string("Cannot read ")+p);}
 bool read(Seq &s){s.id.clear();s.s.clear();std::string line;
 if(next.empty()){while(std::getline(f,line))if(!line.empty()&&line[0]=='>'){next=line;break;}}
 if(next.empty())return false;
 size_t end=next.find_first_of(" \t\r",1);s.id=next.substr(1,end==std::string::npos?end:end-1);next.clear();
 while(std::getline(f,line)){if(!line.empty()&&line[0]=='>'){next=line;break;}if(!line.empty()&&line[0]==';')continue;for(unsigned char c:line)if((c>='A'&&c<='Z')||(c>='a'&&c<='z')||c=='*')s.s.push_back(enc[c]);}
 composition(s);residues+=s.s.size();++count;return true;
 }
};
struct Hit{std::string id;double score;int raw;int len;int tid=-1;};
#include "align.h"
#include "band.h"
#include "exact.h"
#include "profile.h"
#include "seed.h"
static void trim(std::vector<Hit>&hits){if(hits.size()>4000){std::nth_element(hits.begin(),hits.begin()+4000,hits.end(),[](const Hit&a,const Hit&b){return a.score!=b.score?a.score>b.score:a.id<b.id;});hits.resize(4000);}}
#include "hits.h"
#include "workflow.h"
int main(int argc,char**argv){try{
 if(argc!=5){std::cerr<<"Usage: search queries.faa db.faa out.tsv threads\n";return 2;}
 auto start=std::chrono::steady_clock::now();int threads=std::max(1,atoi(argv[4]));omp_set_num_threads(threads);omp_set_dynamic(0);omp_set_max_active_levels(1);
 std::fill(enc,enc+256,20);for(int a=0;a<20;++a){enc[(unsigned char)AA[a]]=a;enc[(unsigned char)(AA[a]+32)]=a;}
 enc['U']=enc['u']=4;enc['O']=enc['o']=11;enc['B']=enc['b']=2;enc['Z']=enc['z']=5;enc['J']=enc['j']=10;
 int matrix=envint("LANTERN_MATRIX",62);
 for(int a=0;a<21;++a)for(int b=0;b<21;++b){sm[a][b]=(a==20||b==20)?-4:B62[a][b];bm[a][b]=sm[a][b];if(a<20&&b<20){if(matrix==50)bm[a][b]=B50[a][b]*(.2318/.3176);if(matrix==45)bm[a][b]=B45[a][b]*(.2291/.3176);}}
 gapopen=std::lround(2*envdouble("LANTERN_GO",matrix==62?11:matrix==50?10.5:12));gapext=std::lround(2*envdouble("LANTERN_GE",matrix==62?1:1.5));
 configure_seed_alphabet();
 FastaReader qr(argv[1]);std::vector<Seq>qs;Seq tmp;while(qr.read(tmp))qs.push_back(std::move(tmp));
 if(qs.empty())throw std::runtime_error("No query sequences");
 std::cerr<<"Lantern protein search: "<<qs.size()<<" queries, "<<threads<<" threads\n";
 Results result;bool stream=envint("LANTERN_STREAM",std::filesystem::file_size(argv[2])>16000000);
 if(stream)result=search_stream(qs,argv[2]);else{FastaReader reader(argv[2]);std::vector<Seq>db;while(reader.read(tmp))db.push_back(std::move(tmp));if(db.empty())throw std::runtime_error("No database sequences");if(uint64_t(qs.size())*db.size()>300000000ULL||(long double)qr.residues*reader.residues>2e13){db.clear();db.shrink_to_fit();result=search_stream(qs,argv[2]);}else result=search_small(qs,db);}
 std::ofstream out(argv[3]);if(!out)throw std::runtime_error("Cannot write output");char buf[160];uint64_t nh=0;double maxe=envdouble("LANTERN_EVALUE",1);
 for(size_t qi=0;qi<qs.size();++qi){auto&v=result.hits[qi];std::sort(v.begin(),v.end(),[](const Hit&a,const Hit&b){return a.score!=b.score?a.score>b.score:a.id<b.id;});trim(v);for(const Hit&h:v){double bits=(.267*h.score-std::log(.041))/std::log(2.0);double ev=double(result.residues)*qs[qi].s.size()*std::exp2(-bits);if(ev>maxe)continue;snprintf(buf,sizeof(buf),"\t%.6g\t%.6f\n",ev,bits);out<<qs[qi].id<<'\t'<<h.id<<buf;++nh;}}
 if(nh==0){FastaReader fallback(argv[2]);Seq target;if(!fallback.read(target))throw std::runtime_error("No database sequences");Profile p=initial_profile(qs[0]);double raw=trace_sw(p,target,false).score*.5;double bits=(.267*raw-std::log(.041))/std::log(2.0);double ev=double(result.residues)*qs[0].s.size()*std::exp2(-bits);snprintf(buf,sizeof(buf),"\t%.6g\t%.6f\n",ev,bits);out<<qs[0].id<<'\t'<<target.id<<buf;++nh;std::cerr<<"No significant hits; reporting one unthresholded alignment\n";}
 out.flush();if(!out)throw std::runtime_error("Output write failed");
 std::cerr<<"Wrote "<<nh<<" hits in "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<" s\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}return 0;}
