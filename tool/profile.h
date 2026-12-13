#pragma once
static Profile enrich_profile(const Seq&q,const Profile&current,const std::vector<Seq>&db,const std::vector<double>&scores,double include=-1,const std::vector<double>*raw_scores=nullptr){
 int m=q.s.size();std::vector<int>order;if(include<0)include=envdouble("LANTERN_INCLUDE",80);for(size_t i=0;i<db.size();++i)if(scores[i]>=include&&db[i].id!=q.id)order.push_back(i);
 std::sort(order.begin(),order.end(),[&](int a,int b){return scores[a]!=scores[b]?scores[a]>scores[b]:db[a].id<db[b].id;});
 int maxseq=envint("LANTERN_MSA",128);std::vector<std::vector<uint8_t>> msa;msa.push_back(q.s);
 for(int t:order){if((int)msa.size()>=maxseq)break;if(size_t(m)*db[t].s.size()>12000000)continue;
 Alignment a=trace_fast(current,db[t],raw_scores?std::lround(2*(*raw_scores)[t]):-1);if(a.pairs.size()<std::min(m,(int)db[t].s.size())*.5||a.pairs.size()<m*.35)continue;
 std::vector<uint8_t> row(m,20);int ident=0;for(auto x:a.pairs){row[x.first]=db[t].s[x.second];ident+=row[x.first]==q.s[x.first];}if(ident>a.pairs.size()*.98)continue;
 bool duplicate=false;for(const auto&prev:msa){int eq=0,ov=0;for(int i=0;i<m;++i)if(row[i]<20&&prev[i]<20){++ov;eq+=row[i]==prev[i];}if(ov>m*.5&&eq>ov*.9){duplicate=true;break;}}
 if(!duplicate)msa.push_back(std::move(row));
 }
 if(msa.size()<2)return current;
 int n=msa.size();std::vector<double>w(n);std::vector<std::array<int,20>> counts(m);
 for(int i=0;i<m;++i){auto&c=counts[i];c.fill(0);for(int k=0;k<n;++k)if(msa[k][i]<20)++c[msa[k][i]];int r=0;for(int x:c)r+=x>0;
 for(int k=0;k<n;++k)if(msa[k][i]<20)w[k]+=1./(r*c[msa[k][i]]);}
 double sw=std::accumulate(w.begin(),w.end(),0.0);for(double&v:w)v/=sw;
 double cond[20][20];for(int b=0;b<20;++b){double z=0;for(int a=0;a<20;++a){cond[b][a]=bg[a]*std::exp(.3176*bm[b][a]);z+=cond[b][a];}for(int a=0;a<20;++a)cond[b][a]/=z;}
 std::vector<std::array<double,20>>freq(m);double neff=0;for(int i=0;i<m;++i){auto&f=freq[i];f.fill(0);double z=0;for(int k=0;k<n;++k)if(msa[k][i]<20){f[msa[k][i]]+=w[k];z+=w[k];}double ent=0;if(z>0)for(double &v:f){v/=z;if(v>0)ent-=v*std::log(v);}neff+=std::exp(ent);}
 neff/=std::max(1,m);double alpha=envdouble("LANTERN_ALPHA",.5)*(neff-1),beta=envdouble("LANTERN_PSEUDO",2.0);
 Profile p;p.row.resize(m);p.enriched=true;double anchor=envdouble("LANTERN_ANCHOR",0);
 for(int i=0;i<m;++i){auto f=freq[i];if(q.s[i]<20){for(double&v:f)v*=1-anchor;f[q.s[i]]+=anchor;}
 for(int a=0;a<20;++a){double pseudo=0;for(int b=0;b<20;++b)pseudo+=f[b]*cond[b][a];double prob=(alpha*f[a]+beta*pseudo)/(alpha+beta);
 double x=std::log(std::max(1e-8,prob)/bg[a])/.3176;p.row[i][a]=std::max(-32,std::min(30,(int)std::lround(2*x)));}
 for(int a=20;a<32;++a)p.row[i][a]=-16;
 }return p;
}
