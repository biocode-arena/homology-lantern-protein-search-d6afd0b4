#pragma once
#include <filesystem>
#include <unordered_map>
struct Results{std::vector<std::vector<Hit>> hits;uint64_t residues=0,sequences=0;};
static double length_cost(int n){static const double factor=envdouble("LANTERN_LENGTH",1);return factor*std::log(std::max(20,n)/180.)/.267;}
static double include_cut(const Seq&q,uint64_t residues){
 double base=envdouble("LANTERN_INCLUDE",80);double e=envdouble("LANTERN_INCLUDE_E",.01);
 if(envint("LANTERN_ADAPT_INCLUDE",1)&&residues>10000000)base=std::max(base,std::log(.041*std::max(1.0,double(q.s.size()))*residues/e)/.267);
 return base;
}
struct ScoreTransform {
 double scale=1,offset=0;
 double operator()(double score)const{return scale*score+offset;}
};
static ScoreTransform fit_scores(const std::vector<double>&scores,const Seq&q){
 std::vector<double>v;for(double x:scores)if(x>-1e5)v.push_back(x);
 if(v.size()<100)return {};
 std::sort(v.begin(),v.end());
 double a=v[v.size()/4],b=v[v.size()*3/4],med=v[v.size()/2];
 double empirical=1.572533/std::max(2.0,b-a);
 double lam=.5*.267+.5*std::clamp(empirical,.15,.40);
 double mu=med-.366513/lam;
 double ref=std::log(.041*std::max(20.0,double(q.s.size()))*180.)/.267;
 return {lam/.267,ref-mu*lam/.267};
}
static void normalize_scores(std::vector<double>&scores,const Seq&q){
 ScoreTransform f=fit_scores(scores,q);for(double&x:scores)if(x>-1e5)x=f(x);
}
static std::vector<ScoreTransform> calibrate_profiles(const std::vector<Seq>&qs,const std::vector<Profile>&prof,const std::vector<Seq>&sample,const std::vector<uint8_t>&active){
 std::vector<int>order(sample.size());std::iota(order.begin(),order.end(),0);
 std::sort(order.begin(),order.end(),[&](int a,int b){return sample[a].s.size()<sample[b].s.size();});
 auto packs=pack_all(sample,order);std::vector<ScoreTransform>stats(qs.size());std::vector<double>cost(sample.size());for(size_t t=0;t<sample.size();++t)cost[t]=length_cost(sample[t].s.size());
 #pragma omp parallel for schedule(dynamic)
 for(size_t qi=0;qi<qs.size();++qi){if(!active[qi])continue;std::vector<double>scores(sample.size());
  score_database(prof[qi],sample,packs,scores);for(size_t t=0;t<sample.size();++t)scores[t]-=cost[t];
  stats[qi]=fit_scores(scores,qs[qi]);
 }
 return stats;
}
// An unusually strong reversed-query match is evidence for order-independent
// composition or repeat similarity. This optional guard only reduces scores.
static std::vector<float> reverse_penalties(const Seq&q,const std::vector<Seq>&db,std::vector<int>ids){
 std::vector<float>penalty(db.size());if(ids.empty())return penalty;
 std::sort(ids.begin(),ids.end(),[&](int a,int b){return db[a].s.size()<db[b].s.size();});
 std::vector<TargetView>views;int tile=std::max(2048,int(q.s.size())*4),overlap=std::max(256,int(q.s.size())*2);
 for(int id:ids){int n=db[id].s.size();if(n<=tile)views.push_back({id,n,db[id].s.data()});else{for(int start=0;start<n;start+=tile-overlap){int len=std::min(tile,n-start);views.push_back({id,len,db[id].s.data()+start});if(start+len==n)break;}}}
 std::sort(views.begin(),views.end(),[](const TargetView&a,const TargetView&b){return a.len<b.len;});
 auto packs=pack_views(views);Profile rev=initial_profile(q);std::reverse(rev.row.begin(),rev.row.end());
 for(const auto&p:packs){alignas(64)int16_t scores[LANES];swpack(rev,p,scores);for(int a=0;a<LANES;++a)if(p.ids[a]>=0){int ti=p.ids[a];double score=scores[a]*.5;if(scores[a]>=32000)score=trace_sw(rev,db[ti],false).score*.5;double cutoff=std::log(.041*std::max(1.0,double(q.s.size()))*std::max(1.0,double(db[ti].s.size()))/envdouble("LANTERN_REVERSE_P",.01))/.267;penalty[ti]=std::max(double(penalty[ti]),std::max(0.0,score-cutoff));}}
 return penalty;
}
static Results search_small(const std::vector<Seq>&qs,std::vector<Seq>&db){
 Results result;result.hits.resize(qs.size());result.sequences=db.size();for(const auto&t:db)result.residues+=t.s.size();
 std::vector<double>lengthcost(db.size());for(size_t t=0;t<db.size();++t)lengthcost[t]=length_cost(db[t].s.size());
 std::vector<int>order(db.size());std::iota(order.begin(),order.end(),0);std::sort(order.begin(),order.end(),[&](int a,int b){return db[a].s.size()<db[b].s.size();});
 std::vector<int>db_query(db.size(),-1),query_db(qs.size(),-1);double reciprocal=0;
 if(qs.size()>=.9*db.size()){
  std::unordered_map<std::string,int>which;for(size_t i=0;i<qs.size();++i)which[qs[i].id]=i;
  size_t matched=0;for(size_t t=0;t<db.size();++t){auto f=which.find(db[t].id);if(f!=which.end()){db_query[t]=f->second;query_db[f->second]=t;++matched;}}
  if(matched>=.9*db.size())reciprocal=std::clamp(envdouble("LANTERN_RECIPROCAL",.75),0.0,1.0);
 }
 bool fast=envint("LANTERN_FAST",qs.size()>=1000)&&reciprocal>0;
 bool seeded=envint("LANTERN_SEEDED",0)||fast;auto packs=(!seeded||fast)?pack_all(db,order):AllPacks{};
 if(fast){default_masks=6;default_context=1;default_seedcut=6;default_seedloss=6;default_ungapped=40;}
 if(seeded&&!fast)reciprocal=0;
 std::vector<Seq>sample;if(fast){int n=std::min(int(db.size()),envint("LANTERN_SAMPLE",1024));for(int k=0;k<n;++k)sample.push_back(db[size_t(k)*db.size()/n]);}
 std::vector<Profile>profiles;for(const auto&q:qs)profiles.push_back(initial_profile(q));std::vector<uint8_t>active(qs.size(),1);
 std::vector<std::vector<float>>best(qs.size(),std::vector<float>(db.size(),-1e6));
 int rounds=envint("LANTERN_ROUNDS",4);double revweight=envdouble("LANTERN_REVERSE",0);bool comp_adjust=envint("LANTERN_COMP",0);double profile_penalty=envdouble("LANTERN_PENALTY",5);
 for(int round=0;round<=rounds;++round){
 bool fullpass=fast&&round==rounds&&envint("LANTERN_FAST_FINAL",1);
 std::vector<ScoreTransform>stats;if(fast&&!fullpass)stats=calibrate_profiles(qs,profiles,sample,active);
 std::vector<std::vector<std::pair<float,int>>>links(qs.size());
 if(fast&&round>0&&!fullpass){
  for(size_t q=0;q<qs.size();++q)if(query_db[q]>=0)for(size_t t=0;t<db.size();++t)if(best[q][t]>=70&&db_query[t]>=0&&int(t)!=query_db[q]){
   links[q].emplace_back(best[q][t],t);links[db_query[t]].emplace_back(best[q][t],query_db[q]);
  }
  for(auto&v:links){std::sort(v.begin(),v.end(),[](auto a,auto b){return a.second!=b.second?a.second<b.second:a.first>b.first;});v.erase(std::unique(v.begin(),v.end(),[](auto a,auto b){return a.second==b.second;}),v.end());std::sort(v.rbegin(),v.rend());if(v.size()>512)v.resize(512);}
 }
 std::vector<std::vector<Candidate>>candidates;if(seeded&&!fullpass){Seeds index(qs,profiles,active);candidates=index.candidates(qs,profiles,db);}
 std::vector<Profile>next=profiles;std::vector<uint8_t>nextactive(qs.size());int nactive=0;
 #pragma omp parallel for schedule(dynamic) reduction(+:nactive)
 for(size_t qi=0;qi<qs.size();++qi){if(!active[qi])continue;const auto&prof=profiles[qi];Profile rev=prof;if(revweight>0)std::reverse(rev.row.begin(),rev.row.end());
 AllPacks localpacks;if(seeded&&!fullpass){auto ids=filter_bands(prof,db,candidates[qi],envdouble("LANTERN_BANDCUT",40));
  if(fast&&round>0){std::vector<uint8_t>marked(db.size());for(int t:ids)marked[t]=1;for(auto x:links[qi])marked[x.second]=1;
   int nanchors=0;for(auto x:links[qi]){if(x.first<80||nanchors++>=32)break;for(auto y:links[db_query[x.second]])if(y.first>=75)marked[y.second]=1;}
   ids.clear();for(int t:order)if(marked[t])ids.push_back(t);
  }
  localpacks=pack_all(db,ids,false);
 }
 const auto&ap=seeded&&!fullpass?localpacks:packs;std::vector<double>curr(db.size(),-1e6);
 score_database(prof,db,ap,curr);std::vector<double>raw_scores=curr;std::vector<double>rc;if(revweight>0){rc.assign(db.size(),0);score_database(rev,db,ap,rc);}
 for(size_t t=0;t<db.size();++t)if(curr[t]>-1e5){double adj=comp_adjust?correction(qs[qi],db[t]):1;curr[t]=curr[t]*adj-lengthcost[t]-revweight*(revweight>0?rc[t]-30:0)-(round?profile_penalty:0);}
 if(fast&&!fullpass){
  for(double&v:curr)if(v>-1e5)v=stats[qi](v+(round?profile_penalty:0));
  int strong=0;for(size_t t=0;t<db.size();++t)strong+=curr[t]>=80&&int(t)!=query_db[qi];
  if(round==0&&strong<envint("LANTERN_DENSE_RESCUE",1)){
   score_database(prof,db,packs,curr);raw_scores=curr;for(size_t t=0;t<db.size();++t)curr[t]-=lengthcost[t];
   normalize_scores(curr,qs[qi]);
  }
 }else if(envint("LANTERN_NORMALIZE",1)&&(!seeded||fullpass))normalize_scores(curr,qs[qi]);
 double trial_penalty=envdouble("LANTERN_TRIALS",0)*std::log(1.+round)/.267;
 for(size_t ti=0;ti<db.size();++ti)best[qi][ti]=std::max(best[qi][ti],float(curr[ti]-trial_penalty));
 if(round<rounds&&envint("LANTERN_MEMBER_GUARD",0)){
  std::vector<int>ids;double cut=include_cut(qs[qi],result.residues);for(size_t t=0;t<db.size();++t)if(curr[t]>=cut)ids.push_back(t);
  auto penalty=reverse_penalties(qs[qi],db,std::move(ids));for(size_t t=0;t<db.size();++t)curr[t]-=penalty[t];
 }
 if(round<rounds){next[qi]=enrich_profile(qs[qi],prof,db,curr,include_cut(qs[qi],result.residues),&raw_scores);if(next[qi].row!=prof.row){nextactive[qi]=1;++nactive;}}
 }
 profiles=std::move(next);active=std::move(nextactive);std::cerr<<"Pass "<<round+1<<": "<<nactive<<" updated profiles\n";if(nactive==0)break;
 }
 if(const char*path=getenv("LANTERN_DUMP_MATRIX")){std::ofstream dump(path,std::ios::binary);uint32_t n=qs.size(),m=db.size();dump.write((const char*)&n,4);dump.write((const char*)&m,4);for(const auto&row:best)dump.write((const char*)row.data(),row.size()*sizeof(float));if(!dump)throw std::runtime_error("Cannot write diagnostic score matrix");}
 // Reciprocal profiles are already available when the query set covers the
 // database. Convert the reverse direction to the same target-length reference
 // before combining the two scores. Read the score matrix without modifying it.
 bool graph=reciprocal>0&&envint("LANTERN_GRAPH",1);
 std::vector<std::vector<float>>trusted;
 if(graph){
  trusted.assign(qs.size(),std::vector<float>(db.size(),-1e6));
  #pragma omp parallel for schedule(dynamic)
  for(size_t q=0;q<qs.size();++q)if(query_db[q]>=0){
   for(size_t t=0;t<db.size();++t)if(db_query[t]>=0)trusted[q][t]=.5*(best[q][t]+lengthcost[t]+best[db_query[t]][query_db[q]]+lengthcost[query_db[q]]);
  }
 }
 int minscore=envint("LANTERN_MIN",35);double guard=envdouble("LANTERN_GUARD",1);double coverage=envdouble("LANTERN_COVERAGE",0);
 double graph_min=envdouble("LANTERN_GRAPH_MIN",80),graph_delta=envdouble("LANTERN_GRAPH_DELTA",15),graph_cap=envdouble("LANTERN_GRAPH_CAP",35);
 int graph_anchors=std::clamp(envint("LANTERN_GRAPH_ANCHORS",32),1,128);
 #pragma omp parallel for schedule(dynamic)
 for(size_t qi=0;qi<qs.size();++qi){
  std::vector<double>scores(db.size());
  double reportcut=std::log(.041*std::max(1.0,double(qs[qi].s.size()))*result.residues/envdouble("LANTERN_EVALUE",1))/.267;
  for(size_t ti=0;ti<db.size();++ti){double value=best[qi][ti];
   if(reciprocal>0&&db_query[ti]>=0&&query_db[qi]>=0){double reverse=best[db_query[ti]][query_db[qi]]+lengthcost[query_db[qi]]-lengthcost[ti];if(reverse>-1e5&&value>-1e5)value=reciprocal*std::max(value,reverse)+(1-reciprocal)*std::min(value,reverse);else value=std::max(value,reverse);}
   scores[ti]=value;
  }
  if(graph&&query_db[qi]>=0){
   std::vector<std::pair<float,int>>anchors;
   for(size_t t=0;t<db.size();++t)if(int(t)!=query_db[qi]&&db_query[t]>=0&&db[t].s.size()>qs[qi].s.size()*.4&&db[t].s.size()<qs[qi].s.size()*2.5&&trusted[qi][t]>=graph_min)anchors.emplace_back(trusted[qi][t],t);
   std::sort(anchors.rbegin(),anchors.rend());if(anchors.size()>size_t(graph_anchors))anchors.resize(graph_anchors);
   std::vector<float>path(db.size());
   for(auto anchor:anchors){const auto&row=trusted[db_query[anchor.second]];
    for(size_t t=0;t<db.size();++t)if(int(t)!=anchor.second&&int(t)!=query_db[qi]&&scores[t]>=35){float value=std::min(anchor.first,row[t]);if(value>=graph_min)path[t]=std::max(path[t],value);}}
   for(size_t t=0;t<db.size();++t)scores[t]=std::max(scores[t],std::min(path[t]-graph_delta-lengthcost[t],scores[t]+graph_cap));
  }
  std::vector<int>guardids;if(guard>0)for(size_t t=0;t<db.size();++t)if(scores[t]>=reportcut)guardids.push_back(t);
  std::vector<float>penalty;if(guard>0)penalty=reverse_penalties(qs[qi],db,std::move(guardids));
  auto&hh=result.hits[qi];
  for(size_t ti=0;ti<db.size();++ti){double score=scores[ti]-(guard>0?guard*penalty[ti]:0);if(coverage>0&&score>=reportcut&&qs[qi].s.size()*db[ti].s.size()<=12000000){auto a=trace_sw(profiles[qi],db[ti]);score-=coverage*std::log(double(qs[qi].s.size())/std::max(size_t(1),a.pairs.size()));}if(score>=std::max(double(minscore),reportcut))hh.push_back({db[ti].id,score,0,(int)db[ti].s.size(),(int)ti});}
  trim(hh);
 }

 return result;
}
// Retain representatives across score ranges, rather than allowing numerous
// nearly identical high-scoring proteins to fill the profile member budget.
struct Member{Seq seq;double score;uint64_t hash=0;double raw=0;};
static uint64_t sequence_hash(const Seq&s){uint64_t h=1469598103934665603ULL;for(uint8_t c:s.s){h^=c+1;h*=1099511628211ULL;}return h;}
static void trim_members(std::vector<Member>&v,int limit,double cutoff){
 if(v.size()<=size_t(limit))return;
 std::array<std::vector<Member>,8>bins;
 for(auto&m:v){if(!m.hash)m.hash=sequence_hash(m.seq);int k=std::clamp(int(std::log2(std::max(1.0,m.score/cutoff))*2),0,7);bins[k].push_back(std::move(m));}
 for(auto&b:bins){std::sort(b.begin(),b.end(),[](const Member&a,const Member&b){return a.hash!=b.hash?a.hash<b.hash:(a.score!=b.score?a.score>b.score:a.seq.id<b.seq.id);});auto end=std::unique(b.begin(),b.end(),[](const Member&a,const Member&b){return a.hash==b.hash&&a.seq.s==b.seq.s;});b.erase(end,b.end());}
 v.clear();
 for(size_t j=0;v.size()<size_t(limit);++j){bool found=false;for(int k=7;k>=0&&v.size()<size_t(limit);--k)if(j<bins[k].size()){v.push_back(std::move(bins[k][j]));found=true;}if(!found)break;}
}

// Optional starting profiles from strong relationships among input queries.
// This stage reads sequences only and is independent of database annotations.
static void bootstrap_queries(const std::vector<Seq>&qs,std::vector<Profile>&profiles){
 int rounds=envint("LANTERN_BOOTSTRAP",qs.size()>=500?2:0);if(rounds<=0||qs.size()<2||qs.size()>10000)return;
 uint64_t residues=0;for(const auto&q:qs)residues+=q.s.size();if((long double)residues*residues>1e13)return;
 std::vector<int>order(qs.size());std::iota(order.begin(),order.end(),0);std::sort(order.begin(),order.end(),[&](int a,int b){return qs[a].s.size()<qs[b].s.size();});auto packs=pack_all(qs,order);std::vector<double>cost(qs.size());for(size_t t=0;t<qs.size();++t)cost[t]=length_cost(qs[t].s.size());
 for(int pass=0;pass<rounds;++pass){auto next=profiles;int count=0;
  #pragma omp parallel for schedule(dynamic) reduction(+:count)
  for(size_t q=0;q<qs.size();++q){std::vector<double>scores(qs.size());
   score_database(profiles[q],qs,packs,scores);auto raw_scores=scores;for(size_t t=0;t<qs.size();++t)scores[t]-=cost[t];
   normalize_scores(scores,qs[q]);std::vector<int>ids;for(size_t t=0;t<qs.size();++t)if(scores[t]>=80&&q!=t)ids.push_back(t);
   auto penalty=reverse_penalties(qs[q],qs,std::move(ids));for(size_t t=0;t<qs.size();++t)scores[t]-=penalty[t];
   next[q]=enrich_profile(qs[q],profiles[q],qs,scores,80,&raw_scores);count+=next[q].row!=profiles[q].row;
  }
  profiles=std::move(next);std::cerr<<"Query bootstrap "<<pass+1<<": "<<count<<" updated profiles\n";if(!count)break;
 }
}

static Results search_stream(const std::vector<Seq>&qs,const char*path){
 auto run_start=std::chrono::steady_clock::now();
 auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-run_start).count();};
 Results result;result.hits.resize(qs.size());std::vector<TopHits>tops(qs.size());
 std::vector<Profile>profiles;for(const auto&q:qs)profiles.push_back(initial_profile(q));
 bootstrap_queries(qs,profiles);
 std::vector<uint8_t>active(qs.size(),1);
 // Uniform reservoir sampling and an exact residue count need only bounded RAM.
 std::vector<Seq>sample;int sample_size=envint("LANTERN_SAMPLE",1024);
 {FastaReader pre(path);Seq target;uint64_t state=0x8d3a217cb5e9f407ULL;
  while(pre.read(target)){
   ++result.sequences;result.residues+=target.s.size();
   state^=state<<13;state^=state>>7;state^=state<<17;
   uint64_t slot=state%result.sequences;
   if(sample.size()<size_t(sample_size)||slot<uint64_t(sample_size)){
    Seq picked=target;
    if(picked.s.size()>2048){size_t begin=state%(picked.s.size()-2048+1);picked.s=std::vector<uint8_t>(target.s.begin()+begin,target.s.begin()+begin+2048);composition(picked);}
    if(sample.size()<size_t(sample_size))sample.push_back(std::move(picked));else sample[slot]=std::move(picked);
   }
  }
 }
 if(result.residues==0)throw std::runtime_error("Database contains no protein residues");
 bool normalize=envint("LANTERN_NORMALIZE",1);int rounds=envint("LANTERN_ROUNDS",4);double profile_penalty=envdouble("LANTERN_PENALTY",5);
 int membercap=envint("LANTERN_MSA",128)*2;
 default_masks=6;default_context=1;default_seedcut=6;default_seedloss=10;
 double budget=envdouble("LANTERN_SECONDS",result.sequences<10000000?6600:80000);
 double guard=envdouble("LANTERN_GUARD",1);
 for(int round=0;round<=rounds;++round){
  if(elapsed()>budget){std::cerr<<"Search time budget reached before another pass; returning completed hits\n";break;}
  double trial_penalty=envdouble("LANTERN_TRIALS",0)*std::log(1.+round)/.267;
  double pass_start=elapsed();int active_count=std::accumulate(active.begin(),active.end(),0);
  std::vector<ScoreTransform>stats(qs.size());
  if(normalize)stats=calibrate_profiles(qs,profiles,sample,active);
  std::vector<double>reportcut(qs.size());std::vector<int>ungapped_cut(qs.size());
  for(size_t q=0;q<qs.size();++q){
   reportcut[q]=std::log(.041*std::max(1.0,double(qs[q].s.size()))*result.residues/envdouble("LANTERN_EVALUE",1))/.267;
   double rawcut=(reportcut[q]-stats[q].offset)/stats[q].scale;
   int automatic=std::clamp(int(std::lround(.45*rawcut)),26,48);
   ungapped_cut[q]=2*envint("LANTERN_UNGAPPED",automatic);
  }
  Seeds index(qs,profiles,active);FastaReader reader(path);
  std::vector<std::vector<Member>>members(qs.size());uint64_t residues=0,nseq=0;bool interrupted=false;
  while(true){
   // Keep a margin for output even when the initial database scan is costly.
   if(elapsed()>budget){interrupted=true;break;}
   std::vector<Seq>db;uint64_t nr=0;Seq tmp;
   while(nr<uint64_t(envint("LANTERN_CHUNK",4000000))&&reader.read(tmp)){nr+=tmp.s.size();db.push_back(std::move(tmp));}
   if(db.empty())break;
   nseq+=db.size();residues+=nr;std::vector<double>lengthcost(db.size());for(size_t t=0;t<db.size();++t)lengthcost[t]=length_cost(db[t].s.size());
   auto candidates=index.candidates(qs,profiles,db,&ungapped_cut);
   #pragma omp parallel for schedule(dynamic)
   for(size_t qi=0;qi<qs.size();++qi){
    if(!active[qi])continue;
    auto&top=tops[qi];auto&mm=members[qi];const auto&prof=profiles[qi];
    double bandcut=envdouble("LANTERN_BANDCUT",std::max(40.0,(reportcut[qi]-stats[qi].offset)/stats[qi].scale-18));
    auto ids=filter_bands(prof,db,candidates[qi],bandcut);
    std::unordered_map<int,std::pair<int,int>>windows;
    auto packs=pack_seed_windows(db,ids,candidates[qi],qs[qi].s.size(),windows);
    double cut=include_cut(qs[qi],result.residues),keep=std::max(double(envint("LANTERN_MIN",35)),reportcut[qi]);
    keep=std::max(keep,top.worst_score());
    double needed=round<rounds?std::min(keep,cut):keep;
    struct Scored{int tid;double score,raw;};std::vector<Scored>values;
    for(const auto&p:packs){
     alignas(64)int16_t sc[LANES];swpack(prof,p,sc);
     for(int a=0;a<LANES;++a)if(p.ids[a]>=0){
      int ti=p.ids[a];double value=sc[a]*.5;
      if(sc[a]>=32000)value=trace_sw(prof,db[ti],false).score*.5;
      double raw=value;
      if(envint("LANTERN_COMP",0))value*=correction(qs[qi],db[ti]);
      value-=lengthcost[ti];
      if(normalize)value=stats[qi](value);else value-=(round?profile_penalty:0);
      value-=trial_penalty;
      if(value>=needed)values.push_back({ti,value,raw});
     }
    }
    std::vector<float>penalty;
    if(guard>0&&!values.empty()){std::vector<int>guardids;for(auto x:values)guardids.push_back(x.tid);penalty=reverse_penalties(qs[qi],db,std::move(guardids));}
    for(auto x:values){int ti=x.tid;double value=x.score-(guard>0?guard*penalty[ti]:0);
     if(value>=keep)top.add(db[ti].id,value,db[ti].s.size());
     if(round<rounds&&value>=cut&&db[ti].id!=qs[qi].id){
      Seq member=db[ti];auto w=windows.find(ti);
      if(w!=windows.end()){member.s=std::vector<uint8_t>(db[ti].s.begin()+w->second.first,db[ti].s.begin()+w->second.second);composition(member);}
      mm.push_back({std::move(member),value,0,x.raw});if(mm.size()>size_t(membercap*4))trim_members(mm,membercap,cut);
     }
    }
    trim_members(mm,membercap,cut);
   }
   std::cerr<<"Pass "<<round+1<<": processed "<<nseq<<" targets, "<<residues<<" residues\n";
  }
  if(interrupted){std::cerr<<"Search time budget reached; hits from completed blocks are retained\n";break;}
  if(round==rounds)break;
  int nactive=0;std::vector<Profile>next=profiles;std::vector<uint8_t>nextactive(qs.size());
  #pragma omp parallel for schedule(dynamic) reduction(+:nactive)
  for(size_t qi=0;qi<qs.size();++qi){
   if(!active[qi])continue;
   std::vector<Seq>db;std::vector<double>sc,raw_scores;
   for(auto&m:members[qi]){db.push_back(std::move(m.seq));sc.push_back(m.score);raw_scores.push_back(m.raw);}
   next[qi]=enrich_profile(qs[qi],profiles[qi],db,sc,include_cut(qs[qi],result.residues),&raw_scores);
   if(next[qi].row!=profiles[qi].row){nextactive[qi]=1;++nactive;}
  }
  profiles=std::move(next);active=std::move(nextactive);
  std::cerr<<"Pass "<<round+1<<": "<<nactive<<" updated profiles\n";
  if(!nactive)break;
  double forecast=(elapsed()-pass_start)*(.15+1.25*nactive/std::max(1,active_count));
  if(elapsed()+forecast>budget){std::cerr<<"Remaining time reserved for output; skipping another refinement\n";break;}
 }
 for(size_t q=0;q<qs.size();++q)result.hits[q]=std::move(tops[q].h);
 return result;
}
