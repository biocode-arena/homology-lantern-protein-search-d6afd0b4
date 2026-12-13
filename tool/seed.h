#pragma once
struct Candidate{int tid,diag,ug;};
struct SeedPos{uint32_t q,pos;uint64_t context;};
static int RED=13;
static int default_masks=4,default_context=0,default_seedcut=12,default_ungapped=26,default_seedloss=6;
static uint8_t red[21]={0,1,2,3,4,2,3,5,6,7,8,1,8,9,10,11,11,12,9,7,255};
static void configure_seed_alphabet(){
 int a=envint("LANTERN_ALPHABET",13);
 if(a==11){RED=11;const uint8_t r[21]={0,1,2,3,4,2,3,5,6,7,7,1,7,8,9,10,10,8,8,7,255};std::copy(r,r+21,red);}
 if(a==10){RED=10;const uint8_t r[21]={0,1,2,2,3,2,2,4,5,6,6,1,6,7,8,9,9,7,7,6,255};std::copy(r,r+21,red);}
}
struct SeedTable{std::vector<int>mask;int span;uint64_t context_mask=0;std::vector<uint32_t>start;std::vector<SeedPos>pos;};
struct Seeds{
 std::vector<SeedTable> tables;
 explicit Seeds(const std::vector<Seq>&qs,const std::vector<Profile>&profiles,const std::vector<uint8_t>&active){
 auto started=std::chrono::steady_clock::now();int weight=envint("LANTERN_WEIGHT",6);weight=std::clamp(weight,5,7);int words=1;for(int a=0;a<weight;++a)words*=RED;
 const std::array<int,6> masks[]={{{0,1,2,3,4,5}},{{0,1,3,4,6,7}},{{0,2,4,5,7,9}},{{0,1,3,6,8,10}},{{0,2,3,5,8,9}},{{0,3,4,6,7,10}}};
 const std::array<int,5> masks5[]={{{0,1,2,3,4}},{{0,1,3,5,7}},{{0,2,4,6,9}},{{0,1,4,7,10}},{{0,2,3,6,8}},{{0,3,5,8,10}}};
 const std::array<int,7>masks7[]={{{0,1,2,3,4,5,6}},{{0,1,2,4,6,7,9}},{{0,1,3,5,7,9,11}},{{0,2,3,6,8,9,12}},{{0,1,4,5,7,10,12}},{{0,2,4,6,8,10,13}}};
 int nm=std::max(1,std::min(6,envint("LANTERN_SEEDS",default_masks)));tables.resize(nm);bool ancestral=envint("LANTERN_ANCESTRAL",0);int neighbors=envint("LANTERN_NEIGHBORS",1);int loss=envint("LANTERN_SEEDLOSS",default_seedloss);
 #pragma omp parallel for schedule(dynamic)
 for(int k=0;k<nm;++k){auto&tab=tables[k];if(weight==7)tab.mask.assign(masks7[k].begin(),masks7[k].end());else if(weight==6)tab.mask.assign(masks[k].begin(),masks[k].end());else tab.mask.assign(masks5[k].begin(),masks5[k].end());tab.span=tab.mask.back()+1;tab.start.assign(words+1,0);tab.context_mask=0x1111111111111111ULL;for(int a:tab.mask)tab.context_mask&=~(1ULL<<(4*(a+2)));
 auto enumerate=[&](auto emit){for(size_t qi=0;qi<qs.size();++qi){if(!active[qi])continue;const auto&q=qs[qi];const auto&p=profiles[qi];
 std::vector<std::array<int,2>> letter(q.s.size());for(size_t i=0;i<q.s.size();++i){int sc[RED];std::fill(sc,sc+RED,-100);for(int a=0;a<20;++a)sc[red[a]]=std::max(sc[red[a]],int(p.row[i][a]));int best=red[q.s[i]];if(best==255){letter[i]={-1,-1};continue;}if(p.enriched)best=std::max_element(sc,sc+RED)-sc;int second=-1;for(int r=0;r<RED;++r)if(r!=best&&(second<0||sc[r]>sc[second]))second=r;if(sc[second]<2||sc[best]-sc[second]>loss)second=-1;letter[i]={best,second};}
 for(int p0=0;p0+tab.span<=(int)q.s.size();++p0){int digs[7],key=0,types=0;bool valid=true;for(int a=0;a<weight;++a){int c=letter[p0+tab.mask[a]][0];if(c<0){valid=false;break;}digs[a]=c;types|=1<<c;key=key*RED+c;}if(!valid||__builtin_popcount((unsigned)types)<3)continue;uint64_t ctx=0;for(int a=0;a<16;++a){int pos=p0+a-2;int c=pos>=0&&pos<(int)letter.size()?letter[pos][0]:-1;ctx|=uint64_t(c>=0?c:15)<<(4*a);}emit(key,qi,p0,ctx);
 if(ancestral&&p.enriched){int original=0,distinct=0;bool valid_original=true;
  for(int a:tab.mask){int r=red[q.s[p0+a]];if(r>=RED){valid_original=false;break;}original=original*RED+r;distinct|=1<<r;}
  if(valid_original&&__builtin_popcount((unsigned)distinct)>=3){uint64_t original_context=0;for(int a=0;a<16;++a){int pos=p0+a-2;int r=pos>=0&&pos<(int)q.s.size()?red[q.s[pos]]:255;original_context|=uint64_t(r<RED?r:15)<<(4*a);}if(original!=key||original_context!=ctx)emit(original,qi,p0,original_context);}
 }
 if(neighbors){int place=1;for(int a=weight-1;a>=0;--a){int alt=letter[p0+tab.mask[a]][1];if(alt>=0)emit(key+(alt-digs[a])*place,qi,p0,ctx);place*=RED;}}
 }} };
 enumerate([&](int key,size_t,int,uint64_t){++tab.start[key+1];});for(int i=1;i<=words;++i)tab.start[i]+=tab.start[i-1];tab.pos.resize(tab.start.back());auto cursor=tab.start;
 enumerate([&](int key,size_t qi,int p,uint64_t ctx){tab.pos[cursor[key]++]={uint32_t(qi),uint32_t(p),ctx};});
 }
 uint64_t n=0;for(const auto&t:tables)n+=t.pos.size();std::cerr<<"Seed index: "<<tables.size()<<" masks, "<<n<<" positions in "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()<<" s\n";
 }
 std::vector<std::vector<Candidate>> candidates(const std::vector<Seq>&qs,const std::vector<Profile>&profiles,const std::vector<Seq>&db,const std::vector<int>*ungapped_cuts=nullptr)const{
 auto started=std::chrono::steady_clock::now();int ctxcut=envint("LANTERN_CONTEXT",default_context);int nt=omp_get_max_threads();std::vector<std::vector<std::pair<int,Candidate>>> pairs(nt);
 int cutoff=envint("LANTERN_UNGAPPED",default_ungapped)*2,seedcut=envint("LANTERN_SEEDCUT",default_seedcut)*2,xdrop=envint("LANTERN_XDROP",14)*2;
 #pragma omp parallel
 {
 auto&out=pairs[omp_get_thread_num()];std::vector<uint32_t>seen(qs.size()),lastseen(qs.size());std::vector<int>lastdiag(qs.size()),lastend(qs.size());std::vector<uint32_t>outindex(qs.size());
 #pragma omp for schedule(dynamic,32)
 for(size_t ti=0;ti<db.size();++ti){const auto&t=db[ti].s;std::vector<uint8_t>tr(t.size());for(size_t j=0;j<t.size();++j)tr[j]=red[t[j]];std::vector<uint64_t>context(t.size());uint64_t ctx=0;for(int a=0;a<16;++a){int pos=a-2;ctx|=uint64_t(pos>=0&&pos<(int)tr.size()&&tr[pos]<RED?tr[pos]:14)<<(4*a);}for(int j=0;j<(int)t.size();++j){context[j]=ctx;int pos=j+14;ctx=(ctx>>4)|(uint64_t(pos<(int)tr.size()&&tr[pos]<RED?tr[pos]:14)<<60);}uint32_t stamp=ti+1;
 for(const auto&tab:tables){for(int j=0;j+tab.span<=(int)t.size();++j){int key=0;bool valid=true;for(int a:tab.mask){int c=tr[j+a];if(c==255){valid=false;break;}key=key*RED+c;}if(!valid)continue;uint32_t b=tab.start[key],end=tab.start[key+1];if(end-b>4000)continue;
 for(uint32_t z=b;z<end;++z){auto loc=tab.pos[z];uint32_t qi=loc.q;int i=loc.pos;if(seen[qi]==stamp&&out[outindex[qi]].second.ug>=160)continue;if(ctxcut){uint64_t diff=loc.context^context[j];uint64_t same=~(diff|(diff>>1)|(diff>>2)|(diff>>3))&tab.context_mask;if(__builtin_popcountll(same)<ctxcut)continue;}int diag=i-j;if(lastseen[qi]==stamp&&lastdiag[qi]==diag&&j<lastend[qi])continue;
 const auto&rows=profiles[qi].row;int sc=0;for(int k=0;k<tab.span;++k)sc+=rows[i+k][t[j+k]];if(sc<seedcut)continue;
 int left=0,sum=0;for(int a=i-1,bp=j-1;a>=0&&bp>=0;--a,--bp){sum+=rows[a][t[bp]];if(sum>left)left=sum;if(left-sum>xdrop)break;}
 int right=0;sum=0;int a=i+tab.span,bp=j+tab.span;for(;a<(int)rows.size()&&bp<(int)t.size();++a,++bp){sum+=rows[a][t[bp]];if(sum>right)right=sum;if(right-sum>xdrop)break;}
 lastseen[qi]=stamp;lastdiag[qi]=diag;lastend[qi]=bp;
 if(sc+left+right>=(ungapped_cuts?(*ungapped_cuts)[qi]:cutoff)){int ug=sc+left+right;if(seen[qi]!=stamp){seen[qi]=stamp;outindex[qi]=out.size();out.push_back({int(qi),{int(ti),diag,ug}});}else if(ug>out[outindex[qi]].second.ug)out[outindex[qi]].second={int(ti),diag,ug};}
 }
 }} }
 }
 std::vector<std::vector<Candidate>>result(qs.size());uint64_t total=0;for(auto&v:pairs)for(auto x:v){result[x.first].push_back(x.second);++total;}
 
 std::cerr<<"Seed filter: "<<total<<" candidate pairs in "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()<<" s\n";return result;
 }
};

static std::vector<int> filter_bands(const Profile&q,const std::vector<Seq>&db,const std::vector<Candidate>&cand,double cut){
 std::vector<int>result;int width=envint("LANTERN_BAND",40);bool enabled=envint("LANTERN_BANDFILTER",1);cut=std::min(105.0,cut);
 if(!enabled){for(auto c:cand)result.push_back(c.tid);}else{
#if defined(__AVX2__)
 if(envint("LANTERN_BYTEBAND",1)){
  for(size_t k=0;k<cand.size();k+=BYTE_LANES){
   int n=q.row.size()+2*width;std::vector<uint8_t>lo(size_t(n)*BYTE_LANES),hi(lo.size());
   for(int a=0;a<BYTE_LANES;++a){int tid=k+a<cand.size()?cand[k+a].tid:-1;int diag=tid>=0?cand[k+a].diag:0;
    for(int j=0;j<n;++j){int pos=j-diag-width;int r=tid>=0&&pos>=0&&pos<(int)db[tid].s.size()?db[tid].s[pos]:20;encode_packed(r,lo[size_t(j)*BYTE_LANES+a],hi[size_t(j)*BYTE_LANES+a]);}}
   alignas(64)uint8_t scores[BYTE_LANES];swband_bytes(q,lo,hi,width,scores);
   for(int a=0;a<BYTE_LANES&&k+a<cand.size();++a)if(scores[a]>=cut*2||cand[k+a].ug>=cut*2)result.push_back(cand[k+a].tid);
  }
 }else
#endif
 {
  for(size_t k=0;k<cand.size();k+=LANES){PackP p;p.ids.fill(-1);p.len=q.row.size()+2*width;p.lo.resize(size_t(p.len)*LANES);p.hi.resize(p.lo.size());
   for(int a=0;a<LANES;++a){int tid=k+a<cand.size()?cand[k+a].tid:-1;p.ids[a]=tid;int diag=tid>=0?cand[k+a].diag:0;
    for(int j=0;j<p.len;++j){int pos=j-diag-width;int r=tid>=0&&pos>=0&&pos<(int)db[tid].s.size()?db[tid].s[pos]:20;encode_packed(r,p.lo[size_t(j)*LANES+a],p.hi[size_t(j)*LANES+a]);}}
   alignas(64)int16_t scores[LANES];swband(q,p,width,scores);
   for(int a=0;a<LANES&&k+a<cand.size();++a)if(scores[a]>=cut*2||cand[k+a].ug>=cut*2)result.push_back(cand[k+a].tid);
  }
 }
 }
 std::sort(result.begin(),result.end(),[&](int a,int b){return db[a].s.size()<db[b].s.size();});return result;
}

// Retain full targets for normal proteins; restrict unusually long proteins to
// the neighbourhood of the strongest ungapped seed for this query-target pair.
static std::vector<PackP> pack_seed_windows(const std::vector<Seq>&db,const std::vector<int>&ids,const std::vector<Candidate>&candidates,int query_length,std::unordered_map<int,std::pair<int,int>>&windows){
 int long_limit=std::max(envint("LANTERN_LONG",2048),query_length*4);
 bool has_long=false;for(int id:ids)has_long|=int(db[id].s.size())>long_limit;
 if(!has_long)return packtargets(db,ids);
 std::unordered_map<int,int>diagonal;for(auto c:candidates)if(int(db[c.tid].s.size())>long_limit)diagonal[c.tid]=c.diag;
 std::vector<TargetView>views;views.reserve(ids.size());int margin=std::max(128,query_length/2);
 for(int id:ids){int start=0,end=db[id].s.size();if(end>long_limit){int d=diagonal.at(id);start=std::max(0,-d-margin);end=std::min(end,query_length-d+margin);windows[id]={start,end};}views.push_back({id,end-start,db[id].s.data()+start});}
 std::sort(views.begin(),views.end(),[](const TargetView&a,const TargetView&b){return a.len<b.len;});return pack_views(views);
}
