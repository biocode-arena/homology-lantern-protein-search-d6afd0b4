#pragma once
// Exact database scoring with byte lanes for ordinary scores and word-lane
// recomputation for every lane that reaches the byte representation limit.
#if defined(__AVX2__)
struct BytePack {int len=0;std::array<int,BYTE_LANES>ids;std::vector<uint8_t>lo,hi;};
static std::vector<BytePack>pack_bytes(const std::vector<Seq>&db,const std::vector<int>&ids){
 std::vector<BytePack>packs((ids.size()+BYTE_LANES-1)/BYTE_LANES);
 #pragma omp parallel for schedule(dynamic)
 for(size_t k=0;k<packs.size();++k){auto&p=packs[k];p.ids.fill(-1);
  for(int a=0;a<BYTE_LANES;++a)if(k*BYTE_LANES+a<ids.size()){int id=ids[k*BYTE_LANES+a];p.ids[a]=id;p.len=std::max(p.len,int(db[id].s.size()));}
  p.lo.resize(size_t(p.len)*BYTE_LANES);p.hi.resize(p.lo.size());
  for(int a=0;a<BYTE_LANES;++a){int id=p.ids[a];int len=id>=0?db[id].s.size():0;
   for(int j=0;j<p.len;++j)encode_packed(j<len?db[id].s[j]:20,p.lo[size_t(j)*BYTE_LANES+a],p.hi[size_t(j)*BYTE_LANES+a]);}
 }
 return packs;
}
static void swbytes(const Profile&q,const BytePack&p,uint8_t*scores){
 int n=p.len;std::vector<ByteCell>h(n+1),e(n+1);
 ByteVec zero=bz(),go=bs(std::min(255,gapopen)),ge=bs(std::min(255,gapext)),bias=bs(32),best=zero;
 for(const auto&row:q.row){ByteLookup lookup=make_byte_lookup(row.data());ByteVec diag=zero,left=zero,fg=zero;
  for(int j=1;j<=n;++j){ByteVec old=h[j].v,eg=bmax(bsub(old,go),bsub(e[j].v,ge));e[j].v=eg;fg=bmax(bsub(left,go),bsub(fg,ge));
   ByteVec sc=byte_lookup(p.lo.data()+size_t(j-1)*BYTE_LANES,p.hi.data()+size_t(j-1)*BYTE_LANES,lookup);
   ByteVec v=bmax(bsub(badd(diag,sc),bias),bmax(eg,fg));h[j].v=v;left=v;diag=old;best=bmax(best,v);
  }
 }
 bstore(scores,best);
}
#endif
struct AllPacks{
 std::vector<PackP>words;
#if defined(__AVX2__)
 std::vector<BytePack>bytes;
#endif
};
static AllPacks pack_all(const std::vector<Seq>&db,const std::vector<int>&ids,bool allow_bytes=true){
 AllPacks p;
#if defined(__AVX2__)
 if(allow_bytes&&envint("LANTERN_EXACT_BYTE",1)){p.bytes=pack_bytes(db,ids);return p;}
#else
 (void)allow_bytes;
#endif
 p.words=packtargets(db,ids);return p;
}
static void score_database(const Profile&q,const std::vector<Seq>&db,const AllPacks&packs,std::vector<double>&scores){
#if defined(__AVX2__)
 std::vector<int>overflow;
 for(const auto&p:packs.bytes){alignas(64)uint8_t sc[BYTE_LANES];swbytes(q,p,sc);for(int a=0;a<BYTE_LANES;++a)if(p.ids[a]>=0){int t=p.ids[a];scores[t]=sc[a]*.5;if(sc[a]>=223)overflow.push_back(t);}}
 if(!overflow.empty()){
  std::sort(overflow.begin(),overflow.end(),[&](int a,int b){return db[a].s.size()<db[b].s.size();});auto wp=packtargets(db,overflow);
  for(const auto&p:wp){alignas(64)int16_t sc[LANES];swpack(q,p,sc);for(int a=0;a<LANES;++a)if(p.ids[a]>=0){int t=p.ids[a];scores[t]=sc[a]>=32000?trace_sw(q,db[t],false).score*.5:sc[a]*.5;}}
 }
#endif
 for(const auto&p:packs.words){alignas(64)int16_t sc[LANES];swpack(q,p,sc);for(int a=0;a<LANES;++a)if(p.ids[a]>=0){int t=p.ids[a];scores[t]=sc[a]>=32000?trace_sw(q,db[t],false).score*.5:sc[a]*.5;}}
}
