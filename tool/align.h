#pragma once
// Every vector lane is a separate target. Query rows are evaluated in order;
// H and E retain one preceding DP row, and F is propagated along the row.
#if defined(__AVX512BW__)
constexpr int LANES = 32;
using Vec = __m512i;
static inline Vec vz() { return _mm512_setzero_si512(); }
static inline Vec vs(int x) { return _mm512_set1_epi16(x); }
static inline Vec vmax(Vec a, Vec b) { return _mm512_max_epi16(a,b); }
static inline Vec vadd(Vec a, Vec b) { return _mm512_adds_epi16(a,b); }
static inline Vec vsub(Vec a, Vec b) { return _mm512_subs_epi16(a,b); }
static inline void vstore(int16_t *p, Vec x) { _mm512_storeu_si512((void*)p,x); }
#if defined(__AVX512VBMI__)
struct VLookup { __m512i table; };
static inline VLookup make_lookup(const int8_t *row) {
 return {_mm512_zextsi256_si512(_mm256_loadu_si256((const __m256i*)row))};
}
static inline Vec vlookup(const uint8_t *lo, const uint8_t *, const VLookup &r) {
 __m512i index = _mm512_zextsi256_si512(_mm256_loadu_si256((const __m256i*)lo));
 return _mm512_cvtepi8_epi16(_mm512_castsi512_si256(_mm512_permutexvar_epi8(index,r.table)));
}
#else
struct VLookup { __m256i a,b; };
static inline VLookup make_lookup(const int8_t *row) {
 return {_mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i*)row)),
         _mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i*)(row+16)))};
}
static inline Vec vlookup(const uint8_t *lo, const uint8_t *hi, const VLookup &r) {
 __m256i s = _mm256_or_si256(_mm256_shuffle_epi8(r.a,_mm256_loadu_si256((const __m256i*)lo)),
                            _mm256_shuffle_epi8(r.b,_mm256_loadu_si256((const __m256i*)hi)));
 return _mm512_cvtepi8_epi16(s);
}
#endif
#elif defined(__AVX2__)
constexpr int LANES = 16;
using Vec = __m256i;
static inline Vec vz() { return _mm256_setzero_si256(); }
static inline Vec vs(int x) { return _mm256_set1_epi16(x); }
static inline Vec vmax(Vec a, Vec b) { return _mm256_max_epi16(a,b); }
static inline Vec vadd(Vec a, Vec b) { return _mm256_adds_epi16(a,b); }
static inline Vec vsub(Vec a, Vec b) { return _mm256_subs_epi16(a,b); }
static inline void vstore(int16_t *p, Vec x) { _mm256_storeu_si256((__m256i*)p,x); }
struct VLookup { __m128i a,b; };
static inline VLookup make_lookup(const int8_t *row) {
 return {_mm_loadu_si128((const __m128i*)row),_mm_loadu_si128((const __m128i*)(row+16))};
}
static inline Vec vlookup(const uint8_t *lo, const uint8_t *hi, const VLookup &r) {
 __m128i s = _mm_or_si128(_mm_shuffle_epi8(r.a,_mm_loadu_si128((const __m128i*)lo)),
                         _mm_shuffle_epi8(r.b,_mm_loadu_si128((const __m128i*)hi)));
 return _mm256_cvtepi8_epi16(s);
}
#else
// Portable fallback for CPUs without AVX2. It preserves the same recurrence.
constexpr int LANES = 8;
using Vec = std::array<int16_t,LANES>;
static inline Vec vz() { return {}; }
static inline Vec vs(int x) { Vec a; a.fill(x); return a; }
static inline Vec vmax(Vec a,Vec b) { for(int i=0;i<LANES;++i)a[i]=std::max(a[i],b[i]);return a; }
static inline Vec vadd(Vec a,Vec b) { for(int i=0;i<LANES;++i)a[i]=std::clamp(int(a[i])+int(b[i]),-32768,32767);return a; }
static inline Vec vsub(Vec a,Vec b) { for(int i=0;i<LANES;++i)a[i]=std::clamp(int(a[i])-int(b[i]),-32768,32767);return a; }
static inline void vstore(int16_t*p,Vec a) { std::copy(a.begin(),a.end(),p); }
struct VLookup { const int8_t*row; };
static inline VLookup make_lookup(const int8_t*p) { return {p}; }
static inline Vec vlookup(const uint8_t*lo,const uint8_t*,const VLookup&r) { Vec a;for(int i=0;i<LANES;++i)a[i]=r.row[lo[i]];return a; }
#endif
static inline void encode_packed(int r,uint8_t &lo,uint8_t &hi) {
#if defined(__AVX512VBMI__) || !defined(__AVX2__)
 lo=r; hi=0;
#else
 lo=r<16?r:128; hi=r>=16?r-16:128;
#endif
}
struct alignas(sizeof(Vec)) SimdCell { Vec v; };
struct Profile{std::vector<std::array<int8_t,32>> row;bool enriched=false;};
struct PackP{int len;std::array<int,LANES> ids;std::vector<uint8_t>lo,hi;};
struct TargetView {int id;int len;const uint8_t*data;};
static std::vector<PackP> pack_views(const std::vector<TargetView>&views){
 std::vector<PackP> packs((views.size()+LANES-1)/LANES);
 #pragma omp parallel for schedule(dynamic)
 for(size_t k=0;k<packs.size();++k){
  PackP&g=packs[k];g.ids.fill(-1);g.len=0;
  for(int a=0;a<LANES;++a)if(k*LANES+a<views.size()){const auto&v=views[k*LANES+a];g.ids[a]=v.id;g.len=std::max(g.len,v.len);}
  g.lo.resize(size_t(g.len)*LANES);g.hi.resize(g.lo.size());
  for(int a=0;a<LANES;++a){bool valid=k*LANES+a<views.size();int len=valid?views[k*LANES+a].len:0;const uint8_t*data=valid?views[k*LANES+a].data:nullptr;
   for(int j=0;j<g.len;++j){int r=j<len?data[j]:20;encode_packed(r,g.lo[size_t(j)*LANES+a],g.hi[size_t(j)*LANES+a]);}}
 }
 return packs;
}
static std::vector<PackP> packtargets(const std::vector<Seq>&db,const std::vector<int>&order){
 std::vector<TargetView>views;views.reserve(order.size());
 for(int id:order)views.push_back({id,int(db[id].s.size()),db[id].s.data()});
 return pack_views(views);
}
static void swpack(const Profile&q,const PackP&p,int16_t* scores){
 const int n=p.len;std::vector<SimdCell> h(n+1),e(n+1);const Vec zero=vz(),go=vs(gapopen),ge=vs(gapext);Vec best=zero;
 for(const auto&row:q.row){VLookup lookup=make_lookup(row.data());Vec diag=zero,left=zero,fg=zero;
 for(int j=1;j<=n;++j){Vec old=h[j].v;Vec eg=vmax(vsub(old,go),vsub(e[j].v,ge));e[j].v=eg;fg=vmax(vsub(left,go),vsub(fg,ge));
 Vec v=vmax(zero,vadd(diag,vlookup(p.lo.data()+size_t(j-1)*LANES,p.hi.data()+size_t(j-1)*LANES,lookup)));v=vmax(v,vmax(eg,fg));h[j].v=v;left=v;diag=old;best=vmax(best,v);
 }}vstore(scores,best);
}
struct Alignment{int score=0;int qi=0,ti=0,qend=0,tend=0;std::vector<std::pair<int,int>>pairs;};
static Alignment trace_sw(const Profile&q,const Seq&t,bool trace=true){
 int m=q.row.size(),n=t.s.size();std::vector<int>h(n+1),e(n+1);std::vector<uint8_t>d;if(trace)d.resize(size_t(m+1)*(n+1));Alignment ret;
 for(int i=1;i<=m;++i){int diag=0,left=0,f=0;for(int j=1;j<=n;++j){int old=h[j];uint8_t dir=0;
 if(e[j]-gapext>old-gapopen){e[j]-=gapext;dir|=4;}else e[j]=old-gapopen;
 if(f-gapext>left-gapopen){f-=gapext;dir|=8;}else f=left-gapopen;
 int x=diag+q.row[i-1][t.s[j-1]],who=1;if(x<=0){x=0;who=0;}if(e[j]>x){x=e[j];who=2;}if(f>x){x=f;who=3;}
 h[j]=left=x;diag=old;if(trace)d[size_t(i)*(n+1)+j]=dir|who;if(x>ret.score){ret.score=x;ret.qend=i;ret.tend=j;}
 }}if(!trace)return ret;
 int i=ret.qend,j=ret.tend,state=0;while(i>0&&j>0){uint8_t dir=d[size_t(i)*(n+1)+j];if(!state)state=dir&3;if(!state)break;
 if(state==1){ret.pairs.emplace_back(i-1,j-1);--i;--j;state=0;}else if(state==2){state=(dir&4)?2:0;--i;}else{state=(dir&8)?3:0;--j;}}
 ret.qi=i;ret.ti=j;std::reverse(ret.pairs.begin(),ret.pairs.end());return ret;
}
// Find a promising diagonal with ungapped local scoring, then trace a narrow
// affine band. The known exact score certifies the band; otherwise widen it or
// fall back to unrestricted traceback.
static Alignment trace_band(const Profile&q,const Seq&t,int diagonal,int width){
 int m=q.row.size(),n=t.s.size(),stride=2*width+1;
 std::vector<int>h(n+1),e(n+1),starts(m+1);std::vector<uint8_t>d(size_t(m+1)*stride);Alignment ret;
 for(int i=1;i<=m;++i){int l=std::max(1,i-diagonal-width),r=std::min(n,i-diagonal+width);starts[i]=l;if(l>r)continue;
  int diag=h[l-1],left=0,f=0;h[l-1]=e[l-1]=0;
  for(int j=l;j<=r;++j){int old=h[j];uint8_t dir=0;
   if(e[j]-gapext>old-gapopen){e[j]-=gapext;dir|=4;}else e[j]=old-gapopen;
   if(f-gapext>left-gapopen){f-=gapext;dir|=8;}else f=left-gapopen;
   int x=diag+q.row[i-1][t.s[j-1]],who=1;if(x<=0){x=0;who=0;}if(e[j]>x){x=e[j];who=2;}if(f>x){x=f;who=3;}
   h[j]=left=x;diag=old;d[size_t(i)*stride+j-l]=dir|who;if(x>ret.score){ret.score=x;ret.qend=i;ret.tend=j;}
  }
 }
 int i=ret.qend,j=ret.tend,state=0;while(i>0&&j>0){int offset=j-starts[i];if(offset<0||offset>=stride){ret.pairs.clear();ret.score=-1;return ret;}uint8_t dir=d[size_t(i)*stride+offset];if(!state)state=dir&3;if(!state)break;
  if(state==1){ret.pairs.emplace_back(i-1,j-1);--i;--j;state=0;}else if(state==2){state=(dir&4)?2:0;--i;}else{state=(dir&8)?3:0;--j;}
 }
 ret.qi=i;ret.ti=j;std::reverse(ret.pairs.begin(),ret.pairs.end());return ret;
}
static Alignment trace_fast(const Profile&q,const Seq&t,int expected){
 if(expected<=0||!envint("LANTERN_FAST_TRACE",1))return trace_sw(q,t);
 int m=q.row.size(),n=t.s.size(),best=0,diagonal=0;std::vector<int>h(n+1);
 for(int i=1;i<=m;++i){int previous=0;for(int j=1;j<=n;++j){int old=h[j];int value=std::max(0,previous+q.row[i-1][t.s[j-1]]);h[j]=value;previous=old;if(value>best){best=value;diagonal=i-j;}}}
 for(int width:{24,64}){Alignment a=trace_band(q,t,diagonal,width);if(a.score==expected)return a;if(width>=std::max(m,n))break;}
 return trace_sw(q,t);
}

static Profile initial_profile(const Seq&q){
 Profile p;p.row.resize(q.s.size());double strength=envdouble("LANTERN_LOCAL",0);int win=envint("LANTERN_WINDOW",40);
 for(int i=0;i<(int)q.s.size();++i){double local[20]={};int l=std::max(0,i-win/2),r=std::min((int)q.s.size(),i+win/2+1),n=0;for(int j=l;j<r;++j)if(j!=i&&q.s[j]<20){++local[q.s[j]];++n;}
 for(int a=0;a<20;++a){double bias=0;if(n>0)for(int b=0;b<20;++b)bias+=(local[b]/n-bg[b])*bm[q.s[i]][b]; // one correction per query residue
 double x=bm[q.s[i]][a]-strength*std::max(0.0,bias);p.row[i][a]=std::max(-32,std::min(30,(int)std::lround(2*x)));}
 for(int a=20;a<32;++a)p.row[i][a]=-16;
 }return p;
}
// Evaluate a diagonal band in virtual target coordinates. All lanes have their
// ungapped seed diagonal at the same virtual offset, despite distinct offsets
// in their original target sequences.
static void swband(const Profile&q,const PackP&p,int width,int16_t*scores){
 const int n=p.len;std::vector<SimdCell>h(n+1),e(n+1);const Vec zero=vz(),go=vs(gapopen),ge=vs(gapext);Vec best=zero;
 for(int i=1;i<=(int)q.row.size();++i){VLookup lookup=make_lookup(q.row[i-1].data());int l=i,r=std::min(n,i+2*width);Vec diag=h[l-1].v,left=zero,fg=zero;h[l-1].v=zero;e[l-1].v=zero;
 for(int j=l;j<=r;++j){Vec old=h[j].v,eg=vmax(vsub(old,go),vsub(e[j].v,ge));e[j].v=eg;fg=vmax(vsub(left,go),vsub(fg,ge));Vec v=vmax(zero,vadd(diag,vlookup(p.lo.data()+size_t(j-1)*LANES,p.hi.data()+size_t(j-1)*LANES,lookup)));v=vmax(v,vmax(eg,fg));h[j].v=v;left=v;diag=old;best=vmax(best,v);}}
 vstore(scores,best);
}
