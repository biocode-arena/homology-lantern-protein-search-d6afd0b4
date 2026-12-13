#pragma once
// This pass only tests a threshold below 223 half-score units. Byte saturation
// therefore cannot reject a pair that the unsaturated band recurrence accepts.
#if defined(__AVX2__)
#if defined(__AVX512BW__)
using ByteVec=__m512i;
constexpr int BYTE_LANES=64;
static inline ByteVec bz(){return _mm512_setzero_si512();}
static inline ByteVec bs(int x){return _mm512_set1_epi8(x);}
static inline ByteVec bmax(ByteVec a,ByteVec b){return _mm512_max_epu8(a,b);}
static inline ByteVec badd(ByteVec a,ByteVec b){return _mm512_adds_epu8(a,b);}
static inline ByteVec bsub(ByteVec a,ByteVec b){return _mm512_subs_epu8(a,b);}
static inline void bstore(uint8_t*p,ByteVec x){_mm512_storeu_si512((void*)p,x);}
struct ByteLookup{ByteVec a,b;};
static inline ByteLookup make_byte_lookup(const int8_t*row){
#if defined(__AVX512VBMI__)
 return {_mm512_add_epi8(_mm512_zextsi256_si512(_mm256_loadu_si256((const __m256i*)row)),bs(32)),bz()};
#else
 return {_mm512_add_epi8(_mm512_broadcast_i32x4(_mm_loadu_si128((const __m128i*)row)),bs(32)),
         _mm512_add_epi8(_mm512_broadcast_i32x4(_mm_loadu_si128((const __m128i*)(row+16))),bs(32))};
#endif
}
static inline ByteVec byte_lookup(const uint8_t*lo,const uint8_t*hi,const ByteLookup&r){
#if defined(__AVX512VBMI__)
 (void)hi;return _mm512_permutexvar_epi8(_mm512_loadu_si512((const void*)lo),r.a);
#else
 return _mm512_or_si512(_mm512_shuffle_epi8(r.a,_mm512_loadu_si512((const void*)lo)),_mm512_shuffle_epi8(r.b,_mm512_loadu_si512((const void*)hi)));
#endif
}
#else
using ByteVec=__m256i;
constexpr int BYTE_LANES=32;
static inline ByteVec bz(){return _mm256_setzero_si256();}
static inline ByteVec bs(int x){return _mm256_set1_epi8(x);}
static inline ByteVec bmax(ByteVec a,ByteVec b){return _mm256_max_epu8(a,b);}
static inline ByteVec badd(ByteVec a,ByteVec b){return _mm256_adds_epu8(a,b);}
static inline ByteVec bsub(ByteVec a,ByteVec b){return _mm256_subs_epu8(a,b);}
static inline void bstore(uint8_t*p,ByteVec x){_mm256_storeu_si256((__m256i*)p,x);}
struct ByteLookup{ByteVec a,b;};
static inline ByteLookup make_byte_lookup(const int8_t*row){
 return {_mm256_add_epi8(_mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i*)row)),bs(32)),
         _mm256_add_epi8(_mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i*)(row+16))),bs(32))};
}
static inline ByteVec byte_lookup(const uint8_t*lo,const uint8_t*hi,const ByteLookup&r){
 return _mm256_or_si256(_mm256_shuffle_epi8(r.a,_mm256_loadu_si256((const __m256i*)lo)),_mm256_shuffle_epi8(r.b,_mm256_loadu_si256((const __m256i*)hi)));
}
#endif
struct alignas(sizeof(ByteVec)) ByteCell { ByteVec v; };
static void swband_bytes(const Profile&q,const std::vector<uint8_t>&lo,const std::vector<uint8_t>&hi,int width,uint8_t*scores){
 int n=q.row.size()+2*width;
 std::vector<ByteCell>h(n+1),e(n+1);
 ByteVec zero=bz(),go=bs(std::min(255,gapopen)),ge=bs(std::min(255,gapext)),bias=bs(32),best=zero;
 for(int i=1;i<=(int)q.row.size();++i){
  ByteLookup lookup=make_byte_lookup(q.row[i-1].data());
  int l=i,r=std::min(n,i+2*width);
  ByteVec diag=h[l-1].v,left=zero,fg=zero;h[l-1].v=zero;e[l-1].v=zero;
  for(int j=l;j<=r;++j){
   ByteVec old=h[j].v,eg=bmax(bsub(old,go),bsub(e[j].v,ge));e[j].v=eg;
   fg=bmax(bsub(left,go),bsub(fg,ge));
   ByteVec sc=byte_lookup(lo.data()+size_t(j-1)*BYTE_LANES,hi.data()+size_t(j-1)*BYTE_LANES,lookup);
   ByteVec v=bmax(bsub(badd(diag,sc),bias),bmax(eg,fg));
   h[j].v=v;left=v;diag=old;best=bmax(best,v);
  }
 }
 bstore(scores,best);
}
#endif
