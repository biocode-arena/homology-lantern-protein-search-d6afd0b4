#pragma once
// A min-heap keeps the worst retained hit at the root. Hashes select a small
// lookup range; identifiers are still compared exactly, including collisions.
class TopHits {
 static constexpr size_t LIMIT=4000;
 std::vector<int*>slots;
 std::unordered_multimap<size_t,int>positions;
 static bool worse(const Hit&a,const Hit&b){return a.score!=b.score?a.score<b.score:a.id>b.id;}
 void exchange(int a,int b){std::swap(h[a],h[b]);std::swap(slots[a],slots[b]);*slots[a]=a;*slots[b]=b;}
 void rise(int k){while(k){int p=(k-1)/2;if(!worse(h[k],h[p]))break;exchange(k,p);k=p;}}
 void sink(int k){while(true){int c=2*k+1;if(c>=int(h.size()))break;if(c+1<int(h.size())&&worse(h[c+1],h[c]))++c;if(!worse(h[c],h[k]))break;exchange(k,c);k=c;}}
public:
 std::vector<Hit>h;
 TopHits()=default;
 TopHits(const TopHits&)=delete;
 TopHits&operator=(const TopHits&)=delete;
 TopHits(TopHits&&)=default;
 TopHits&operator=(TopHits&&)=default;
 double worst_score()const{return h.size()==LIMIT?h[0].score:-1e100;}
 void add(const std::string&id,double score,int len){
  if(h.size()==LIMIT&&(score<h[0].score||(score==h[0].score&&id>=h[0].id)))return;
  size_t hash=std::hash<std::string>{}(id);auto range=positions.equal_range(hash);
  for(auto it=range.first;it!=range.second;++it)if(h[it->second].id==id){int k=it->second;if(score>h[k].score){h[k].score=score;h[k].len=len;sink(k);}return;}
  if(h.size()<LIMIT){int k=h.size();auto it=positions.emplace(hash,k);h.push_back({id,score,0,len,-1});slots.push_back(&it->second);rise(k);return;}
  auto old=positions.equal_range(std::hash<std::string>{}(h[0].id));
  for(auto it=old.first;it!=old.second;++it)if(it->second==0){positions.erase(it);break;}
  auto it=positions.emplace(hash,0);h[0]={id,score,0,len,-1};slots[0]=&it->second;sink(0);
 }
};
