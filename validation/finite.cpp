#ifdef NDEBUG
#error Enable assertions for the finite verifier
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
using namespace std;
using Arr = array<int,16>;
int n,d,T, J[8][4]; Arr M;
unsigned long long matrices=0,cases=0,rnd=0,matchings=0,special=0,trans=0;
int sum(const Arr &a,int i){
 int z=0;for(int j=0;j<n;++j)z+=a[J[i][j]];
 return z;
}
void uniform(){
 const int b=d-n,D=d+n-4;
 Arr floor{},mod{},idx[8],rr{},spill{};
 for(int x=0;x<n*n;++x)floor[x]=b*M[x]/T,mod[x]=b*M[x]%T;
 for(int i=0;i<2*n;++i){
  for(int h=0;h<n;++h)idx[i][h]=J[i][h];
  stable_sort(idx[i].begin(),idx[i].begin()+n,[&](int u,int v){return mod[u]>mod[v];});
 }
 auto legal=[&](int i){
  int p=0;
  for(int h=0;h<n;++h){int x=idx[i][h];p+=b*M[x]-T*rr[x]; if(abs(p)>=T)return false;}
  return p==0;
 };
 auto recurse=[&](auto &&rec,int i)->void{
  if(i==n){
   for(int j=n;j<2*n;++j)if(!legal(j))return;
   ++rnd;
   // All amounts in units of 1/(DT). Spill demand on each arc.
   for(int x=0;x<n*n;++x)spill[x]=max(0,(d-2)*(d-2)*M[x]-(D*rr[x]+b)*T);
   for(int r=0;r<n;r++)for(int c=0;c<n;c++){
    int x=n*r+c,via=sum(spill,r)+sum(spill,n+c);
    assert(via<=2*n*(n-2)*T);
    int direct=(d-2)*(d-2)*M[x]-spill[x];
    assert(n*direct+via<=n*(rr[x]+1)*D*T);
   }
   return;
  }
  int need=b-sum(floor,i),pool=0;
  for(int j=0;j<n;++j)if(mod[i*n+j])pool|=1<<j;
  for(int k=pool;;k=(k-1)&pool){
   if(__builtin_popcount(k)==need){
    for(int j=0;j<n;++j)rr[n*i+j]=floor[n*i+j]+((k>>j)&1);
    if(legal(i))rec(rec,i+1);
   }
   if(!k)break;
  }
 };
 auto old=rnd;
 recurse(recurse,0);assert(rnd>old);
}
void matching(){
 int D=2*n-1,k=d-n+1,e=n-2,Q=k*D+e;
 Arr z{},h{};
 int r=0,c=0;
 for(int x=0;x<n*n;++x){
  z[x]=(Q*M[x]+T)/(D*T);
  h[x]=Q*M[x]-D*T*z[x];
 }
 for(int i=0;i<n;i++){
  assert(sum(z,i)<=k&&sum(z,n+i)<=k);
  if(sum(z,i)==k)r|=1<<i;
  if(sum(z,n+i)==k)c|=1<<i;
 }
 bool flip=__builtin_popcount(r)<__builtin_popcount(c);
 if(flip)swap(r,c),++trans;
 auto coord=[&](int i,int j){return flip?j*n+i:i*n+j;};
 Arr drop{};
 auto test=[&](){
  Arr used{};
  for(int x=0;x<n*n;++x){
   int cap=1+z[x]-drop[x],rem=max(0,Q*M[x]-cap*D*T);
   used[x]=(Q*M[x]-rem)*(n-2);
  }
  // For any possible relay subset, an upper bound charges every eligible relay.
  for(int x=0;x<n*n;++x){
   int cap=1+z[x]-drop[x],rem=max(0,Q*M[x]-cap*D*T);
   if(rem){
    int i=x/n,j=x%n;
    for(int p=0;p<n;++p)if(p!=i&&p!=j){
     used[i*n+p]+=rem;used[p*n+j]+=rem;
    }
   }
  }
  for(int x=0;x<n*n;x++)assert(used[x]<=(1+z[x]-drop[x])*D*T*(n-2));
  for(int i=0;i<2*n;++i)assert(n+sum(z,i)-sum(drop,i)<=d);
  ++matchings;
 };
 auto old=matchings;
 if(__builtin_popcount(r)==1&&__builtin_popcount(c)==1&&h[coord(__builtin_ctz(r),__builtin_ctz(c))]>e*T){
  ++special;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   int x=coord(__builtin_ctz(r),j),y=coord(i,__builtin_ctz(c));
   if(h[x]<0&&h[y]<0)drop[x]=drop[y]=1,test(),drop[x]=drop[y]=0;
  }
 } else {
  auto rec=[&](auto &&f,int i,int mask)->void {
   if(i==n){if((mask&c)==c)test();return;}
   if((r>>i)&1){
    for(int j=0;j<n;++j)if(!((mask>>j)&1)){
     int x=coord(i,j);
     if(h[x]<=e*T)drop[x]=1,f(f,i+1,mask|(1<<j)),drop[x]=0;
    }
   }else f(f,i+1,mask);
  };
  rec(rec,0,0);
 }
 assert(matchings>old);
}
void enumerate(int x){
 if(x==n*n){
  ++matrices;
  for(d=n+1;d<=2*n+2;d++)uniform(),matching(),++cases;
  return;
 }
 int i=x/n,j=x%n;
 int R=T,C=T;
 for(int q=0;q<j;++q)R-=M[i*n+q];
 for(int q=0;q<i;++q)C-=M[q*n+j];
 int lo=0,hi=min(R,C);if(j==n-1)lo=R;if(i==n-1)lo=max(lo,C);
 for(int v=lo;v<=hi;v++)M[x]=v,enumerate(x+1);
}
int main(){
 for(n=3;n<=4;n++){
  for(int i=0;i<n;++i)for(int j=0;j<n;++j)J[i][j]=i*n+j,J[n+i][j]=j*n+i;
  for(T=1;T<=(n==3?9:4);++T)enumerate(0);
 }
 cout<<matrices<<" matrices, "<<cases<<" cases, "<<rnd<<" roundings, "<<matchings<<" deletion sets, "<<special<<" special cases, "<<trans<<" transposed"<<endl;
 long long two=0,bruijn=0;
 for(d=1;d<=64;++d)for(T=1;T<=128;++T)for(int q=0;q<=T;q++){
  int y=(2*d-1)*q,x=(2*d-1)*(T-q),L=2*T,k=d-(y+L-1)/L;
  assert(y+2*max(0,x-k*L)<=(d-k)*L);++two;
 }
 for(n=2;n<=512;n++){
  int k=1;while(k*k<n)k++;
  int used[512][512]{};
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   int z=(j-(k*k*i)%n+n)%n,h=(k*i+z/k)%n;
   assert(j==(h*k+z%k)%n);
   used[i][h]++,used[h][j]++,++bruijn;
  }
  for(int i=0;i<n*n;i++)assert(used[i/n][i%n]<=2*k);
 }
 cout<<two<<" two-node cases, "<<bruijn<<" de Bruijn paths"<<endl;
}
