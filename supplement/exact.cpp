// Independent exhaustive integer DP; no external input or network.
#include <array>
#include <vector>
#include <iostream>
#include <cassert>
#include <numeric>
#include <algorithm>
#include <cstdint>
#include <chrono>
using namespace std;
using Mask=unsigned; using Int=int64_t;
constexpr int N=16, M=1<<N, FULL=M-1, MAXK=8, MAXA=4;
constexpr Int NEG=-1;
const array<unsigned,6> Q={1,7,9,10,11,14}; const array<Int,6> W={3,2,2,1,2,2};
Int L=1,D=0;
vector<Int> c(M); vector<int> sz(M);
vector<array<Int,MAXK+1>> P(M); // single stage with EXACT k blocks
struct Two { array<array<Int,MAXK+1>,MAXA+1> t; };
vector<Two> H(M); // exact a middle blocks and b final blocks
vector<array<Int,4>> bin(M),bal(M);
inline int count(Mask s){return __builtin_popcount(s);}
inline Mask pivot(Mask s){return s&(~s+1u);}
// Enumerate the block containing the least element, including the whole set when needed.
int main(){
 auto begin=chrono::steady_clock::now();for(int i=1;i<=N;i++) L=lcm(L,Int(i));D=N*L;
 for(Mask s=1;s<M;s++){sz[s]=count(s);Int u=0;for(size_t j=0;j<Q.size();j++){int t=0;for(int x=0;x<N;x++) if((s>>x)&1) t+= (count(Q[j]&unsigned(x))%2 ? -1:1);u+=W[j]*t*t;} c[s]=u*(L/sz[s]);}
 assert(c[FULL]==0); Int full=0;for(int x=0;x<N;x++)full+=c[1u<<x];assert(full==12*D);
 for(auto& p:P)p.fill(NEG);P[0][0]=0;
 // A partition is uniquely decomposed into the block containing min(S) and remaining partition.
 for(Mask s=1;s<M;s++){
   P[s][1]=c[s]; Mask v=pivot(s), r=s^v;
   for(Mask t=r;;t=(t-1)&r){Mask A=t|v,B=s^A;if(B){for(int k=2;k<=min(MAXK,1+sz[B]);k++){auto z=P[B][k-1];if(z!=NEG) P[s][k]=max(P[s][k],c[A]+z);}}if(t==0)break;}
 }
 for(auto& h:H)for(auto& row:h.t)row.fill(NEG);H[0].t[0][0]=0;
 for(Mask s=1;s<M;s++){
   for(int b=1;b<=min(MAXK,sz[s]);b++)H[s].t[1][b]=c[s]+P[s][b];
   Mask v=pivot(s),r=s^v;
   for(Mask t=r;;t=(t-1)&r){Mask A=t|v,B=s^A;
     if(B){
       for(int a=2;a<=min(MAXA,1+sz[B]);a++){
         for(int j=1;j<=min(sz[A],MAXK-a+1);j++){
           Int u=c[A]+P[A][j];
           for(int k=a-1;k<=min(sz[B],MAXK-j);k++){
             Int z=H[B].t[a-1][k]; if(z!=NEG) H[s].t[a][j+k]=max(H[s].t[a][j+k],u+z);
           }
         }
       }
     } if(t==0)break;
   }
 }
 // At depth d, bin[s][d] includes NEXT d levels, with at most two children per node.
 // bal uses exactly equal halves; feasible only if cell size divisible by 2^d.
 for(Mask s=0;s<M;s++){bin[s].fill(NEG);bal[s].fill(NEG);bin[s][0]=bal[s][0]=0;}
 for(int d=1;d<=3;d++)for(Mask s=1;s<M;s++){
   bin[s][d]=c[s]+bin[s][d-1]; Mask v=pivot(s),r=s^v;
   for(Mask t=r;;t=(t-1)&r){Mask A=t|v,B=s^A;
    if(B){bin[s][d]=max(bin[s][d],c[A]+c[B]+bin[A][d-1]+bin[B][d-1]);
      if(sz[A]==sz[B]&&bal[A][d-1]!=NEG&&bal[B][d-1]!=NEG)bal[s][d]=max(bal[s][d],c[A]+c[B]+bal[A][d-1]+bal[B][d-1]);}
    if(t==0)break;
   }
 }
 // For first-stage exact 1 or 2 cells; global middle/final exact budgets a,b.
 Int broad[3][MAXA+1][MAXK+1];Mask witness[3][MAXA+1][MAXK+1];int wa[3][MAXA+1][MAXK+1],wb[3][MAXA+1][MAXK+1];
 for(int i=1;i<=2;i++)for(int a=1;a<=MAXA;a++)for(int b=1;b<=MAXK;b++)broad[i][a][b]=NEG;
 for(int a=1;a<=MAXA;a++)for(int b=a;b<=MAXK;b++){broad[1][a][b]=c[FULL]+H[FULL].t[a][b];witness[1][a][b]=FULL;}
 Mask v=pivot(FULL),r=FULL^v;
 for(Mask t=r;;t=(t-1)&r){Mask A=t|v,B=FULL^A;
   if(B)for(int a=2;a<=MAXA;a++)for(int b=a;b<=MAXK;b++)for(int a1=1;a1<a;a1++)for(int b1=a1;b1<=b-(a-a1);b1++){
      Int u=H[A].t[a1][b1],z=H[B].t[a-a1][b-b1];if(u==NEG||z==NEG)continue;Int val=c[A]+c[B]+u+z;
      if(val>broad[2][a][b]){broad[2][a][b]=val;witness[2][a][b]=A;wa[2][a][b]=a1;wb[2][a][b]=b1;}
   } if(t==0)break;
 }
 auto fr=[](Int z){Int g=gcd(z,D);return to_string(z/g)+"/"+to_string(D/g);};
 cout<<"L="<<L<<" D="<<D<<" full="<<fr(full)<<"\n";
 cout<<"separate="<<fr(P[FULL][2])<<","<<fr(P[FULL][4])<<","<<fr(P[FULL][8])<<"\n";
 cout<<"binary="<<fr(bin[FULL][3])<<" balanced="<<fr(bal[FULL][3])<<"\n";
 cout<<"exact budget optima first,middle,final; scaled integer, rational\n";
 for(int i=1;i<=2;i++)for(int a=i;a<=MAXA;a++)for(int b=a;b<=MAXK;b++){auto z=broad[i][a][b];assert(z>=0);cout<<i<<","<<a<<","<<b<<" "<<z<<" "<<fr(z)<<"\n";}
 // Reconstruction by equality to computed optimum; no dependence on storage order.
 auto part=[&](auto&& self,Mask s,int k,vector<Mask>& out)->void{
    if(k==1){out.push_back(s);return;} Mask v=pivot(s),r=s^v;
    for(Mask t=r;;t=(t-1)&r){Mask A=t|v,B=s^A;if(B&&P[B][k-1]!=NEG&&P[s][k]==c[A]+P[B][k-1]){out.push_back(A);self(self,B,k-1,out);return;}if(t==0)break;}assert(false);
 };
 auto nest=[&](auto&& self,Mask s,int a,int b,vector<Mask>& mid,vector<Mask>& leaf)->void{
    if(a==1){mid.push_back(s);part(part,s,b,leaf);return;}Mask v=pivot(s),r=s^v;
    for(Mask t=r;;t=(t-1)&r){Mask A=t|v,B=s^A;if(B)for(int j=1;j<=b-a+1;j++){if(P[A][j]!=NEG&&H[B].t[a-1][b-j]!=NEG&&H[s].t[a][b]==c[A]+P[A][j]+H[B].t[a-1][b-j]){mid.push_back(A);part(part,A,j,leaf);self(self,B,a-1,b-j,mid,leaf);return;}}if(t==0)break;}assert(false);
 };
 auto binrec=[&](auto&& self,Mask s,int d,vector<vector<Mask>>& levels,int t)->void{
   if(d==0)return;
   if(bin[s][d]==c[s]+bin[s][d-1]){levels[t].push_back(s);self(self,s,d-1,levels,t+1);return;}
   Mask v=pivot(s),r=s^v;for(Mask u=r;;u=(u-1)&r){Mask A=u|v,B=s^A;if(B&&bin[s][d]==c[A]+c[B]+bin[A][d-1]+bin[B][d-1]){levels[t].push_back(A);levels[t].push_back(B);self(self,A,d-1,levels,t+1);self(self,B,d-1,levels,t+1);return;}if(u==0)break;}assert(false);
 };
 auto describe=[&](const char* tag,vector<vector<Mask>>& levels,Int target){Int sum=0;cout<<tag<<"\n";Mask universe=FULL;for(int t=0;t<3;t++){Mask used=0;Int val=0;cout<<"level "<<t+1<<" masks";for(Mask A:levels[t]){assert(A&&!(used&A));used|=A;val+=c[A];cout<<" "<<A;if(t>0){int parents=0;for(auto B:levels[t-1])parents+=(A&B)==A;assert(parents==1);}}assert(used==universe);sum+=val;cout<<" trace "<<fr(val)<<"\n";}assert(sum==target);};
 vector<vector<Mask>> B(3);binrec(binrec,FULL,3,B,0);describe("binary witness",B,bin[FULL][3]);
 int a=4,b=8;Mask A=witness[2][a][b],C=FULL^A;int a1=wa[2][a][b],b1=wb[2][a][b];vector<vector<Mask>> G(3);G[0]={A,C};nest(nest,A,a1,b1,G[1],G[2]);nest(nest,C,a-a1,b-b1,G[1],G[2]);describe("global witness",G,broad[2][4][8]);
 cout<<"elapsed_seconds "<<chrono::duration<double>(chrono::steady_clock::now()-begin).count()<<"\n";
 assert(P[FULL][2]==3*D && P[FULL][4]==6*D && P[FULL][8]==9*D && bal[FULL][3]==17*D);
 return 0;
}
