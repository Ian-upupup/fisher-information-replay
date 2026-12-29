#include <array>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
#include <numeric>
using namespace std;
constexpr int N=1<<16, FULL=N-1;
constexpr int64_t L=720720, NEG=-(1LL<<60);
int ksz[N]; int64_t c[N],g[N][9],h[N][5][9]; 
uint16_t gc[N][9], hc[N][5][9]; uint8_t hb[N][5][9];
int64_t best=NEG; int optS, optA,optB,optC,optD;
void leaf(int s,int k,int level){
 if(k==1){cout<<" L"<<level<<":"<<s;return;}
 int v=gc[s][k];
 cout<<" L"<<level<<":"<<v;
 leaf(s^v,k-1,level);
}
void mid(int s,int a,int b){
 if(a==1){cout<<" B:"<<s;leaf(s,b,3);return;}
 int v=hc[s][a][b], w=hb[s][a][b];cout<<" B:"<<v;leaf(v,w,3);mid(s^v,a-1,b-w);
}
int main(){
 int q[]={1,7,9,10,11,14},w[]={3,2,2,1,2,2};
 for(int s=1;s<N;s++){
  int n=ksz[s]=__builtin_popcount((unsigned)s),v=0;
  for(int i=0;i<6;i++){int cnt=0;for(int x=0;x<16;x++)if(s>>x&1)cnt+=__builtin_parity(q[i]&x)?-1:1;v+=w[i]*cnt*cnt;}
  c[s]=v*(L/n);
 }
 for(int s=0;s<N;s++){fill(g[s],g[s]+9,NEG);for(int a=0;a<5;a++)fill(h[s][a],h[s][a]+9,NEG);}
 g[0][0]=0;h[0][0][0]=0;
 for(int s=1;s<N;s++){
  g[s][1]=c[s];
  int anchor=s&-s;
  for(int sub=(s-1)&s;sub;sub=(sub-1)&s)if(sub&anchor){
   int rest=s^sub;
   for(int k=2;k<=min(8,ksz[rest]+1);k++){
     if(g[rest][k-1]==NEG)continue;
     auto value=c[sub]+g[rest][k-1];if(value>g[s][k]){g[s][k]=value;gc[s][k]=sub;}
   }
  }
 }
 for(int s=1;s<N;s++){
  for(int b=1;b<=min(8,ksz[s]);b++)if(g[s][b]!=NEG)h[s][1][b]=c[s]+g[s][b];
  int anchor=s&-s;
  for(int sub=(s-1)&s;sub;sub=(sub-1)&s)if(sub&anchor){
   int rest=s^sub;
   for(int a=2;a<=min(4,ksz[rest]+1);a++)
    for(int b0=a-1;b0<=min(7,ksz[rest]);b0++){
      int64_t value0=h[rest][a-1][b0];if(value0==NEG)continue;
      for(int b1=1;b1<=min(8-b0,ksz[sub]);b1++){
       if(g[sub][b1]==NEG)continue;
       auto val=value0+c[sub]+g[sub][b1]; int b=b0+b1;
       if(val>h[s][a][b]){h[s][a][b]=val;hc[s][a][b]=sub;hb[s][a][b]=b1;}
      }
    }
  }
 }
 auto update=[](int64_t value,int s,int a,int b,int a2,int b2){if(value>best){best=value;optS=s;optA=a;optB=b;optC=a2;optD=b2;}};
 for(int a=1;a<=4;a++)for(int b=a;b<=8;b++)if(h[FULL][a][b]!=NEG)update(c[FULL]+h[FULL][a][b],FULL,a,b,0,0);
 for(int s=1;s<FULL;s+=2){int t=FULL^s;
  for(int a=1;a<=3;a++)for(int b=a;b<=7;b++)if(h[s][a][b]!=NEG)
   for(int a2=1;a2<=4-a;a2++)for(int b2=a2;b2<=8-b;b2++)if(h[t][a2][b2]!=NEG)
    update(c[s]+c[t]+h[s][a][b]+h[t][a2][b2],s,a,b,a2,b2);
 }
 auto den=16*L, gcd0=gcd(best,den);
 cout<<"INDIVIDUAL:";
 for(int k:{2,4,8}){auto v=g[FULL][k];auto gg=gcd(v,den);cout<<" "<<v/gg<<"/"<<den/gg;}
 cout<<"\nGLOBAL="<<best/gcd0<<"/"<<den/gcd0<<" "<<(double)best/den<<"\n";
 cout<<"H:"<<optS;mid(optS,optA,optB);if(optS!=FULL){int t=FULL^optS;cout<<"\nH:"<<t;mid(t,optC,optD);}cout<<"\n";
}
