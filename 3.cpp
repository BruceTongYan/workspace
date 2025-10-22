#include<bits/stdc++.h>
using namespace std;

typedef long long ll;

bool fl[4000010];
int ps[4000010],ns;
int id[4000010];
ll num[4000010];
int n,p;

int main(){
  for(int i=2;i<=4e6;i++){
    if(fl[i]==0) ps[++ns]=i,id[i]=ns;
    for(int j=1;j<=ns;j++){
      if(1ll*i*ps[j]>4e6) break;
      fl[i*ps[j]]=1;
      if(i%ps[j]==0) break;
    }
  }
  scanf("%d%d",&n,&p);
  for(int i=2;i<=n;i++){
    if(4*i-2>n+1){
      int v1=4*i-2;
      for(int j=1;j<=ns&&1ll*ps[j]*ps[j]<=v1;j++){
        while(v1%ps[j]==0){
          v1/=ps[j];
          num[j]++;
        }
      }
      if(v1!=1) num[id[v1]]++;
    }
    if((i+3)%4){
      int v2=i+1;
      for(int j=1;j<=ns&&1ll*ps[j]*ps[j]<=v2;j++){
        while(v2%ps[j]==0){
          v2/=ps[j];
          num[j]--;
        }
      }
      if(v2!=0) num[id[v2]]--;
    }
  }
  ll ans=1;
  for(int i=1;i<=ns;i++) for(int j=1;j<=num[i];j++) ans=ans*ps[i]%p;
  printf("%lld\n",ans);

  return 0;
}