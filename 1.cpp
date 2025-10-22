#include<bits/stdc++.h>
using namespace std;

typedef long long ll;
const int mod=20100403;

ll pre[2000010],inpre[2000010];
ll qpow(ll a,ll b){ll c =1;while(b){if(b&1)c=c*a%mod;b>>=1;a=a*a%mod;}return c;}
ll C(int a,int b){return pre[a]*inpre[b]%mod*inpre[a-b]%mod;}

int n,m;

int main(){
  pre[0]=1;
  for(int i=1;i<=2e6;i++) pre[i]=pre[i-1]*i%mod;
  for(int i=0;i<=2e6;i++) inpre[i]=qpow(pre[i],mod-2);
  scanf("%d%d",&n,&m);
  printf("%lld\n",(C(n+m,n)-C(n+m,m-1)+mod)%mod);

  return 0;
}