#include<bits/stdc++.h>
using namespace std;

typedef long long ll;
const ll mod=998244353;

ll pre[1000010],inpre[1000010];

ll qpow(ll a,ll b){
	ll c=1;
	while(b){
		if(b&1) c=c*a%mod;
		b>>=1;
		a=a*a%mod;
	}
	return c;
}

ll C(int a,int b){return pre[a]*inpre[a-b]%mod*inpre[b]%mod;}

ll pv[1000010];

int n,k;

int main(){
	pre[0]=1;
	for(int i=1;i<=1e6;i++) pre[i]=pre[i-1]*i%mod;
	for(int i=0;i<=1e6;i++) inpre[i]=qpow(pre[i],mod-2);
	scanf("%d%d",&n,&k);
	for(int i=0;i<=1e6;i++) pv[i]=qpow(i,n);
	k=n-k;
	ll ans=0;
	for(int i=0;i<=k;i++){
		int p=((k-i)&1)?-1:1;
		ans=(ans+pv[i]*inpre[i]%mod*inpre[k-i]%mod*p+mod)%mod;
	}
	printf("%lld\n",ans);
	
	return 0;
}