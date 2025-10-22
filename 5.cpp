#include<bits/stdc++.h>
using namespace std;

typedef long long ll;
const ll mod=1e9+7;

ll pre[200010],inpre[200010];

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

int n;

int main(){
	pre[0]=1;
	for(int i=1;i<=int(2e5);i++) pre[i]=pre[i-1]*i%mod;
	for(int i=0;i<=int(2e5);i++) inpre[i]=qpow(pre[i],mod-2);
	scanf("%d",&n);
	printf("%lld\n",(C(2*n,n)-C(2*n,n+1)+mod)%mod);
	
	return 0;
}