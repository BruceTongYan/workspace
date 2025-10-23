#include<bits/stdc++.h>
using namespace std;

typedef long long ll;

int Seed;
inline int rnd () {
	static const int MOD = 1e9;
	return Seed = ( 1LL * Seed * 0x66CCFF % MOD + 20120712 ) % MOD;
}

int n,k,d,x,tp;
int a[10000010];
ll dp[10000010];
deque<pair<ll,int>> q;

int main(){
  scanf("%d%d%d%d%d",&n,&k,&d,&x,&tp);
  if(tp==0){
    for(int i=1;i<=n;i++) scanf("%d",&a[i]);
  }else{
    scanf("%d",&Seed);
    for(int i=1;i<=n;i++) a[i]=rnd();
  }
  dp[1]=a[1];
  q.push_back({dp[1]-d,1});
  for(int i=2;i<=n;i++){
    while(q.size()&&q.front().second<i-x) q.pop_front();
    dp[i]=q.front().first+1ll*d*(i-1)+a[i]+k;
    while(q.size()&&q.back().first>=dp[i]-1ll*d*i) q.pop_back();
    q.push_back({dp[i]-1ll*d*i,i});
  }
  // for(int i=1;i<=n;i++) cout<<dp[i]<<' ';cout<<endl;
  printf("%lld\n",dp[n]);

  return 0;
}