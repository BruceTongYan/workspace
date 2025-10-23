#include<bits/stdc++.h>
using namespace std;

typedef long long ll;

int T;
int n;
int a[500010];
int m;
int maxl[500010];
bool fl[500010];
ll dp[500010];

int main(){
  scanf("%d",&T);
  while(T--){
    scanf("%d",&n);
    for(int i=1;i<=n;i++) scanf("%d",&a[i]);
    for(int i=1;i<=n;i++) maxl[i]=0,fl[i]=0;;
    scanf("%d",&m);
    for(int i=1;i<=m;i++){
      int l,r;
      scanf("%d%d",&l,&r);
      maxl[r]=max(maxl[r],l);
      fl[l-1]=1;
    }
    deque<pair<ll,int>> q;
    q.push_back({0,0});
    for(int i=1;i<=n;i++){
      dp[i]=q.front().first+a[i];
      while(q.size()&&q.front().second<maxl[i]) q.pop_front();
      while(q.size()&&q.back().first>=dp[i]) q.pop_back();
      q.push_back({dp[i],i});
    }
    ll ans=1e18;
    for(int i=n;i>=1;i--){
      if(fl[i]) break;
      ans=min(ans,dp[i]);
    }
    printf("%lld\n",ans);
  }

  return 0;
}