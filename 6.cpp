#include<bits/stdc++.h>
using namespace std;

typedef long long ll;

int n,W;
int v[100010],w[100010],m[100010];
ll dp[100010];

int main(){
  scanf("%d%d",&n,&W);
  for(int i=1;i<=n;i++) scanf("%d%d%d",&v[i],&w[i],&m[i]);
  for(int i=1;i<=n;i++){
    for(int y=0;y<w[i];y++){
      deque<pair<ll,int>> q;
      for(int x=0;x<=(W-y)/w[i];x++){
        while(q.size()&&q.front().second<x-m[i]) q.pop_front();
        int p=x*w[i]+y;
        ll nv=dp[p]-x*v[i];
        while(q.size()&&q.back().first<=nv) q.pop_back();
        q.push_back({nv,x});
        if(q.size()) dp[p]=max(dp[p],q.front().first+x*v[i]);
      }
    }
  }
  ll ans=0;
  for(int i=0;i<=W;i++) ans=max(ans,dp[i]);
  printf("%lld\n",ans);

  return 0;
}