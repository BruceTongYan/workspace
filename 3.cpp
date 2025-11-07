#include<bits/stdc++.h>
using namespace std;

typedef long long ll;

int id,TEST;
int N,K,T,P;
ll vl[200010][2];
ll dp1[200010][2],dp2[200010][2];

ll get(int p,int op){return dp1[p][op^1]-vl[p][op];}

void cal(int op){
  for(int i=1;i<N;i++) dp2[i][op]=-1e18;
  deque<int> q;
  ll maxn=-1e18;
  for(int i=1;i<N;i++){
    while(q.size()&&i-q.front()>T){maxn=max(maxn,get(q.front(),op));q.pop_front();}
    dp2[i][op]=max(dp2[i][op],maxn+vl[i][op]);
    if(q.size()) dp2[i][op]=max(dp2[i][op],get(q.front(),op)+vl[i][op]+P);
    while(q.size()&&get(q.back(),op)<=get(i,op)){maxn=max(maxn,get(q.back(),op));q.pop_back();}
    q.push_back(i);
  }
}

int main(){
  scanf("%d%d",&id,&TEST);
  while(TEST--){
    scanf("%d%d%d%d",&N,&K,&T,&P);
    for(int i=1;i<=N;i++) scanf("%lld%lld",&vl[i][0],&vl[i][1]);
    for(int i=1;i<=N;i++) vl[i][0]+=vl[i-1][0],vl[i][1]+=vl[i-1][1];
    ll ans=max(vl[N][0],vl[N][1]);
    if(K==0){
      printf("%lld\n",ans);
      continue;
    }
    for(int i=1;i<N;i++) dp1[i][0]=vl[i][0],dp1[i][1]=vl[i][1];
    for(int i=1;i<N;i++) ans=max({ans,dp1[i][0]+vl[N][1]-vl[i][1],dp1[i][1]+vl[N][0]-vl[i][0]});
    for(int i=2;i<=K;i++){
      cal(0),cal(1);
      for(int j=1;j<N;j++){
        dp1[j][0]=dp2[j][0],dp1[j][1]=dp2[j][1];
        ans=max({ans,dp1[j][0]+vl[N][1]-vl[j][1],dp1[j][1]+vl[N][0]-vl[j][0]});
      }
    }
    printf("%lld\n",ans);
  }

  return 0;
}