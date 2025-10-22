#include<bits/stdc++.h>
using namespace std;

struct ll{
  int v[300010];

  ll operator + (const ll &x) const{
    ll y;
    y.v[0]=max(v[0],x.v[0]);
    for(int i=1;i<=y.v[0];i++){
      y.v[i]=v[i]+x.v[i];
      y.v[i+1]+=y.v[i]/10;
      y.v[i]%=10;
    }
    while(y.v[y.v[0]+1]) y.v[0]++;
    return y;
  }
  friend ll& operator += (ll &x,const ll &y){x=x+y;return x;}
  ll operator * (const ll &x) const{
    ll y;
    for(int i=1;i<=v[0];i++){
      for(int j=1;j<=x.v[0];j++){
        y.v[i+j-1]+=v[i]*x.v[j];
      }
    }
    int p=0;
    while(y.v[p+1]){
      p++;
      y.v[p+1]+=y.v[p];
      y.v[p]%=10;
    }
    y.v[0]=p;
    return y;
  }
  friend ll& operator *= (ll &x,const ll &y){x=x*y;return x;}
  void print() const{if(v[0]==0)printf(0);else{for(int i=v[0];i>=1;i--)printf("%d",v[i]);}}
};

int n;
ll v[510];

int main(){
  scanf("%d",&n);
  v[0].v[0]=1;
  v[0].v[1]=1;
  v[1].v[0]=1;
  v[1].v[1]=1;
  for(int i=2;i<=n;i++){
    for(int j=0;j<i;j++){
      v[j]*v[i-j-1];
      cout<<i<<' '<<j<<' '<<i-j-1<<endl;
      v[i]+=(v[j]*v[i-j-1]);
    }
  }
  v[n].print();

  return 0;
}