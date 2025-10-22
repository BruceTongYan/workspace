#include<bits/stdc++.h>
using namespace std;

typedef double ll;

int n;

int main(){
  scanf("%d",&n);
  printf("%.10lf",ll(n)*ll(n+1)/ll(2*n-1)/ll(2));

  return 0;
}