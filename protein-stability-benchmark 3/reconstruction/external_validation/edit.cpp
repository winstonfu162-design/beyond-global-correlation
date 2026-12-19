#include <iostream>
#include <string>
#include <vector>
#include <algorithm>
using namespace std;
int main(){string a,b;while(cin>>a>>b){vector<int> v(b.size()+1), w(b.size()+1);for(int j=0;j<=b.size();j++)v[j]=j;for(int i=1;i<=a.size();i++){w[0]=i;for(int j=1;j<=b.size();j++)w[j]=min({w[j-1]+1,v[j]+1,v[j-1]+(a[i-1]!=b[j-1])});v.swap(w);}cout<<v.back()<<'\n';}}
