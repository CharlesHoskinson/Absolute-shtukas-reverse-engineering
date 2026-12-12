// All ordered AHE14 interior lifts on 1/8 <= L/H <= 1/4 through 2^26.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using i64 = int64_t;
static i64 inv(i64 a, i64 b) {
    i64 m=b, x=1, y=0;
    while (b) {
        i64 q=a/b;
        a-=q*b; swap(a,b);
        x-=q*y; swap(x,y);
    }
    if (a!=1) throw 1;
    return (x%m+m)%m;
}
int main() {
    constexpr int X=1<<26;
    vector<int> d(X+1,1);
    for (int p=3;p<=X;p+=2)
        if (d[p]==1) for (int n=p;n<=X;n+=p) d[n]*=p;
    for (int n=2;n<=X;n+=2) d[n]*=n%16?0:(n%32?4:8);
    cout<<"L\tH\tu\n";
    for(int low=16;low<=X;low*=2) {
        int high=min(X,2*low-1);
        vector<pair<int,int>> left;
        for(int l=(low+7)/8;l<=high/4;l++) if(d[l]) left.emplace_back(d[l],l);
        sort(left.begin(),left.end());
        for(int h=low;h<=high;h++) if(d[h]) {
            int D=h/d[h];
            for(auto [a,l]: left) {
                if(a>=D) break;
                if(8*l<h || 4*l>h) continue;
                int b=d[h-l];
                if(!b || a+b>D || gcd(l,h)>1) continue;
                i64 k=(inv(a,b)*D)%b;
                for(i64 j=(k?k:b)*a;j<D;j+=i64(a)*b)
                    cout<<l<<'\t'<<h<<'\t'<<j*d[h]<<'\n';
            }
        }
        cerr<<high<<" finished\n";
    }
}
