// Fresh finite verification of the discrete order-6 and order-8 claims.
// Reorders tests: impose two-site parity before the grouped quantiles,
// tabulate all directional bounds on each residue's kth-smallest eigenvalue,
// then compare complete candidate vectors. Does not read the Python tables.
#include <algorithm>
#include <array>
#include <bitset>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
using W=array<int,7>;
using R=array<int,8>;
using Filter=bitset<128>;
static vector<Filter> signs;
int value(W const& a,int x){
    int z=0;
    for(int i=0;i<7;++i) if(x&(1<<i)) z+=a[i];
    return z;
}
void require(bool b){if(!b) throw runtime_error("sieve failure");}
void masks(W w,int i,int s){
    if(s>11) return;
    if(i==7){
        if(!s) return;
        Filter u;
        int h=value(w,127);
        for(int j=0;j<128;j++) if(2*value(w,j)<=h) u.set(j);
        signs.push_back(u);
        return;
    }
    for(int t=-2;t<=2;++t){w[i]=t;masks(w,i+1,s+t*t);}
}
map<string,int> totals;
struct Sieve{
    W a;
    int q;
    array<vector<int>,8> cells;
    R cap{};
    vector<array<int,3>> edges;
    vector<R> candidates;
    int parity=0;
    struct Bounds{
        array<vector<int>,8> lower;
        int metric=0;
    };
    map<W,Bounds> B;
    Sieve(W w,int p):a(w),q(p){
        for(int j=0;j<128;j++)cells[value(a,j)%q].push_back(j);
        for(int t=0;t<q;t++){
            Filter cell;
            for(int j:cells[t])cell.set(j);
            cap[t]=int(cell.count())/(a[0]==0?4:2);
            for(auto& f:signs) cap[t]=min(cap[t],int((f&cell).count()));
            for(int j=0;j<7;j++){
                int n=0;
                for(int x:cells[t])if(!(x&(1<<j))) n++;
                edges.push_back({t,(t+a[j])%q,n});
            }
        }
        for(int v:a) parity+=v&1;
    }
    void enumerate(int i,int gap,R r){
        if(gap<0 || accumulate(cap.begin()+i,cap.begin()+q,0)<gap) return;
        if(i>=q || i>=8){
            int odd=r[1]+r[3]+r[5]+r[7];
            if(parity==2 && odd!=12 && odd!=13)return;
            candidates.push_back(r);return;
        }
        for(int n=0;n<=cap[i];n++){
            r[i]=n;
            bool ok=true;
            for(auto [x,y,c]:edges)if(r[x]+r[y]>c){ok=false;break;}
            if(ok)enumerate(i+1,gap-n,r);
        }
    }
    void add(W x){
        W sum{},m{};
        for(int i=0;i<7;i++){sum[a[i]]+=x[i];m[a[i]]++;}
        Bounds &z=B[sum];
        z.metric=0;
        for(int i=0;i<7;i++)if(m[i])z.metric+=420*sum[i]*sum[i]/m[i];
        int mid=value(x,127);
        for(int t=0;t<q;t++){
            if(!cap[t]) continue;
            int h[43]={};
            for(int j:cells[t]) h[21+2*value(x,j)-mid]++;
            if(z.lower[t].empty())z.lower[t].assign(cap[t]+1,-100);
            int v=0;
            for(int k=1;k<=cap[t];k++){
                while(!h[v])++v;
                z.lower[t][k]=max(z.lower[t][k],v-21);
                --h[v];
            }
        }
    }
    void multisets(int j,W w){
        if(j==7){add(w);return;}
        if(a[j]==0){w[j]=0;multisets(j+1,w);return;}
        int start=(j>0 && a[j]==a[j-1])?w[j-1]:-3;
        for(int b=start;b<=3;++b){w[j]=b;multisets(j+1,w);}
    }
    bool passes(R const& r){
        for(auto const& [key,f]:B){
            W rev=key;
            for(int &v:rev) v=-v;
            auto &g=B.at(rev);
            int l=-100,u=100;
            for(int j=0;j<q;j++)if(r[j]){
                l=max(l,f.lower[j][r[j]]);
                u=min(u,-g.lower[j][r[j]]);
            }
            int d=max({0,l,-u});
            if(l>u || 59LL*420*d*d>5*f.metric)return false;
        }
        return true;
    }
    void run(){
        enumerate(0,25,{});
        if(candidates.empty())return;
        multisets(0,{});
        for(auto& r:candidates) if(passes(r)){
            string s;
            for(int j:a)s+=char('0'+j);
            totals[s]++;
            if(q==6 && s=="1122222")require(r==R{9,2,2,8,2,2,0,0});
            if(q==8){
                int first=(s=="1223444"?1:0);
                for(int j=first;j<8;j+=2)require(r[j]==3);
            }
        }
    }
};
void signatures(int q,int i,W a){
    if(i<7){
        for(int b=i?a[i-1]:0;b<=q/2;b++){
            a[i]=b;
            signatures(q,i+1,a);
        }
        return;
    }
    int odd=0,three=0;
    for(int v:a){odd+=v&1;three+=v%3!=0;}
    if(odd<2 || (q==6 && three<6))return;
    if(q==8){
        W alt=a;
        for(int &v:alt)v=min((3*v)%8,8-(3*v)%8);
        sort(alt.begin(),alt.end());
        if(alt<a)return;
    }
    Sieve(a,q).run();
}
int main(){
    masks({},0,0);
    for(int q:{6,8}){
        signatures(q,0,{});
        for(auto const&[a,n]:totals)cout<<q<<" "<<a<<" "<<n<<endl;
        if(q==6)require(totals.size()==2 && totals.at("1122222")==1 && totals.count("1222223"));
        if(q==8)require(totals==map<string,int>{{"1122444",26},{"1222344",26},{"1223444",32}});
        totals.clear();
    }
    cout<<"PASS\n";
}
