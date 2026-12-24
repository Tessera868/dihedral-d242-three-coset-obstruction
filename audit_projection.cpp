#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
constexpr int N=11;
using Vec=array<int,N>;
using Poly=vector<int>;
int prime;
int mod(int x){int r=x%prime;return r<0?r+prime:r;}
void trim(Poly&a){while(!a.empty()&&!a.back())a.pop_back();}
int recip(int a){for(int k=1;k<prime;k++)if(mod(k*a)==1)return k;assert(false);return 0;}
Poly mul(Poly const&a,Poly const&b){
    if(a.empty()||b.empty())return {};
    Poly c(a.size()+b.size()-1);
    for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++)c[i+j]+=a[i]*b[j];
    for(int &x:c)x=mod(x);
    trim(c);return c;
}
Poly sub(Poly a,Poly const&b){
    a.resize(max(a.size(),b.size()));
    for(size_t i=0;i<b.size();i++)a[i]=mod(a[i]-b[i]);
    trim(a);return a;
}
pair<Poly,Poly> divrem(Poly a,Poly const&b){
    assert(!b.empty());
    if(a.size()<b.size())return {{},a};
    Poly quo(a.size()-b.size()+1);
    while(a.size()>=b.size()){
        size_t shift=a.size()-b.size();
        int coeff=mod(a.back()*recip(b.back()));
        quo[shift]=coeff;
        for(size_t j=0;j<b.size();j++)a[shift+j]=mod(a[shift+j]-coeff*b[j]);
        trim(a);
    }
    trim(quo);return {quo,a};
}
Vec inverse_cyclic(Vec const&x){
    Poly a(x.begin(),x.end());trim(a);
    Poly f(N+1);f[0]=prime-1;f[N]=1;
    Poly t0{},t1{1};
    while(!a.empty()){
        auto [d,r]=divrem(f,a);
        Poly t2=sub(t0,mul(d,t1));
        f=a;a=r;t0=t1;t1=t2;
    }
    assert(f.size()==1 && f[0]!=0);
    Vec out{};
    for(size_t i=0;i<t0.size();i++)out[i%N]=mod(out[i%N]+t0[i]*recip(f[0]));
    for(int j=0;j<N;j++){
        int val=0;
        for(int i=0;i<N;i++)val+=x[i]*out[(j+N-i)%N];
        assert(mod(val)==(j==0));
    }
    return out;
}
Vec canonical_x(Vec const&x){
    Vec best=x;
    for(int u=1;u<N;u++)for(int t=0;t<N;t++){
        Vec X;
        for(int i=0;i<N;i++)X[(u*i+t)%N]=x[i];
        best=min(best,X);
    }
    return best;
}
set<Vec> x_reps(int a){
    set<Vec> out;
    // Normalize two occupied residues first. Enumerate positive integer
    // fibre weights independently and canonicalize all affine copies.
    for(int k=2;k<N;k++)for(int u=1;u<=N;u++)
      for(int v=1;v<=N;v++){
        int w=a-u-v;
        if(w<1||w>N)continue;
        Vec x{};x[0]=u;x[1]=v;x[k]=w;
        out.insert(canonical_x(x));
    }
    return out;
}
void r_rec(vector<Vec>&r,Vec&x,int k,int budget){
    if(k==N-1){
        x[k]=budget;
        // Cyclic rotation canonicalization via lexicographic comparison.
        for(int t=1;t<N;t++){
            Vec z;
            for(int j=0;j<N;j++)z[j]=x[(j+t)%N];
            if(z<x)return;
        }
        r.push_back(x);return;
    }
    for(int v=0;v<=budget;v++){
        x[k]=v;
        r_rec(r,x,k+1,budget-v);
    }
}
int main(){
    ofstream out("PROFILES.tsv");
    for(int a=9;a<=14;a++){
        int b=23-a,e=a*b-121;
        prime=(a==13?17:13);
        auto X=x_reps(a);
        vector<Vec> R;Vec r{};r_rec(R,r,0,e);
        set<pair<Vec,Vec>> profiles;
        for(auto const&x:X){
            auto ix=inverse_cyclic(x);
            int C=0;for(int u:ix)C+=11*u;
            for(auto const&rho:R){
                Vec y;
                int ys=0;bool ok=true;
                for(int j=0;j<N;j++){
                    int t=C;
                    for(int k=0;k<N;k++)t+=rho[k]*ix[(j+N-k)%N];
                    y[j]=mod(t);ys+=y[j];
                    if(y[j]>N){ok=false;break;}
                }
                if(!ok||ys!=b)continue;
                for(int j=0;j<N;j++){
                    int z=0;
                    for(int k=0;k<N;k++)z+=x[k]*y[(j+N-k)%N];
                    if(z!=11+rho[j]){ok=false;break;}
                }
                if(ok)assert(profiles.insert({x,y}).second);
            }
        }
        int trans=0,near=0,ex=0;
        for(auto const&[x,y]:profiles){
            if(all_of(y.begin(),y.end(),[](int v){return v==1;}))trans++;
            else if(all_of(y.begin(),y.end(),[](int v){return v>0;}))near++;
            else ex++;
            out<<a;
            for(int t:x)out<<'\t'<<t;
            for(int t:y)out<<'\t'<<t;
            out<<'\n';
        }
        cout<<"a "<<a<<" x representatives "<<X.size()<<" excess rotations "<<R.size()
            <<" certified profiles "<<profiles.size()<<" transversal "<<trans<<" near "<<near<<" other "<<ex<<'\n';
        const int exp[]={0,0,74,85,0,0};
        assert(profiles.size()==size_t(exp[a-9]));
        if(a==11)assert(near==70&&ex==4);
        if(a==12)assert(trans==85);
    }
}
