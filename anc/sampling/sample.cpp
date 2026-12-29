// Finite open stack. The output is used for Table 1 only.
// Coordinates stored in each layer are z+s*h_j, s the incoming step.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <string>
#include <vector>
using namespace std;
using X=array<double,3>;
using J=array<int,3>;
using V=vector<X>;
uint64_t state;
inline double rnd(){
  state+=0x9e3779b97f4a7c15ULL;
  uint64_t z=state;
  z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
  z=(z^(z>>27))*0x94d049bb133111ebULL;
  return ((z^(z>>31))>>12)*0x1p-52+0x1p-53;
}
inline double avg(const X& x){ return (x[0]+x[1]+x[2])/3; }
inline X proj(const X& x,int z,int s){
  double d=(z-s)*avg(x);
  return {s*x[0]+d,s*x[1]+d,s*x[2]+d};
}
struct Grid{
  int k,n; double a;
  vector<J> up[2],down[2];
  vector<array<J,3>> nh[2];
  int add(int p,int q,int s=1)const{
    return ((p/k+k+s*(q/k))%k)*k+(p%k+k+s*(q%k))%k;
  }
  Grid(int k,double a):k(k),n(k*k),a(a){
    J e={0,k,1};
    for(int t:{0,1}){
      int s=1-2*t;up[t].resize(n);down[t].resize(n);nh[t].resize(n);
      for(int p=0;p<n;p++) for(int j=0;j<3;j++){
        up[t][p][j]=add(p,e[j],-s);
        down[t][p][j]=add(p,e[j],s);
        for(int l=0;l<3;l++) nh[t][p][j][l]=add(down[t][p][j],e[l],-s);
      }
    }
  }
  // Clip coordinate j to the six intralayer contacts.
  inline void clip(const V& x,int t,int p,int j,double& lo,double& hi) const {
    for(int u=1;u<3;u++){
      int l=(j+u)%3;
      auto &r=x[nh[t][p][j][l]], &q=x[nh[t][p][l][j]];
      lo=max(lo,x[p][l]+r[j]-r[l]-a);
      hi=min(hi,x[p][l]+q[j]-q[l]+a);
    }
  }
};
inline double pick(double lo,double hi,bool terminal){
  assert(hi>=lo-1e-8);
  if(!terminal)return lo+rnd()*(hi-lo);
  return lo-2*log(1-rnd()*(1-exp((lo-hi)*.5)));
}
inline void outclip(const X& x,const X& cap,int s,int z,int j,double& lo,double& hi){
  if(s==z){
    if(s==1)hi=min(hi,cap[j]); else lo=max(lo,-cap[j]);
    return;
  }
  // s*x_i + (z-s)*mean(x) <= cap_i.
  X h=proj(x,z,s);
  for(int i=0;i<3;i++){
    double c=(i==j?3:-1.5)*s;
    double b=x[j]+c*(cap[i]-h[i]);
    if(c>0)hi=min(hi,b); else lo=max(lo,b);
  }
}
struct Arm{
  const Grid& g;
  int z,s=1,b=0,d;
  vector<int> t;
  vector<V> x;
  V src,alt;
  vector<double> delta;
  Arm(const Grid& g,int z,const string& w):g(g),z(z),d(w.size()),x(d,V(g.n)),src(g.n),alt(g.n),delta(g.n*d){
    assert(w[0]=='+');
    for(char c:w)t.push_back(c=='-');
    for(int i=0;i<d;i++)for(auto& v:x[i])v.fill(i+1);
  }
  void refresh(const V& u,V& dest,int sign,int shift){
    for(int p=0;p<g.n;p++)dest[g.add(shift,p,sign)]=proj(u[p],z,sign);
  }
  X cap(int i,int p)const{
    auto &e=g.up[t[i]][p];
    return {x[i][e[0]][0],x[i][e[1]][1],x[i][e[2]][2]};
  }
  void sweep(){
    int rev=rnd()<.5;
    for(int u=0;u<d;u++){
      int i=rev?d-1-u:u;
      V& y=x[i];
      auto &w=(i?x[i-1]:src);
      bool end=i==d-1, ch=i && t[i]!=t[i-1];
      int step=(end||t[i]==t[i+1])?1:-1;
      int start=int(rnd()*g.n),j0=int(rnd()*3);
      for(int q=0;q<g.n;q++){
        int p=start+q;if(p>=g.n)p-=g.n;
        auto &v=y[p]; auto &e=g.down[t[i]][p];
        X low,high{};
        for(int j=0;j<3;j++){
          auto &r=w[e[j]];
          low[j]=ch?2*avg(r)-r[j]:r[j];
        }
        if(!end)high=cap(i+1,p);
        for(int l=0;l<3;l++){
          int j=(j0+l)%3;double lo=low[j],hi=1e30;
          g.clip(y,t[i],p,j,lo,hi);
          if(!end)outclip(v,high,step,1,j,lo,hi);
          v[j]=pick(lo,hi,end);
        }
        // Extra move of the height alone.
        double lo=-1e30,hi=1e30;
        X f=proj(v,1,step);
        for(int j=0;j<3;j++){
          lo=max(lo,low[j]-v[j]); if(!end)hi=min(hi,high[j]-f[j]);
        }
        double r=pick(3*lo,3*hi,end)/3;
        for(auto &h:v)h+=r;
      }
    }
  }
  // Pair the current registration with a uniformly chosen opposite registration.
  // Keep lateral coordinates and vertical slacks above incoming maxima unchanged.
  double label(const V& u,bool take=true){
    int c=int(rnd()*g.n);refresh(u,alt,-s,c);
    double sum=0;
    for(int i=0;i<d;i++){
      bool ch=i && t[i]!=t[i-1];
      for(int p=0;p<g.n;p++){
        auto &e=g.down[t[i]][p];
        double old=-1e30,nw=-1e30;
        for(int j=0;j<3;j++){
          int r=e[j]; double a,b1;
          if(i){
            auto &v=x[i-1][r];
            a=ch?2*avg(v)-v[j]:v[j];
            b1=a+delta[(i-1)*g.n+r];
          } else {a=src[r][j];b1=alt[r][j];}
          old=max(old,a-x[i][p][j]);nw=max(nw,b1-x[i][p][j]);
        }
        delta[i*g.n+p]=nw-old;
        if(i==d-1)sum+=nw-old;
      }
    }
    double pr=1/(1+exp(1.5*sum)),rb=s*(1-2*pr);
    if(take && rnd()<pr){
      b=c;s=-s;swap(src,alt);
      for(int i=0;i<d;i++)for(int p=0;p<g.n;p++)for(double& v:x[i][p])v+=delta[i*g.n+p];
    }
    return rb;
  }
};
void center(const Grid& g,V& u,Arm& A,Arm& B){
  int start=int(rnd()*g.n);
  for(int i=0;i<g.n;i++){
    int p=(i+start)%g.n;
    auto &v=u[p];
    X ca=A.cap(0,g.add(A.b,p,A.s)),cb=B.cap(0,g.add(B.b,p,B.s));
    for(int j=0;j<3;j++){
      double lo=-1e30,hi=1e30;
      g.clip(u,0,p,j,lo,hi);
      outclip(v,ca,A.s,1,j,lo,hi);outclip(v,cb,B.s,-1,j,lo,hi);
      v[j]=pick(lo,hi,false);
    }
    double lo=-1e30,hi=1e30;
    X a=proj(v,1,A.s),b=proj(v,-1,B.s);
    for(int j=0;j<3;j++){lo=max(lo,b[j]-cb[j]);hi=min(hi,ca[j]-a[j]);}
    double r=pick(lo,hi,false);
    for(auto& y:v)y+=r;
  }
  X m{};for(auto &v:u)for(int j=0;j<3;j++)m[j]+=v[j]/g.n;
  for(auto &v:u)for(int j=0;j<3;j++)v[j]-=m[j];
  for(Arm* arm:{&A,&B})for(int i=0;i<arm->d;i++){
    X h=proj(m,arm->z,arm->s*(1-2*arm->t[i]));
    for(auto &v:arm->x[i])for(int j=0;j<3;j++)v[j]-=h[j];
  }
  A.refresh(u,A.src,A.s,A.b);B.refresh(u,B.src,B.s,B.b);
}
int main(int argc,char **argv){
  if(argc!=11){fprintf(stderr,"k a top bottom chains samples stride blocks blocksize seed\n");return 1;}
  Grid g(atoi(argv[1]),atof(argv[2]));
  int chains=atoi(argv[5]),samples=atoi(argv[6]),stride=atoi(argv[7]),nb=atoi(argv[8]),len=atoi(argv[9]);
  state=strtoull(argv[10],nullptr,10);
  for(int chain=0;chain<chains;chain++){
    V u(g.n); Arm A(g,1,argv[3]),B(g,-1,argv[4]);
    if(chain%2)B.s=-1;
    for(int rep=-1;rep<samples;rep++){
      for(int i=0;i<(rep<0?500:stride);i++){
        center(g,u,A,B);
        A.sweep();B.sweep();
        A.label(u);B.label(u);
      }
      if(rep<0)continue;
      printf("%d %d",chain,A.s*B.s);
      for(int j=0;j<nb;j++){
        double a=0,b=0,fa=0,fb=0;
        for(int i=0;i<len;i++){
          A.sweep();B.sweep();
          int l=A.s,r=B.s;
          a+=A.label(u);b+=B.label(u);
          fa+=l!=A.s;fb+=r!=B.s;
        }
        printf(" %.9g %.9g %.9g",a/len,b/len,(fa+fb)/(2*len));
      }
      puts("");
    }
  }
  fprintf(stderr,"cpu seconds %.2f\n",clock()*1./CLOCKS_PER_SEC);
  return 0;
}
