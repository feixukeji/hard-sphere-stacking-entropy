// C++17, IEEE binary64, round to nearest, no fast math or contraction.
#include <cmath>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <ctime>
using namespace std;
static_assert(FLT_RADIX==2 && DBL_MANT_DIG==53 && FLT_EVAL_METHOD==0);
struct fail {};
void check(bool v){ if(!v) throw fail(); }
using d=double;
struct b {
 d x,e;
 b(d a=0,d r=0):x(a),e(r){}
 d lo()const {return (x-e)-(abs(x)+e+1e-70)*1e-15;}
 d hi()const {return (x+e)+(abs(x)+e+1e-70)*1e-15;}
};
inline b ball(d x,d e) {return {x,(e+abs(x)*2e-16+1e-90)*(1.+5e-15)};}
inline b operator-(b a){return {-a.x,a.e};}
inline b operator+(b a,b c){return ball(a.x+c.x,a.e+c.e);}
inline b operator-(b a,b c){return a+(-c);}
inline b operator*(b a,b c){return ball(a.x*c.x,(abs(a.x)+a.e)*c.e+a.e*abs(c.x));}
inline b inv(b a){
 d l=a.lo(); check(l>1e-40);
 return ball(1/a.x,a.e/(a.x*l));
}
inline b root(b a){
 d l=sqrt(max(0.,a.lo())),h=sqrt(max(0.,a.hi()));
 return ball(h,h-l+(h+l)*1e-15);
}

inline d mag(b a){return (abs(a.x)+a.e)*1.000000000000001+1e-90;}
struct z{b r,i;z(b a={},b v={}):r(a),i(v){}};
inline z operator+(z a,z c){return {a.r+c.r,a.i+c.i};}
inline z operator-(z a,z c){return {a.r-c.r,a.i-c.i};}
inline z operator*(z a,z c){return {a.r*c.r-a.i*c.i,a.r*c.i+a.i*c.r};}
inline z operator*(z a,b c){return {a.r*c,a.i*c};}
inline z bar(z a){return {a.r,-a.i};}
inline b norm2(z a){return a.r*a.r+a.i*a.i;}
#define FOR(j) for(int j=0;j<3;j++)
#define ALL FOR(i) FOR(j)
struct mat{
 z a[3][3];
 mat(d t=0.) {FOR(i)a[i][i].r=t;}
 z* operator[](int i){return a[i];}
 const z* operator[](int i)const{return a[i];}
};
const mat I(1);
mat operator+(const mat&a,const mat&c){mat m;ALL m[i][j]=a[i][j]+c[i][j];return m;}
mat operator-(const mat&a,const mat&c){mat m;ALL m[i][j]=a[i][j]-c[i][j];return m;}
mat operator*(const mat&a,const mat&c){
 mat m; ALL m[i][j]=a[i][0]*c[0][j]+a[i][1]*c[1][j]+a[i][2]*c[2][j];return m;
}
mat operator*(const mat&a,b c){mat m; ALL m[i][j]=a[i][j]*c;return m;}
mat conjug(const mat&a){mat m;ALL m[i][j]=bar(a[i][j]);return m;}
mat adj(const mat&a){mat m;ALL m[i][j]=bar(a[j][i]);return m;}
mat herm(mat a){
 FOR(i){a[i][i].i=0; for(int j=0;j<i;j++)a[j][i]=bar(a[i][j]);}
 return a;
}
mat center(mat m){ALL m[i][j]=z(m[i][j].r.x,m[i][j].i.x);return m;}
b tr(const mat&m){return m[0][0].r+m[1][1].r+m[2][2].r;}
// Adjugate and Sylvester test for a Hermitian matrix
mat inverse(const mat&m,b*det=nullptr){
 mat a;
 FOR(i){
   int j=(i+1)%3,k=(i+2)%3;
   a[i][i].r=m[j][j].r*m[k][k].r-norm2(m[j][k]);
   a[i][j]=m[i][k]*m[k][j]-m[i][j]*m[k][k].r;
   a[j][i]=bar(a[i][j]);
 }
 b t=m[0][0].r*a[0][0].r+(m[0][1]*a[1][0]).r+(m[0][2]*a[2][0]).r;
 check(m[0][0].r.lo()>0 && a[2][2].r.lo()>0);
 if(det)*det=t;
 return a*inv(t);
}
z phase(b t){ // exp(i*t), |t|<=2.1
 check(mag(t)<2.1);
 b c=1,s=1,v=-(t*t);
 for(int j=14;j>=1;--j){
   c=b(1)+v*c*inv(2*j*(2*j-1));
   s=b(1)+v*s*inv(2*j*(2*j+1));
 }
 return {c+b(0,1e-21),s*t+b(0,1e-21)};
}
struct model{
 mat S,H;
 model(b r,b u){
   b a=b(1.04719755119659775,3e-16)*r;
   z p[3]={phase(-a*(b(1)+u)),phase(a*(u-b(1))),phase(a*b(2))};
   mat U,Z;
   ALL{
     U[i][j]=z(b(i==j)-inv(3),inv(3));
     if(i==j)Z[i][i]=p[i];
     if(i!=j){
       b g=norm2(p[i]-p[j]);
       H[i][j].r=-g;H[i][i].r=H[i][i].r+g;
     }
   }
   S=adj(U)*Z*U;
 }
 mat step(const mat&x)const{
    const mat& s=S;
    return herm(I-s*inverse(I+H+x)*adj(s));
 }
 // Applies one Loewner enclosure. The input is real.
 mat enclose(const mat&x,int dir)const{
   mat y=step(x),h;
   ALL{h[i][j].i=y[i][j].i;y[i][j].i=0;}
   b n2=norm2(h[0][1])+norm2(h[0][2])+norm2(h[1][2]);
   if(n2.lo()>1e-24)y=y+(h*h)*(b(dir)*inv(root(n2)));
   else y=y+I*(b(dir)*root(n2));
   y=herm(y); mat v=center(y);
   d e=0; FOR(i){d a=0;FOR(j)a+=y[i][j].r.e; e=max(e,a);}
   e=e*1.000000001+2e-14;
   FOR(i){check(abs(v[i][i].r.x)<3 && e<1e-5);v[i][i].r.x+=dir*e;}
   return v;
 }
};

#include <vector>
#include <array>
mat M;
struct range { mat a,c; };
// Find the threshold for (1+x) Y - (1-x) X to become positive.
// Test elementary symmetric functions of the three generalized eigenvalue differences.
struct cutoff{
 b detx,dety,s1,s2;
 cutoff(const mat& x,const mat& y){
   mat u=inverse(x,&detx),v=inverse(y,&dety);
   s1=dety*tr(v*x);s2=detx*tr(u*y);
 }
 int test(d t) const {
   b p=b(1)+t,q=b(1)-t;
   b a=dety*p,h=s1*q;
   b c=a*3-h, e=(a*3-h*2)*p+s2*q*q;
   b f=((a-h)*p+s2*q*q)*p-detx*q*q*q;
   if(f.hi()<0||e.hi()<0||c.hi()<0)return -1;
   if(f.lo()>0&&e.lo()>0&&c.lo()>0)return 1;
   return 0;
 }
 d edge(bool high)const{
   d l=0,h=1;
   for(int i=0;i<21;i++){
     d t=.5*(l+h);
     int s=test(t);
     if(s==0){
       d a=max(0.,t-1e-7),v=min(1.,t+1e-7);
       if(a>l && test(a)<0)l=a;
       if(v<h && test(v)>0)h=v;
       break;
     }
     if(s==1)h=t;else l=t;
   }
   return high?h:l;
 }
};
// -log(1-x^2)/2
b distance(d x,bool upper){
 if(x>=.85)return upper?b(40):b(0);
 b a=b(x)*x,t=a*inv(b(2)-a),s=t*t,z=t,w=t;
 int k=x<.25?3:22;
 for(int i=1;i<k;i++){w=w*s;z=z+w*inv(2*i+1);}
 if(upper)z=z+w*s*inv(1-s);
 return z;
}
using row=array<b,4>;
row solve(const mat&H,const range&x,const range&y){
 mat a=herm(H+x.a+M*y.a*M),c=herm(H+x.c+M*y.c*M);
 mat f=herm(H+conjug(x.a)+M*y.a*M),g=herm(H+conjug(x.c)+M*y.c*M);
 d loF=cutoff(f,conjug(g)).edge(false),hiH=cutoff(c,conjug(a)).edge(true);
 d hiF=cutoff(g,conjug(f)).edge(true),loH=cutoff(a,conjug(c)).edge(false);
 return {distance(loF,false),distance(hiH,true),distance(hiF,true),distance(loH,false)};
}

// Bit i-2 marks a minus sign at position i (positions 2 through 5).
int main(int argc,char**argv){
 check(argc==2 && fegetround()==FE_TONEAREST);
 ALL M[i][j].r=b(i==j)-b(2)*inv(3);
 FILE*f=fopen(argv[1],"rb"); check(f!=nullptr);
 constexpr int n=16;
 row sum[n][n];
 b extra[n];
 d x[3]; int nodes=0;
 while(fread(x,sizeof(d),3,f)==3){
   nodes++;
   b r(x[0],x[0]*3e-16),u(x[1],x[1]*3e-16),w(x[2],x[2]*3e-16);
   check(r.lo()>.0002 && w.lo()>0);
   model m(r,u); mat a,c=I;
   for(int i=0;i<max(32,int(5/x[0]));i++){
     a=m.enclose(a,-1); c=m.enclose(c,1);
   }
   // Prepend one sign at a time, the first sign always positive.
   vector<range> v={{a,c}};
   for(int j=4;j>=0;j--){
     vector<range> s;
     for(auto&e:v){
        s.push_back({m.step(e.a),m.step(e.c)});
        if(j)s.push_back({conjug(m.step(conjug(e.a))),conjug(m.step(conjug(e.c)))});
     }
     v.swap(s);
   }
   range h={a,c};
   for(int t=0;t<10;t++){h.a=m.step(h.a); h.c=m.step(h.c);}
   for(int i=0;i<n;i++){
     auto vals=solve(m.H,v[i],h);
     extra[i]=extra[i]+(vals[0]-vals[1])*w;
     for(int j=0;j<=i;j++){
       vals=solve(m.H,v[i],v[j]);
       for(int k=0;k<4;k++)sum[i][j][k]=sum[i][j][k]+vals[k]*w;
     }
   }
 }
 check(feof(f) && nodes==5916); fclose(f);
 d lf=1,lh=1,uf=0,uh=0,gap=1;
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
   auto s=sum[i][j];
   for(auto y:s)check(isfinite(y.lo()) && isfinite(y.hi()));
   lf=min(lf,s[0].lo()); uh=max(uh,s[1].hi());
   uf=max(uf,s[2].hi()); lh=min(lh,s[3].lo());
   gap=min(gap,(s[0]-s[1]).lo());
 }
 printf("%d nodes. F [%.12g,%.12g] H [%.12g,%.12g] gap %.12g\n",nodes,lf,uf,lh,uh,gap);
 check(lf>.00138625+1e-12 && uf<.00217913-1e-12);
 check(lh>.00022831+1e-12 && uh<.00034054-1e-12 && gap>.00112590+1e-12);
 const char* words[]={"+++","++-","+-++","+-+-+","+-+--","+--+","+---"};
 const int target[]={17904,17095,14538,14385,14254,13813,13548};
 for(int j=0;j<7;j++){
   d lo=1;
   int count=0;
   for(int i=0;i<n;i++){
     bool match=true;
     for(int k=1;words[j][k];k++)
       if(words[j][k]!=(i & (1<<(k-1))?'-':'+'))match=false;
     if(match){check(isfinite(extra[i].lo())); lo=min(lo,extra[i].lo()); count++;}
   }
   check(count>0 && lo>target[j]*1e-7+1e-12);
   printf("%-5s vs ten plus signs   %.12g\n",words[j],lo);
 }
}
