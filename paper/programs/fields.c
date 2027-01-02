/* fields.c: densities and counting functions on grids, for the figures of Parts III and IV.
   gcc -O3 -march=native -ffast-math -shared -fPIC -o fields.so fields.c -lm */
#include <math.h>
#include <stdint.h>
#define P2 6.283185307179586476925286766559
static inline double wrap(double t){ return t-floor(t); }
/* f(x,y) = (2x + y + d/(2 pi) sin 2 pi x, x + y) mod 1, det Df = 1 + d cos 2 pi x.
   dir = 1: logarithm of the density of f^n_* Lebesgue, - sum_{k=1}^n log det Df(f^{-k}z);
   dir = -1: the same for the inverse, sum_{k=0}^{n-1} log det Df(f^k z).  M x M pixels, s x s points in every pixel, rows upwards;
   the mean of the density over the points is taken before the logarithm. */
static double Tab[8194];
static void inverse_table(double d){ double a=d/P2; for(int i=0;i<=8192;i++){ double c=i/8192.,lo=c-.2,hi=c+.2; for(int k=0;k<60;k++){ double m=(lo+hi)/2; if(m+a*sin(P2*m)<c) lo=m; else hi=m; } Tab[i]=(lo+hi)/2; } Tab[8193]=Tab[1]+1; }
static inline double solve(double c,double d){ double a=d/P2,q=c*8192; int j=(int)q; double r=Tab[j]+(q-j)*(Tab[j+1]-Tab[j]); for(int k=0;k<3;k++) r-=(r+a*sin(P2*r)-c)/(1+d*cos(P2*r)); return r; }
void srb(double d,int dir,int n,int M,int s,double x0,double y0,double w,float*out){
  inverse_table(d);
  #pragma omp parallel for schedule(dynamic,8)
  for(int q=0;q<M;q++) for(int p=0;p<M;p++){ double sum=0;
    for(int b=0;b<s;b++) for(int a=0;a<s;a++){ double x=wrap(x0+w*(p+(a+.5)/s)/M),y=wrap(y0+w*(q+(b+.5)/s)/M),l=0;
      if(dir>0) for(int k=0;k<n;k++){ double c=wrap(x-y),r=solve(c,d),yy=y-r; x=wrap(r); y=wrap(yy); l-=log(1+d*cos(P2*x)); }
      else for(int k=0;k<n;k++){ l+=log(1+d*cos(P2*x)); double u=2*x+y+d/P2*sin(P2*x),v=x+y; x=wrap(u); y=wrap(v); }
      sum+=exp(l); }
    out[(long)q*M+p]=(float)log(sum/(s*s)); } }
/* Henon map f(x,y) = (a - x^2 + r y, r x) with r = sqrt(b); counts of the iterates which stay in |x| <= R, |y| <= r R:
   dir = 1 forward, dir = -1 backward, at most n; mean over s x s points */
void stay(double a,double r,double R,int dir,int n,int W,int H,int s,double x0,double x1,double y0,double y1,float*out){
  for(int q=0;q<H;q++) for(int p=0;p<W;p++){ double sum=0;
    for(int v=0;v<s;v++) for(int u=0;u<s;u++){ double x=x0+(x1-x0)*(p+(u+.5)/s)/W,y=y0+(y1-y0)*(q+(v+.5)/s)/H; int k=0;
      while(k<n){ double X,Y; if(dir>0){ X=a-x*x+r*y; Y=r*x; } else { X=y/r; Y=(x-a+X*X)/r; } if(fabs(X)>R||fabs(Y)>r*R) break; x=X;y=Y;k++; }
      sum+=k; }
    out[(long)q*W+p]=(float)(sum/(s*s)); } }
/* numbers N_n of the symbols 0 among the first n symbols of m independent sequences of the stationary Markov chain with the
   transition probabilities 0->0: p, 0->1: 1-p, 1->0: 1 and the probability q of the symbol 0, at the times T[0] < ... < T[k-1] */
static inline uint64_t rotl(uint64_t x,int k){ return (x<<k)|(x>>(64-k)); }
void visits(int m,double p,double q,const int*T,int k,uint64_t seed,int*out){
  #pragma omp parallel for schedule(dynamic,4)
  for(int i=0;i<m;i++){ uint64_t s[4],z=seed+0x9E3779B97F4A7C15ull*(4*(uint64_t)i+1);
    for(int j=0;j<4;j++){ z+=0x9E3779B97F4A7C15ull; uint64_t y=z; y=(y^(y>>30))*0xBF58476D1CE4E5B9ull; y=(y^(y>>27))*0x94D049BB133111EBull; s[j]=y^(y>>31); }
    uint64_t cut=(uint64_t)(p*18446744073709551615.0),c0=(uint64_t)(q*18446744073709551615.0); int state=0,N=0,j=0;
    for(int n=1;j<k;n++){ uint64_t r=rotl(s[0]+s[3],23)+s[0],t=s[1]<<17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45);
      state = n==1 ? r>=c0 : (state ? 0 : r>=cut); N+=!state; if(n==T[j]) out[(long)i*k+j++]=N; } } }
/* density proportional to exp(sum_{|k| <= n} b cos(2 pi (C^k z)_1)), C = (2 1; 1 1), on the unit square: mean over s x s points of
   exp(sum - top) in every pixel, rows upwards */
void weights(double b,int n,int M,int s,double top,float*out){
  #pragma omp parallel for schedule(dynamic,8)
  for(int q=0;q<M;q++) for(int p=0;p<M;p++){ double sum=0;
    for(int v=0;v<s;v++) for(int u=0;u<s;u++){ double x=(p+(u+.5)/s)/M,y=(q+(v+.5)/s)/M,t=cos(P2*x),a=x,c=y;
      for(int k=0;k<n;k++){ double e=wrap(2*a+c); c=wrap(a+c); a=e; t+=cos(P2*a); }
      a=x;c=y; for(int k=0;k<n;k++){ double e=wrap(a-c); c=wrap(2*c-a); a=e; t+=cos(P2*a); }
      sum+=exp(b*t-top); }
    out[(long)q*M+p]=(float)(sum/(s*s)); } }
/* argument (in turns, 0 ... 1) and natural logarithm of the modulus of prod_j (1 - w_j/z) at the centres of the pixels, rows upwards */
void phase(int n,const double*w,double x0,double x1,double y0,double y1,int W,int H,float*arg,float*mod){
  #pragma omp parallel for schedule(dynamic,8)
  for(int q=0;q<H;q++) for(int p=0;p<W;p++){
    double x=x0+(x1-x0)*(p+.5)/W,y=y0+(y1-y0)*(q+.5)/H,r=x*x+y*y,ix=x/r,iy=-y/r,a=1,b=0,l=0;
    for(int j=0;j<n;j++){ double u=1-(w[2*j]*ix-w[2*j+1]*iy),v=-(w[2*j]*iy+w[2*j+1]*ix),c=a*u-b*v; b=a*v+b*u; a=c;
      if((j&15)==15){ double m=hypot(a,b)+1e-300; l+=log(m); a/=m; b/=m; } }
    double t=atan2(b,a)/P2; arg[(long)q*W+p]=(float)(t-floor(t)); mod[(long)q*W+p]=(float)(l+log(hypot(a,b)+1e-300)); } }
