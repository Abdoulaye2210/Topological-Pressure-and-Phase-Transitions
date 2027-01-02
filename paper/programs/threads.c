/* threads.c: draws families of curves as fine translucent threads.
   A curve is a list of points with a colour and a half width at every point; inside one curve the coverage of a pixel is the
   largest coverage by its segments, so that a curve has the same strength everywhere.
   mode 0: the curves are laid over each other in the given order; mode 1: weights and weighted colours are added, so that
   the order does not matter.  gcc -O3 -march=native -ffast-math -shared -fPIC -o threads.so threads.c -lm */
#include <math.h>
#include <stdlib.h>
#include <string.h>
typedef float F;
static inline F mn(F a,F b){return a<b?a:b;} static inline F mx(F a,F b){return a>b?a:b;}
/* P: x y r g b half-width per point (pixels, y downwards); start: first point of every curve (nc+1 entries); al: opacity of every curve
   img: H*W*3 (mode 0) or H*W*4 = weight, weighted colour (mode 1) */
void threads(int W,int H,int nc,const int*start,const F*P,const F*al,int mode,F*img)
{
  size_t N=(size_t)W*H; F*cov=calloc(N,sizeof(F)),*col=malloc(3*N*sizeof(F)); int cap=1<<20,n=0; int*list=malloc(cap*sizeof(int));
  for(int c=0;c<nc;c++){ n=0;
    for(int i=start[c];i+1<start[c+1];i++){ const F*a=P+6*i,*b=a+6; F dx=b[0]-a[0],dy=b[1]-a[1],l2=dx*dx+dy*dy; F hw=mx(a[5],b[5])+1;
      int x0=(int)floorf(mn(a[0],b[0])-hw),x1=(int)ceilf(mx(a[0],b[0])+hw),y0=(int)floorf(mn(a[1],b[1])-hw),y1=(int)ceilf(mx(a[1],b[1])+hw);
      if(x1<0||y1<0||x0>=W||y0>=H) continue; if(x0<0)x0=0; if(y0<0)y0=0; if(x1>=W)x1=W-1; if(y1>=H)y1=H-1;
      for(int y=y0;y<=y1;y++){ F py=y+.5f-a[1]; int xa=x0,xb=x1;
        if(l2>16&&fabsf(dy)>1e-3f){ F xc=a[0]+py*dx/dy, m=hw*sqrtf(l2)/fabsf(dy)+1; xa=mx(x0,floorf(xc-m)); xb=mn(x1,ceilf(xc+m)); }
        for(int x=xa;x<=xb;x++){ F px=x+.5f-a[0]; F t=l2>1e-12f?(px*dx+py*dy)/l2:0; t=t<0?0:(t>1?1:t); F ex=px-t*dx,ey=py-t*dy; F d=sqrtf(ex*ex+ey*ey);
          F w=a[5]+t*(b[5]-a[5]); F k=w+.5f-d; F full=mn(1,2*w); k=k<0?0:(k>full?full:k); if(k<=0) continue; size_t p=(size_t)y*W+x;
          if(k>cov[p]){ if(cov[p]==0){ if(n==cap){cap*=2;list=realloc(list,cap*sizeof(int));} list[n++]=(int)p; } cov[p]=k; for(int q=0;q<3;q++) col[3*p+q]=a[2+q]+t*(b[2+q]-a[2+q]); } } } }
    F A=al[c];
    for(int j=0;j<n;j++){ size_t p=list[j]; F k=A*cov[p]; if(mode==0){ for(int q=0;q<3;q++) img[3*p+q]+=k*(col[3*p+q]-img[3*p+q]); } else { img[4*p]+=k; for(int q=0;q<3;q++) img[4*p+1+q]+=k*col[3*p+q]; } cov[p]=0; } }
  free(cov);free(col);free(list); }
