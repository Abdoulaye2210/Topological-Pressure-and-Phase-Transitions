/* surface_render.c: orthographic renderer for the three-dimensional figures of the series.
   Triangles with vertex normals, colours, opacity and two scalars whose level lines are drawn with constant width;
   one directional light with a soft shadow map, ambient occlusion, transparent sheets sorted in every pixel.
   Called from figtools.py; compiled with gcc -O3 -march=native -shared -fPIC -o surface_render.so surface_render.c -lm */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef float F;
#define NV 12            /* x y z, nx ny nz, r g b a, s1 s2 */
typedef struct { F z,r,g,b,a; int next; } Frag;
static inline F mx(F a,F b){return a>b?a:b;} static inline F mn(F a,F b){return a<b?a:b;}
static uint32_t rs=2463534242u; static inline F rnd(void){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return (rs>>8)*(1.0f/16777216.0f); }
/* mat: ds1 w1 ds2 w2 lr lg lb la ambient diffuse specular shininess shadow(0/1) cast(0/1) ao(0/1) reserved */
/* V: vertices in view coordinates (x right, y up, z towards the viewer), in pixels of the large buffer; L: light direction in view coordinates */
int render(int W,int H,int nt,const F*V,const int*matid,const F*mats,const F*L,F aorad,F aostr,F shsoft,F*out)
{
  rs=2463534242u;                       /* the same picture in every call */
  int N=W*H; F*Z=malloc(N*sizeof(F)),*C=calloc(N*3,sizeof(F)),*NN=calloc(N*3,sizeof(F)); uint8_t*M=calloc(N,1);
  for(int i=0;i<N;i++) Z[i]=-1e30f;
  /* shadow map in coordinates (a,b) orthogonal to L */
  F e1[3],e2[3]; { F t[3]={0,1,0}; if(fabsf(L[1])>0.9f){t[0]=1;t[1]=0;} e1[0]=t[1]*L[2]-t[2]*L[1]; e1[1]=t[2]*L[0]-t[0]*L[2]; e1[2]=t[0]*L[1]-t[1]*L[0]; F n=sqrtf(e1[0]*e1[0]+e1[1]*e1[1]+e1[2]*e1[2]); for(int k=0;k<3;k++)e1[k]/=n;
    e2[0]=L[1]*e1[2]-L[2]*e1[1]; e2[1]=L[2]*e1[0]-L[0]*e1[2]; e2[2]=L[0]*e1[1]-L[1]*e1[0]; }
  F a0=1e30f,a1=-1e30f,b0=1e30f,b1=-1e30f;
  for(int i=0;i<nt*3;i++){ const F*v=V+i*NV; F a=v[0]*e1[0]+v[1]*e1[1]+v[2]*e1[2],b=v[0]*e2[0]+v[1]*e2[1]+v[2]*e2[2]; a0=mn(a0,a);a1=mx(a1,a);b0=mn(b0,b);b1=mx(b1,b); }
  int S=3000; F ss=(S-8)/mx(a1-a0,b1-b0); F*SM=malloc((size_t)S*S*sizeof(F)); for(long i=0;i<(long)S*S;i++)SM[i]=-1e30f;
  for(int t=0;t<nt;t++){ const F*m=mats+16*matid[t]; if(m[13]<0.5f) continue; F p[3][3];
    for(int k=0;k<3;k++){ const F*v=V+(3*t+k)*NV; p[k][0]=(v[0]*e1[0]+v[1]*e1[1]+v[2]*e1[2]-a0)*ss+4; p[k][1]=(v[0]*e2[0]+v[1]*e2[1]+v[2]*e2[2]-b0)*ss+4; p[k][2]=v[0]*L[0]+v[1]*L[1]+v[2]*L[2]; }
    F d=(p[1][0]-p[0][0])*(p[2][1]-p[0][1])-(p[2][0]-p[0][0])*(p[1][1]-p[0][1]); if(fabsf(d)<1e-9f) continue;
    int x0=mx(0,floorf(mn(p[0][0],mn(p[1][0],p[2][0])))),x1=mn(S-1,ceilf(mx(p[0][0],mx(p[1][0],p[2][0])))),y0=mx(0,floorf(mn(p[0][1],mn(p[1][1],p[2][1])))),y1=mn(S-1,ceilf(mx(p[0][1],mx(p[1][1],p[2][1]))));
    for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){ F u=((x+.5f-p[0][0])*(p[2][1]-p[0][1])-(p[2][0]-p[0][0])*(y+.5f-p[0][1]))/d,w=((p[1][0]-p[0][0])*(y+.5f-p[0][1])-(x+.5f-p[0][0])*(p[1][1]-p[0][1]))/d;
      if(u<-1e-4f||w<-1e-4f||u+w>1.0001f) continue; F z=p[0][2]+u*(p[1][2]-p[0][2])+w*(p[2][2]-p[0][2]); F*q=SM+(long)y*S+x; if(z>*q)*q=z; } }
  int*head=malloc(N*sizeof(int)); for(int i=0;i<N;i++)head[i]=-1; int cap=1<<22,nf=0; Frag*Fr=malloc(cap*sizeof(Frag));
  for(int pass=0;pass<2;pass++) for(int t=0;t<nt;t++){ const F*m=mats+16*matid[t]; const F*a=V+3*t*NV,*b=a+NV,*c=b+NV; int tr=(a[9]<0.999f||b[9]<0.999f||c[9]<0.999f); if(tr!=pass) continue;
    F d=(b[0]-a[0])*(c[1]-a[1])-(c[0]-a[0])*(b[1]-a[1]); if(fabsf(d)<1e-9f) continue;
    int x0=mx(0,floorf(mn(a[0],mn(b[0],c[0]))-.5f)),x1=mn(W-1,ceilf(mx(a[0],mx(b[0],c[0])))),y0=mx(0,floorf(mn(a[1],mn(b[1],c[1]))-.5f)),y1=mn(H-1,ceilf(mx(a[1],mx(b[1],c[1]))));
    F g[2]; for(int k=0;k<2;k++){ F s0=a[10+k],s1=b[10+k]-s0,s2=c[10+k]-s0; F gx=(s1*(c[1]-a[1])-s2*(b[1]-a[1]))/d,gy=(s2*(b[0]-a[0])-s1*(c[0]-a[0]))/d; g[k]=sqrtf(gx*gx+gy*gy)+1e-20f; }
    for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){ F px=x+.5f-a[0],py=y+.5f-a[1]; F u=(px*(c[1]-a[1])-(c[0]-a[0])*py)/d,w=((b[0]-a[0])*py-px*(b[1]-a[1]))/d; if(u<-1e-5f||w<-1e-5f||u+w>1.00001f) continue;
      int i=y*W+x; F z=a[2]+u*(b[2]-a[2])+w*(c[2]-a[2]); if(z<=Z[i]) continue; F q[NV]; for(int k=3;k<NV;k++) q[k]=a[k]+u*(b[k]-a[k])+w*(c[k]-a[k]);
      F n=1.f/sqrtf(q[3]*q[3]+q[4]*q[4]+q[5]*q[5]+1e-20f); q[3]*=n;q[4]*=n;q[5]*=n; if(q[5]<0){q[3]=-q[3];q[4]=-q[4];q[5]=-q[5];}
      F r=q[6],gg=q[7],bb=q[8],al=q[9];
      for(int k=0;k<2;k++){ F ds=m[2*k],wd=m[2*k+1]; if(ds>0){ F s=q[10+k]/ds; F dist=fabsf(s-roundf(s))*ds/g[k]; if(dist<wd*.5f){ F la=m[7]; r=r*(1-la)+m[4]*la; gg=gg*(1-la)+m[5]*la; bb=bb*(1-la)+m[6]*la; al=mx(al,la*0.9f+al*(1-la)); } } }
      F nl=q[3]*L[0]+q[4]*L[1]+q[5]*L[2],sh=1; 
      if(m[12]>.5f){ F X=x+.5f,Y=y+.5f; F sa=((X*e1[0]+Y*e1[1]+z*e1[2])-a0)*ss+4,sb=((X*e2[0]+Y*e2[1]+z*e2[2])-b0)*ss+4,sz=X*L[0]+Y*L[1]+z*L[2]; int hit=0; const int K=10; F bias=(2.5f+3.0f*shsoft)/ss*(1.2f+2.5f*sqrtf(mx(0,1-nl*nl))/mx(.15f,nl));
        for(int k=0;k<K;k++){ F ang=6.2831853f*rnd(),rad=shsoft*sqrtf(rnd()); int ix=(int)(sa+rad*cosf(ang)),iy=(int)(sb+rad*sinf(ang)); if(ix<0||iy<0||ix>=S||iy>=S) continue; if(SM[(long)iy*S+ix]>sz+bias) hit++; } sh=1.f-(F)hit/K; }
      F df=mx(0,nl); F hx=L[0],hy=L[1],hz=L[2]+1; F hn=1.f/sqrtf(hx*hx+hy*hy+hz*hz); F nh=mx(0,(q[3]*hx+q[4]*hy+q[5]*hz)*hn); F sp=m[10]*powf(nh,m[11])*sh; F li=m[8]+m[9]*df*sh;
      r=r*li+sp; gg=gg*li+sp; bb=bb*li+sp;
      if(!pass){ Z[i]=z; C[3*i]=r;C[3*i+1]=gg;C[3*i+2]=bb; NN[3*i]=q[3];NN[3*i+1]=q[4];NN[3*i+2]=q[5]; M[i]=m[14]>.5f?2:1; }
      else { if(nf==cap){cap*=2;Fr=realloc(Fr,cap*sizeof(Frag));} Fr[nf]=(Frag){z,r,gg,bb,al,head[i]}; head[i]=nf++; } } }
  /* ambient occlusion on the opaque layer */
  if(aostr>0&&aorad>0){ F*A=malloc(N*sizeof(F)); const int K=14;
    for(int y=0;y<H;y++)for(int x=0;x<W;x++){ int i=y*W+x; A[i]=1; if(M[i]!=2) continue; F oc=0; F nx=NN[3*i],ny=NN[3*i+1],nz=NN[3*i+2];
      for(int k=0;k<K;k++){ F u=2*rnd()-1,ph=6.2831853f*rnd(),q=sqrtf(1-u*u); F dx=q*cosf(ph),dy=q*sinf(ph),dz=u; if(dx*nx+dy*ny+dz*nz<0){dx=-dx;dy=-dy;dz=-dz;} F R=aorad*(0.05f+0.95f*rnd()); int X=(int)(x+R*dx),Y=(int)(y+R*dy); if(X<0||Y<0||X>=W||Y>=H) continue; int j=Y*W+X; F zz=Z[i]+R*dz; if(Z[j]>zz+0.02f*aorad&&Z[j]-zz<1.6f*aorad) oc+=1; }
      A[i]=1-aostr*oc/K; }
    for(int i=0;i<N;i++) for(int k=0;k<3;k++) C[3*i+k]*=A[i]; free(A); }
  for(int i=0;i<N;i++){ F r=C[3*i],g=C[3*i+1],b=C[3*i+2],al=M[i]?1:0; r*=al;g*=al;b*=al; int id[64],n=0; for(int k=head[i];k>=0&&n<64;k=Fr[k].next) id[n++]=k;
    for(int u=1;u<n;u++){ int v=id[u],w=u-1; while(w>=0&&Fr[id[w]].z>Fr[v].z){id[w+1]=id[w];w--;} id[w+1]=v; }
    for(int k=0;k<n;k++){ Frag*f=Fr+id[k]; r=f->r*f->a+r*(1-f->a); g=f->g*f->a+g*(1-f->a); b=f->b*f->a+b*(1-f->a); al=f->a+al*(1-f->a); }
    out[4*i]=r;out[4*i+1]=g;out[4*i+2]=b;out[4*i+3]=al; }
  free(Z);free(C);free(NN);free(M);free(SM);free(head);free(Fr); return nf; }
