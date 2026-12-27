/* BP-only experiment: same frozen BP numerical policy, no OSD. */
#ifndef BR_FP_BITS
#define BR_FP_BITS 16
#endif
#ifndef BR_LLR_CAP
#define BR_LLR_CAP 256
#endif
#ifndef BR_ADAPTIVE_ALPHA
#define BR_ADAPTIVE_ALPHA 0
#endif
#ifndef BR_EARLY_STOP
#define BR_EARLY_STOP 0
#endif
/* Native, streaming Bravyi-circuit sampler and horizontal layered NMS.
 * Fault occurrences are sampled at physical locations; X/Z share each fault.
 * GCC: -O3 -fopenmp -std=gnu11 -lm. No device simulation in this executable.
 */
#define _GNU_SOURCE
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include <time.h>
#include <omp.h>
#include <unistd.h>

/* Compile-time numerical profiles. Defaults preserve the historical Q8 run. */
#ifndef BR_FP_BITS
#define BR_FP_BITS 8
#endif
#ifndef BR_LLR_CAP
#define BR_LLR_CAP 0
#endif
#ifndef BR_ADAPTIVE_ALPHA
#define BR_ADAPTIVE_ALPHA 0
#endif
#ifndef BR_EARLY_STOP
#define BR_EARLY_STOP 0
#endif
#if BR_FP_BITS < 8 || BR_FP_BITS > 16 || BR_LLR_CAP < 0
#error Invalid fixed-point policy
#endif
#define BR_SCALE (1u << BR_FP_BITS)
#define BR_CAP_UNITS ((int64_t)BR_LLR_CAP * BR_SCALE)

#define MAGIC 0x42524331u
typedef struct {uint32_t nc,nv,ne,no,nl,ng,degree;uint32_t *off,*ev,*lo,*lv,*groups;int32_t *prior;double *prob;} Graph;
typedef struct {uint32_t n;uint32_t *bits;} Signature;
typedef struct {Signature b[4];} Fault;
typedef struct {uint32_t shape[4],count[4],nout;double probability[4];Fault *events[4];} Faults;
typedef struct {int32_t *post,*c2v,*q;double *fp,*fm,*fq;uint8_t *sample;uint64_t peak;uint32_t fi,di,fd,dd;uint64_t clips;} Workspace;

void br_numeric_policy(uint32_t*out){out[0]=BR_FP_BITS;out[1]=BR_LLR_CAP;out[2]=BR_ADAPTIVE_ALPHA;out[3]=BR_EARLY_STOP;}

static void *alloc(size_t n){void *p=calloc(n?n:1,1);if(!p){perror("calloc");exit(2);}return p;}
static void readn(void*p,size_t n,FILE*f){if(fread(p,1,n,f)!=n){fprintf(stderr,"truncated workload\n");exit(2);}}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC_RAW,&t);return t.tv_sec+t.tv_nsec*1e-9;}
static uint64_t fingerprint(const void*data,size_t n){const uint8_t*p=data;uint64_t v=UINT64_C(14695981039346656037);for(size_t i=0;i<n;i++){v^=p[i];v*=UINT64_C(1099511628211);}return v;}

Graph *br_graph_load(const char*path){
 FILE*f=fopen(path,"rb");if(!f){perror(path);return NULL;}uint32_t h[8];readn(h,sizeof h,f);
 if(h[0]!=MAGIC){fprintf(stderr,"bad graph magic\n");exit(2);}Graph*g=alloc(sizeof *g);
 g->nc=h[1];g->nv=h[2];g->ne=h[3];g->no=h[4];g->nl=h[5];g->ng=h[6];g->degree=h[7];
 #define RD(field,type,count) g->field=alloc(sizeof(type)*(count));readn(g->field,sizeof(type)*(count),f)
 RD(off,uint32_t,g->nc+1);RD(ev,uint32_t,g->ne);RD(prior,int32_t,g->nv);RD(prob,double,g->nv);
 RD(lo,uint32_t,g->no+1);RD(lv,uint32_t,g->nl);RD(groups,uint32_t,g->ng+1);
 #undef RD
 fclose(f);
#if BR_FP_BITS != 8 || BR_LLR_CAP > 0
 uint32_t*degree=alloc(g->nv*sizeof(uint32_t));
 for(uint32_t e=0;e<g->ne;e++){if(g->ev[e]>=g->nv)exit(2);degree[g->ev[e]]++;}
 for(uint32_t v=0;v<g->nv;v++){
  if(!(g->prob[v]>0&&g->prob[v]<.5)){fprintf(stderr,"invalid graph prior\n");exit(2);}
  double llr=log((1-g->prob[v])/g->prob[v]);
  if(BR_LLR_CAP&&llr>BR_LLR_CAP)llr=BR_LLR_CAP;
  double scaled=floor(llr*BR_SCALE);
  if(scaled>INT32_MAX)exit(3);g->prior[v]=(int32_t)scaled;
  /* Bound posterior AND post-old_message before using int32 on a DPU.
   * Only C2V messages are clipped; posterior=sum(prior,C2V) is preserved. */
  if(BR_LLR_CAP&&(degree[v]+2ull)*BR_CAP_UNITS>INT32_MAX){fprintf(stderr,"graph exceeds safe numeric-policy bound\n");exit(3);}
 }
 free(degree);
#endif
 return g;
}
Faults *br_faults_load(const char*path){
 FILE*f=fopen(path,"rb");if(!f){perror(path);return NULL;}uint32_t h[9];readn(h,sizeof h,f);
 if(h[0]!=MAGIC)exit(2);Faults*s=alloc(sizeof *s);memcpy(s->shape,h+1,16);memcpy(s->count,h+5,16);
 for(int i=0;i<4;i++)s->nout+=s->shape[i];readn(s->probability,32,f);
 for(int k=0;k<4;k++){s->events[k]=alloc(s->count[k]*sizeof(Fault));for(uint32_t i=0;i<s->count[k];i++)for(int b=0;b<4;b++){
  Signature*v=&s->events[k][i].b[b];readn(&v->n,4,f);v->bits=alloc(4*v->n);readn(v->bits,4*v->n,f);
  for(uint32_t j=0;j<v->n;j++)if(v->bits[j]>=s->nout)exit(2);
 }}fclose(f);return s;
}
static uint64_t next64(uint64_t*s){uint64_t z=(*s+=UINT64_C(0x9e3779b97f4a7c15));z=(z^(z>>30))*UINT64_C(0xbf58476d1ce4e5b9);z=(z^(z>>27))*UINT64_C(0x94d049bb133111eb);return z^(z>>31);}
static double uniform(uint64_t*s){return ((next64(s)>>11)+0.5)*0x1p-53;}
static unsigned bounded(uint64_t*s,unsigned n){uint64_t r,t=-(uint64_t)n%n;do{r=next64(s);}while(r<t);return r%n;}
static void xor_signature(uint8_t*out,Signature*v){for(uint32_t i=0;i<v->n;i++)out[v->bits[i]]^=1;}
void br_sample(Faults*f,uint64_t seed,uint64_t trial,uint8_t*out){
 memset(out,0,f->nout);uint64_t rng=seed^(trial*UINT64_C(0xd1342543de82ef95));next64(&rng);
 for(int k=0;k<4;k++){
  double p=f->probability[k];if(p<=0)continue;double lp=log1p(-p);uint64_t i=0;
  while(i<f->count[k]){
   double skip=floor(log(uniform(&rng))/lp);
   if(skip>(double)(f->count[k]-i))break;i+=(uint64_t)skip;if(i>=f->count[k])break;
   unsigned pauli=1+bounded(&rng,k==0?15:k==1?3:1);
   for(int b=0;b<4;b++)if(pauli&(1u<<b))xor_signature(out,&f->events[k][i].b[b]);
   i++;
  }
 }
}
static Workspace workspace(Graph*g,uint32_t sample_bytes){
 Workspace w={0};w.post=alloc(g->nv*4);w.c2v=alloc(g->ne*4);w.q=alloc(g->degree*4);
 w.fp=alloc(g->nv*8);w.fm=alloc(g->ne*8);w.fq=alloc(g->degree*8);w.sample=alloc(sample_bytes);return w;
}
#ifndef BR_VERIFY_I32
#define BR_VERIFY_I32 1
#endif
static inline __attribute__((always_inline)) int32_t checked(int64_t v,Workspace*w){
#if BR_VERIFY_I32
 uint64_t a=v<0?(uint64_t)(-v):(uint64_t)v;if(a>w->peak)w->peak=a;
 if(v>INT32_MAX||v<-(int64_t)INT32_MAX){fprintf(stderr,"Q%d int32/absolute-value overflow: %lld\n",BR_FP_BITS,(long long)v);exit(3);}return v;}
#else
 (void)w;return (int32_t)v;}
#endif
static void init_fixed(Graph*g,Workspace*w){memcpy(w->post,g->prior,4*g->nv);memset(w->c2v,0,4*g->ne);w->fi=w->fd=0;w->clips=0;}
static int fixed_consistent(Graph*g,Workspace*w,const uint8_t*s){
 for(uint32_t c=0;c<g->nc;c++){int p=s[c];for(uint32_t e=g->off[c];e<g->off[c+1];e++)p^=w->post[g->ev[e]]<=0;if(p)return 0;}return 1;
}
static void fixed_iteration(Graph*g,Workspace*w,const uint8_t*syn,int anum,int aden){
 if(BR_EARLY_STOP&&w->fd)return;w->fi++;
 int ashift=-1;if(aden>0&&!(aden&(aden-1))){ashift=0;while((1<<ashift)!=aden)ashift++;}
 for(uint32_t c=0;c<g->nc;c++){
  uint32_t start=g->off[c],end=g->off[c+1],degree=end-start;if(!degree)continue;
  int parity=syn[c];int64_t minimum=INT64_MAX,second=INT64_MAX;uint32_t pos=0;
  for(uint32_t j=0;j<degree;j++){
   uint32_t e=start+j,v=g->ev[e];int32_t q=checked((int64_t)w->post[v]-w->c2v[e],w);w->q[j]=q;
   parity^=q<0;int64_t a=q<0?-(int64_t)q:q;
   if(a<minimum){second=minimum;minimum=a;pos=j;}else if(a<second)second=a;
  }
  for(uint32_t j=0;j<degree;j++){
   int64_t a=125ll*BR_SCALE;
   if(degree>1){int64_t value=j==pos?second:minimum;
    if(BR_ADAPTIVE_ALPHA){unsigned shift=w->fi<16?w->fi:16;a=value-(value>>shift)-((value&((1u<<shift)-1))!=0);}
    else{int64_t product=value*anum;a=ashift>=0?product>>ashift:product/aden;}}
   if(BR_LLR_CAP&&a>BR_CAP_UNITS){a=BR_CAP_UNITS;w->clips++;}
   int64_t msg=(parity^(w->q[j]<0))?-a:a;uint32_t e=start+j;
   w->c2v[e]=checked(msg,w);w->post[g->ev[e]]=checked((int64_t)w->q[j]+msg,w);
  }
 }
 if(BR_EARLY_STOP)w->fd=fixed_consistent(g,w,syn);
}
static int check_fixed(Graph*g,Workspace*w,const uint8_t*syn,const uint8_t*obs,int*bad_syn,int*bad_obs){
 int s=0,l=0;for(uint32_t c=0;c<g->nc&&!s;c++){int v=0;for(uint32_t e=g->off[c];e<g->off[c+1];e++)v^=w->post[g->ev[e]]<=0;s|=v!=syn[c];}
 for(uint32_t o=0;o<g->no&&!l;o++){int v=0;for(uint32_t j=g->lo[o];j<g->lo[o+1];j++)v^=w->post[g->lv[j]]<=0;l|=v!=obs[o];}
 if(bad_syn)*bad_syn=s;if(bad_obs)*bad_obs=l;return s||l;
}
void br_decode_fixed(Graph*g,const uint8_t*syn,int iterations,int anum,int aden,int32_t*out){
 Workspace w=workspace(g,1);init_fixed(g,&w);for(int i=0;i<iterations;i++)fixed_iteration(g,&w,syn,anum,aden);
 memcpy(out,w.post,g->nv*4);free(w.post);free(w.c2v);free(w.q);free(w.fp);free(w.fm);free(w.fq);free(w.sample);
}
void br_decode_fixed_stats(Graph*g,const uint8_t*syn,int iterations,int32_t*out,uint64_t*stats){
 Workspace w=workspace(g,1);init_fixed(g,&w);for(int i=0;i<iterations;i++)fixed_iteration(g,&w,syn,3,4);
 memcpy(out,w.post,g->nv*4);stats[0]=w.fi;stats[1]=w.clips;stats[2]=w.peak;stats[3]=w.fd;
 free(w.post);free(w.c2v);free(w.q);free(w.fp);free(w.fm);free(w.fq);free(w.sample);
}
static void init_float(Graph*g,Workspace*w){for(uint32_t v=0;v<g->nv;v++){double x=log((1-g->prob[v])/g->prob[v]);w->fp[v]=BR_LLR_CAP&&x>BR_LLR_CAP?BR_LLR_CAP:x;}memset(w->fm,0,g->ne*8);w->di=w->dd=0;}
static void float_iteration(Graph*g,Workspace*w,const uint8_t*syn,double alpha,int flooding){
 if(BR_EARLY_STOP&&w->dd)return;w->di++;if(BR_ADAPTIVE_ALPHA)alpha=1.-ldexp(1.,-(int)(w->di<16?w->di:16));
 /* Flooding uses a frozen variable posterior for the complete check sweep;
  * all deltas are accumulated separately, then committed together. */
 double *delta=flooding?alloc(g->nv*8):NULL;
 for(uint32_t c=0;c<g->nc;c++){
  uint32_t a=g->off[c],b=g->off[c+1],deg=b-a;if(!deg)continue;int sign=syn[c];double m1=INFINITY,m2=INFINITY;uint32_t pos=0;
  for(uint32_t j=0;j<deg;j++){uint32_t e=a+j;double q=w->fp[g->ev[e]]-w->fm[e];w->fq[j]=q;sign^=q<0;double x=fabs(q);if(x<m1){m2=m1;m1=x;pos=j;}else if(x<m2)m2=x;}
  for(uint32_t j=0;j<deg;j++){uint32_t e=a+j,v=g->ev[e];double x=deg==1?125.0:alpha*(j==pos?m2:m1);if(BR_LLR_CAP&&x>BR_LLR_CAP)x=BR_LLR_CAP;if(sign^(w->fq[j]<0))x=-x;
   if(flooding)delta[v]+=x-w->fm[e];else w->fp[v]=w->fq[j]+x;w->fm[e]=x;
  }
 }if(flooding){for(uint32_t v=0;v<g->nv;v++)w->fp[v]+=delta[v];free(delta);}
 if(BR_EARLY_STOP){int good=1;for(uint32_t c=0;c<g->nc&&good;c++){int p=syn[c];for(uint32_t e=g->off[c];e<g->off[c+1];e++)p^=w->fp[g->ev[e]]<=0;good=!p;}w->dd=good;}
}
static int check_float_ex(Graph*g,Workspace*w,const uint8_t*s,const uint8_t*o,int*bad_syn,int*bad_obs){
 int bs=0,bo=0;
 for(uint32_t c=0;c<g->nc&&!bs;c++){int v=0;for(uint32_t e=g->off[c];e<g->off[c+1];e++)v^=w->fp[g->ev[e]]<=0;bs|=v!=s[c];}
 for(uint32_t c=0;c<g->no&&!bo;c++){int v=0;for(uint32_t j=g->lo[c];j<g->lo[c+1];j++)v^=w->fp[g->lv[j]]<=0;bo|=v!=o[c];}
 if(bad_syn)*bad_syn=bs;if(bad_obs)*bad_obs=bo;return bs||bo;
}
static int check_float(Graph*g,Workspace*w,const uint8_t*s,const uint8_t*o){return check_float_ex(g,w,s,o,NULL,NULL);}
static void pathcat(char*out,const char*dir,const char*name){snprintf(out,4096,"%s/%s",dir,name);}

int main(int argc,char**argv){
 if(argc<9){fprintf(stderr,"usage: native WORKLOAD OUTPUT MODE TRIALS SEED THREADS MAX_ITER ALPHA [REPEAT]\n");return 1;}
 const char*dir=argv[1],*output=argv[2],*mode=argv[3];uint64_t trials=strtoull(argv[4],NULL,10),seed=strtoull(argv[5],NULL,10);
 int nt=atoi(argv[6]),iters=atoi(argv[7]),anum=(int)llround(atof(argv[8])*1000000),aden=1000000;
 if(!trials||nt<1||nt>20||iters<1||iters>((BR_LLR_CAP||BR_EARLY_STOP)?10000:100)||anum<0||anum>aden)return 1;
 int aa=anum,bb=aden;while(bb){int r=aa%bb;aa=bb;bb=r;}if(aa){anum/=aa;aden/=aa;}
 char path[4096];pathcat(path,dir,"Z.graph");Graph*z=br_graph_load(path);pathcat(path,dir,"X.graph");Graph*x=br_graph_load(path);
 pathcat(path,dir,"faults.bin");Faults*f=br_faults_load(path);if(!x||!z||!f)return 2;
 if(z->nc!=f->shape[0]||x->nc!=f->shape[2]||z->no!=f->shape[1]||x->no!=f->shape[3])return 2;
 omp_set_dynamic(0);omp_set_num_threads(nt);Workspace*wz=alloc(nt*sizeof *wz),*wx=alloc(nt*sizeof *wx);
 Graph capacity=*z;if(x->nv>capacity.nv)capacity.nv=x->nv;if(x->ne>capacity.ne)capacity.ne=x->ne;if(x->degree>capacity.degree)capacity.degree=x->degree;
 for(int t=0;t<nt;t++){wz[t]=workspace(&capacity,f->nout);wx[t]=workspace(&capacity,1);}
 int accuracy_mode=!strcmp(mode,"accuracy")||!strcmp(mode,"float")||!strcmp(mode,"flooding");
 FILE*out=fopen(output,accuracy_mode?"a+":"w");if(!out){perror(output);return 2;}
 if(!strcmp(mode,"accuracy")||!strcmp(mode,"float")||!strcmp(mode,"flooding")){
  uint64_t *counts=alloc((size_t)nt*iters*8*8);double start=now();
  uint64_t recovered=0;uint64_t *candidate=alloc((size_t)iters*8*8);int seen=0;char line[1024];rewind(out);
  while(fgets(line,sizeof line,out)){
   unsigned iter;unsigned long long n,c[8];
   if(sscanf(line,"%u,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu",&iter,&n,&c[0],&c[1],&c[2],&c[3],&c[4],&c[5],&c[6],&c[7])!=10)continue;
   if(iter==1)seen=0;
   if(iter==(unsigned)seen+1&&iter<=(unsigned)iters){for(int j=0;j<8;j++)candidate[(iter-1)*8+j]=c[j];seen++;}
   if(seen==iters){recovered=n;memcpy(counts,candidate,(size_t)iters*8*8);seen=0;}
  }
  fseek(out,0,SEEK_END);
  if(ftell(out)==0)fprintf(out,"iteration,trials,z_fail,x_fail,both_fail,complete_fail,z_detector_inconsistent,x_detector_inconsistent,z_logical_mismatch,x_logical_mismatch\n");
  const uint64_t chunk=10000;
  for(uint64_t first=recovered;first<trials;first+=chunk){uint64_t stop=first+chunk;if(stop>trials)stop=trials;
   #pragma omp parallel for schedule(static)
   for(uint64_t trial=first;trial<stop;trial++){
    int t=omp_get_thread_num();Workspace*a=&wz[t],*b=&wx[t];br_sample(f,seed,trial,a->sample);
    uint8_t*sz=a->sample,*oz=sz+z->nc,*sx=oz+z->no,*ox=sx+x->nc;
    int fixed=!strcmp(mode,"accuracy");if(fixed){init_fixed(z,a);init_fixed(x,b);}else{init_float(z,a);init_float(x,b);}
    for(int i=0;i<iters;i++){
     int zs=0,zl=0,xs=0,xl=0,zf,xf;
     if(fixed){fixed_iteration(z,a,sz,anum,aden);fixed_iteration(x,b,sx,anum,aden);zf=check_fixed(z,a,sz,oz,&zs,&zl);xf=check_fixed(x,b,sx,ox,&xs,&xl);}
     else{float_iteration(z,a,sz,(double)anum/aden,!strcmp(mode,"flooding"));float_iteration(x,b,sx,(double)anum/aden,!strcmp(mode,"flooding"));zf=check_float_ex(z,a,sz,oz,&zs,&zl);xf=check_float_ex(x,b,sx,ox,&xs,&xl);}
     uint64_t*c=counts+((size_t)t*iters+i)*8;c[0]+=zf;c[1]+=xf;c[2]+=zf&&xf;c[3]+=zf||xf;c[4]+=zs;c[5]+=xs;c[6]+=zl;c[7]+=xl;
    }
   }
   for(int i=0;i<iters;i++){uint64_t c[8]={0};for(int t=0;t<nt;t++)for(int j=0;j<8;j++)c[j]+=counts[((size_t)t*iters+i)*8+j];
    fprintf(out,"%d,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n",i+1,(unsigned long long)stop,(unsigned long long)c[0],(unsigned long long)c[1],(unsigned long long)c[2],(unsigned long long)c[3],(unsigned long long)c[4],(unsigned long long)c[5],(unsigned long long)c[6],(unsigned long long)c[7]);
   }
   fflush(out);fprintf(stderr,"progress trials=%llu/%llu seconds=%.3f\n",(unsigned long long)stop,(unsigned long long)trials,now()-start);fflush(stderr);
  }
 }else if(!strcmp(mode,"timing")||!strcmp(mode,"tail")){
  int tail=!strcmp(mode,"tail");if(tail&&nt!=1)return 2;
  if(tail)fprintf(out,"trial,complete_xz_us\n");else fprintf(out,"trials,threads,iterations,decode_wall_seconds,complete_decode_per_second\n");
  size_t batch=tail?1:1024;uint8_t*buf=alloc(batch*f->nout);double seconds=0;
  for(uint64_t first=0;first<trials;first+=batch){size_t n=trials-first<batch?trials-first:batch;
   #pragma omp parallel for schedule(static)
   for(size_t i=0;i<n;i++)br_sample(f,seed,first+i,buf+i*f->nout);
   double start=now();
   #pragma omp parallel for schedule(static)
   for(size_t i=0;i<n;i++){
    int t=omp_get_thread_num();uint8_t*sz=buf+i*f->nout,*sx=sz+z->nc+z->no;init_fixed(z,&wz[t]);
    for(int j=0;j<iters;j++)fixed_iteration(z,&wz[t],sz,anum,aden);
    /* Preserve Z output while the same message workspace decodes X. Both
     * full posteriors are available at the complete-window return boundary. */
    memcpy(wx[t].post,wz[t].post,z->nv*4);
    init_fixed(x,&wz[t]);
    for(int j=0;j<iters;j++)fixed_iteration(x,&wz[t],sx,anum,aden);
    /* Keep decoder stores observable to the optimizer without running any
     * accuracy/reference work inside the timed region. No machine operation. */
    __asm__ __volatile__("" : : "r"(wx[t].post),"r"(wz[t].post) : "memory");
   }
   double elapsed=now()-start;seconds+=elapsed;if(tail)fprintf(out,"%llu,%.9f\n",(unsigned long long)first,elapsed*1e6);
   if(first%(batch*10)==0){fflush(out);fprintf(stderr,"progress trials=%llu/%llu decoder_seconds=%.3f\n",(unsigned long long)(first+n),(unsigned long long)trials,seconds);}
  }
  if(!tail)fprintf(out,"%llu,%d,%d,%.9f,%.9f\n",(unsigned long long)trials,nt,iters,seconds,trials/seconds);
  /* Output evidence is read only AFTER the accumulated decoder stopwatch. */
  if(nt==1)fprintf(stderr,"last_complete_output_fnv1a Z=%016llx X=%016llx\n",(unsigned long long)fingerprint(wx[0].post,z->nv*4),(unsigned long long)fingerprint(wz[0].post,x->nv*4));
 }else{fprintf(stderr,"unknown mode\n");return 1;}
 uint64_t peak=0;for(int t=0;t<nt;t++){if(wz[t].peak>peak)peak=wz[t].peak;if(wx[t].peak>peak)peak=wx[t].peak;}
 fprintf(stderr,"complete int32_checked_peak=%llu threads=%d\n",(unsigned long long)peak,nt);fclose(out);return 0;
}

/* Persistent independent context for paired fixed/float accuracy workers.
 * One physical fault sample is decoded by both numerical representations. */
typedef struct{Graph*z,*x;Faults*f;Workspace w;uint64_t seed;} PairContext;
PairContext *br_pair_context(const char*dir,uint64_t seed){
 PairContext*c=alloc(sizeof *c);char path[4096];pathcat(path,dir,"Z.graph");c->z=br_graph_load(path);
 pathcat(path,dir,"X.graph");c->x=br_graph_load(path);pathcat(path,dir,"faults.bin");c->f=br_faults_load(path);c->seed=seed;
 if(!c->z||!c->x||!c->f)return NULL;Graph capacity=*c->z;
 if(c->x->nv>capacity.nv)capacity.nv=c->x->nv;if(c->x->ne>capacity.ne)capacity.ne=c->x->ne;if(c->x->degree>capacity.degree)capacity.degree=c->x->degree;
 c->w=workspace(&capacity,c->f->nout);return c;
}
void br_compare_pair(PairContext*c,uint64_t trial,int iterations,uint64_t*out){
 memset(out,0,16*8);br_sample(c->f,c->seed,trial,c->w.sample);
 uint8_t*syn[2]={c->w.sample,c->w.sample+c->z->nc+c->z->no};
 uint8_t*obs[2]={syn[0]+c->z->nc,syn[1]+c->x->nc};Graph*graphs[2]={c->z,c->x};
 int fixed[2],floating[2];uint64_t bits=0,steps=0,clips=0;
 for(int component=0;component<2;component++){
  Graph*g=graphs[component];init_fixed(g,&c->w);init_float(g,&c->w);
  for(int i=0;i<iterations;i++){fixed_iteration(g,&c->w,syn[component],3,4);float_iteration(g,&c->w,syn[component],.75,0);}
  fixed[component]=check_fixed(g,&c->w,syn[component],obs[component],NULL,NULL);
  floating[component]=check_float(g,&c->w,syn[component],obs[component]);
  steps+=c->w.fi;clips+=c->w.clips;
  for(uint32_t v=0;v<g->nv;v++)bits+=(c->w.post[v]<=0)!=(c->w.fp[v]<=0);
 }
 out[0]=fixed[0];out[1]=fixed[1];out[2]=fixed[0]&&fixed[1];out[3]=fixed[0]||fixed[1];
 out[4]=floating[0];out[5]=floating[1];out[6]=floating[0]&&floating[1];out[7]=floating[0]||floating[1];
 out[8]=bits!=0;out[9]=bits;out[10]=out[3]!=out[7];out[11]=out[3]&&!out[7];out[12]=out[7]&&!out[3];out[13]=c->w.peak;
 out[14]=steps;out[15]=clips;
}
