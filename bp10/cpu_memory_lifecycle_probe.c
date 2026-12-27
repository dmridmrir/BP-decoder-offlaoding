/* Memory-only instrumentation of the UNCHANGED native timing workspace layout.
 * No output of this program is eligible as decoder latency/throughput.
 */
#define main retained_native_main
#include "circuit_native.c"
#undef main

static uint64_t graph_payload(Graph*g){
 return sizeof(*g)+4ull*(g->nc+1+g->ne+g->no+1+g->nl+g->ng+1)+12ull*g->nv;
}
static uint64_t sampler_payload(Faults*f){
 uint64_t n=sizeof(*f);
 for(int k=0;k<4;k++){
  n+=f->count[k]?(uint64_t)f->count[k]*sizeof(Fault):1;
  for(uint32_t i=0;i<f->count[k];i++)for(int b=0;b<4;b++)n+=f->events[k][i].b[b].n?4ull*f->events[k][i].b[b].n:1;
 }return n;
}
static uint64_t workspace_pointers(Workspace*z,Workspace*x,int nt){
 uint64_t h=UINT64_C(14695981039346656037);
 for(int t=0;t<nt;t++)for(int b=0;b<2;b++){
  Workspace*w=b?&x[t]:&z[t];void*p[]={w->post,w->c2v,w->q,w->fp,w->fm,w->fq,w->sample};
  for(int i=0;i<7;i++){h^=(uintptr_t)p[i];h*=UINT64_C(1099511628211);}
 }return h;
}
static void snapshot(const char*phase,int iteration,uint64_t requested,uint64_t pointers){
 FILE*f=fopen("/proc/self/smaps_rollup","r");if(!f){perror("smaps_rollup");exit(2);}
 char line[1024];unsigned long long rss=0,pss=0,pc=0,pd=0,value;
 while(fgets(line,sizeof line,f)){
  if(sscanf(line,"Rss: %llu",&value)==1)rss=value;
  if(sscanf(line,"Pss: %llu",&value)==1)pss=value;
  if(sscanf(line,"Private_Clean: %llu",&value)==1)pc=value;
  if(sscanf(line,"Private_Dirty: %llu",&value)==1)pd=value;
 }fclose(f);
 printf("{\"kind\":\"phase\",\"phase\":\"%s\",\"iteration\":%d,\"rss_kib\":%llu,\"pss_kib\":%llu,\"private_kib\":%llu,\"requested_heap_payload_bytes\":%llu,\"workspace_pointer_fingerprint\":\"%016llx\"}\n",
  phase,iteration,rss,pss,pc+pd,(unsigned long long)requested,(unsigned long long)pointers);
}
int main(int argc,char**argv){
 if(argc!=6){fprintf(stderr,"usage: cpu_memory_lifecycle WORKLOAD THREADS ITERATIONS BATCH SEED\n");return 1;}
 int nt=atoi(argv[2]),iterations=atoi(argv[3]),batch=atoi(argv[4]);uint64_t seed=strtoull(argv[5],NULL,10);
 if(nt<1||nt>20||iterations<1||batch<nt)return 1;
 setvbuf(stdout,NULL,_IONBF,0);char path[4096];omp_set_dynamic(0);omp_set_num_threads(nt);
 snapshot("process_start",0,0,0);
 pathcat(path,argv[1],"Z.graph");Graph*z=br_graph_load(path);
 pathcat(path,argv[1],"X.graph");Graph*x=br_graph_load(path);
 if(!z||!x)return 2;
 uint64_t shared_graph=graph_payload(z)+graph_payload(x);snapshot("graphs_loaded",0,shared_graph,0);
 pathcat(path,argv[1],"faults.bin");Faults*f=br_faults_load(path);if(!f)return 2;
 uint64_t sampler=sampler_payload(f);snapshot("sampler_loaded",0,shared_graph+sampler,0);
 Graph capacity=*z;if(x->nv>capacity.nv)capacity.nv=x->nv;if(x->ne>capacity.ne)capacity.ne=x->ne;if(x->degree>capacity.degree)capacity.degree=x->degree;
 Workspace*wz=alloc(nt*sizeof *wz),*wx=alloc(nt*sizeof *wx);
 for(int t=0;t<nt;t++){wz[t]=workspace(&capacity,f->nout);wx[t]=workspace(&capacity,1);}
 uint64_t fixed_per_thread=8ull*(capacity.nv+capacity.ne+capacity.degree);
 uint64_t float_per_thread=16ull*(capacity.nv+capacity.ne+capacity.degree);
 uint64_t sample_per_thread=f->nout+1ull,control_per_thread=2*sizeof(Workspace);
 uint64_t reserved=shared_graph+sampler+nt*(fixed_per_thread+float_per_thread+sample_per_thread+control_per_thread);
 uint64_t pointers=workspace_pointers(wz,wx,nt);
 printf("{\"kind\":\"layout\",\"threads\":%d,\"batch_size\":%d,\"shared_graph_bytes\":%llu,\"shared_sampler_bytes\":%llu,\"per_thread_fixed_allocated_bytes\":%llu,\"per_thread_active_BP_and_saved_Z_bytes\":%llu,\"per_thread_unused_fixed_bytes\":%llu,\"per_thread_unused_FP64_bytes\":%llu,\"per_thread_unused_sample_bytes\":%llu,\"per_thread_workspace_control_bytes\":%llu,\"shared_input_batch_bytes\":%llu}\n",
  nt,batch,(unsigned long long)shared_graph,(unsigned long long)sampler,(unsigned long long)fixed_per_thread,
  (unsigned long long)(4ull*(capacity.nv+capacity.ne+capacity.degree+z->nv)),
  (unsigned long long)(fixed_per_thread-4ull*(capacity.nv+capacity.ne+capacity.degree+z->nv)),
  (unsigned long long)float_per_thread,(unsigned long long)sample_per_thread,(unsigned long long)control_per_thread,
  (unsigned long long)((uint64_t)batch*f->nout));
 snapshot("workspaces_allocated_lazy",0,reserved,pointers);
 uint8_t*buf=alloc((size_t)batch*f->nout);reserved+=(uint64_t)batch*f->nout;
 #pragma omp parallel for schedule(static)
 for(int i=0;i<batch;i++)br_sample(f,seed,(uint64_t)i,buf+(size_t)i*f->nout);
 snapshot("input_batch_sampled_and_OMP_started",0,reserved,pointers);
 #pragma omp parallel for schedule(static)
 for(int t=0;t<nt;t++)init_fixed(z,&wz[t]);
 snapshot("Z_initialized",0,reserved,pointers);
 for(int i=1;i<=iterations;i++){
  #pragma omp parallel for schedule(static)
  for(int t=0;t<nt;t++)fixed_iteration(z,&wz[t],buf+(size_t)t*f->nout,3,4);
  if(i==1||i==5||i==iterations)snapshot("Z_iteration",i,reserved,workspace_pointers(wz,wx,nt));
 }
 #pragma omp parallel for schedule(static)
 for(int t=0;t<nt;t++)memcpy(wx[t].post,wz[t].post,z->nv*4);
 snapshot("Z_output_saved_in_wx_post",iterations,reserved,pointers);
 #pragma omp parallel for schedule(static)
 for(int t=0;t<nt;t++)init_fixed(x,&wz[t]);
 snapshot("same_wz_workspace_reinitialized_for_X",0,reserved,pointers);
 for(int i=1;i<=iterations;i++){
  #pragma omp parallel for schedule(static)
  for(int t=0;t<nt;t++)fixed_iteration(x,&wz[t],buf+(size_t)t*f->nout+z->nc+z->no,3,4);
  if(i==1||i==5||i==iterations)snapshot("X_iteration",i,reserved,workspace_pointers(wz,wx,nt));
 }
 snapshot("complete_XZ_outputs_live",iterations,reserved,pointers);
 int last_trial[20];for(int t=0;t<nt;t++)last_trial[t]=t;
 /* A second full batch demonstrates allocation-free workspace reuse. */
 #pragma omp parallel for schedule(static)
 for(int i=0;i<batch;i++){
  int t=omp_get_thread_num();uint8_t*sz=buf+(size_t)i*f->nout,*sx=sz+z->nc+z->no;
  init_fixed(z,&wz[t]);for(int j=0;j<iterations;j++)fixed_iteration(z,&wz[t],sz,3,4);
  memcpy(wx[t].post,wz[t].post,z->nv*4);init_fixed(x,&wz[t]);
  for(int j=0;j<iterations;j++)fixed_iteration(x,&wz[t],sx,3,4);last_trial[t]=i;
 }
 uint64_t after=workspace_pointers(wz,wx,nt);if(after!=pointers)return 3;
 snapshot("next_batch_reuses_same_allocations",iterations,reserved,after);
 /* Verify only AFTER all memory snapshots, so temporary reference allocations
  * do not enter the reported phase maxima or native performance measurements. */
 int32_t*expected=alloc((size_t)capacity.nv*4);
 for(int t=0;t<nt;t++){
  uint8_t*sz=buf+(size_t)last_trial[t]*f->nout,*sx=sz+z->nc+z->no;
  br_decode_fixed(z,sz,iterations,3,4,expected);if(memcmp(expected,wx[t].post,z->nv*4))return 4;
  br_decode_fixed(x,sx,iterations,3,4,expected);if(memcmp(expected,wz[t].post,x->nv*4))return 4;
 }
 printf("{\"kind\":\"validation\",\"posterior_bytes_exact\":true,\"workspace_addresses_reused\":true,\"validation_after_phase_capture\":true,\"measured_components\":%d}\n",nt*2);
 return 0;
}
