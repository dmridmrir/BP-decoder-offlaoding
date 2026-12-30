/* Independent-check layered Q16 NMS. One cooperating DPU per component.
 * CPU visits the SAME physically color-packed row order. Rows inside each
 * group have disjoint variables; their updates commute exactly. All BP state
 * and topology reside in WRAM; MRAM is accessed only for initial input/final
 * output. Original component payload layout is retained for provenance.
 */
#include <stdint.h>
#include <limits.h>
#include <defs.h>
#include <mram.h>
#include <barrier.h>
#include <alloc.h>
#include "common.h"
#include "circuit_dimensions.h"
#if NR_TASKLETS < 1 || NR_TASKLETS > 24
#error Unsupported DPU tasklet count
#endif
#if CIRCUIT_OSD_ENABLE || CIRCUIT_ADAPTIVE_ALPHA || CIRCUIT_EARLY_STOP
#error This kernel is fixed-iteration BP only
#endif
__host dpu_arguments_t DPU_INPUT_ARGUMENTS;
BARRIER_INIT(all_tasklets,NR_TASKLETS);
__dma_aligned uint32_t header[16];
__dma_aligned uint32_t degrees[(CIRCUIT_MAX_NC+1)&~1];
__dma_aligned uint32_t groups[(CIRCUIT_MAX_NG+2)&~1];
__dma_aligned uint8_t syndrome[(CIRCUIT_MAX_NC+7)&~7];
__dma_aligned uint32_t variables[CIRCUIT_MAX_NC*CIRCUIT_STRIDE];
__dma_aligned int32_t messages[CIRCUIT_MAX_NC*CIRCUIT_STRIDE];
__dma_aligned int32_t lambda[(CIRCUIT_MAX_NV+1)&~1];
static inline uint32_t a8(uint32_t n){return(n+7)&~7;}
static inline __mram_ptr uint8_t*base(void){return(__mram_ptr uint8_t*)DPU_MRAM_HEAP_POINTER;}
static void read_bytes(uint32_t off,void*dest,uint32_t size){
 uint8_t*d=dest;for(uint32_t i=0;i<size;){uint32_t n=size-i;if(n>2048)n=2048;mram_read(base()+off+i,d+i,n);i+=n;}
}
static void write_bytes(uint32_t off,void*src,uint32_t size){
 uint8_t*s=src;for(uint32_t i=0;i<size;){uint32_t n=size-i;if(n>2048)n=2048;mram_write(s+i,base()+off+i,n);i+=n;}
}
static inline void update_check(uint32_t c){
 uint32_t degree=degrees[c],offset=c*CIRCUIT_STRIDE;
 int32_t q[CIRCUIT_STRIDE];int sign=syndrome[c];
 int32_t minimum=INT32_MAX,second=INT32_MAX;uint32_t pos=0;
 for(uint32_t j=0;j<degree;j++){
  int32_t value=lambda[variables[offset+j]]-messages[offset+j];q[j]=value;
  sign^=value<0;int32_t mag=value<0?-value:value;
  if(mag<minimum){second=minimum;minimum=mag;pos=j;}else if(mag<second)second=mag;
 }
 for(uint32_t j=0;j<degree;j++){
  uint32_t v=j==pos?second:minimum;
  /* floor(3*v/4), with no overflowing3*v intermediate or int64 arithmetic. */
  int32_t a=degree==1?125*(1u<<CIRCUIT_FP_BITS):(v>>2)*3+(((v&3)*3)>>2);
#if CIRCUIT_LLR_CAP
  if(a>CIRCUIT_LLR_CAP*(1u<<CIRCUIT_FP_BITS))a=CIRCUIT_LLR_CAP*(1u<<CIRCUIT_FP_BITS);
#endif
  int32_t msg=(sign^(q[j]<0))?-a:a;
  messages[offset+j]=msg;lambda[variables[offset+j]]=q[j]+msg;
 }
}
extern int main_kernel1(void);
int(*kernels[nr_kernels])(void)={main_kernel1};
int main(void){return kernels[DPU_INPUT_ARGUMENTS.kernel]();}
int main_kernel1(void){
 uint32_t tid=me();
 if(tid==0){
  mem_reset();mram_read(base(),header,64);
  read_bytes(header[8],degrees,a8(header[1]*4));
  read_bytes(header[9],groups,a8((header[4]+1)*4));
  read_bytes(header[10],variables,header[1]*CIRCUIT_STRIDE*4);
  read_bytes(header[11],lambda,a8(header[2]*4));
  read_bytes(header[12],syndrome,a8(header[1]));
 }
 for(uint32_t e=tid;e<CIRCUIT_MAX_NC*CIRCUIT_STRIDE;e+=NR_TASKLETS)messages[e]=0;
 barrier_wait(&all_tasklets);
 for(uint32_t iter=0;iter<header[5];iter++){
  for(uint32_t group=0;group<header[4];group++){
   for(uint32_t c=groups[group]+tid;c<groups[group+1];c+=NR_TASKLETS)update_check(c);
   barrier_wait(&all_tasklets);
  }
 }
 if(tid==0)write_bytes(header[15],lambda,a8(header[2]*4));
 barrier_wait(&all_tasklets);return 0;
}
