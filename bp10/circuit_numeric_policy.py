"""Explicit opt-in numerical policies shared by native and DPU case inputs."""
import ctypes as C
import math
import numpy as np

PROFILES = {
    "legacy_q8": (8, 0, 0, 0),
    "q16_bounded": (16, 256, 0, 0),
    "q16_bounded_early": (16, 256, 0, 1),
    "q16_adaptive": (16, 256, 1, 1),
}

def policy_dict(values):
    bits,cap,adaptive,early=map(int,values)
    if not 8<=bits<=16 or cap<0 or adaptive not in (0,1) or early not in (0,1):
        raise ValueError("invalid numeric policy")
    return dict(fraction_bits=bits,message_llr_cap=cap,adaptive_alpha=bool(adaptive),early_stop=bool(early),
        alpha_rule="1-2^-min(iteration,16)" if adaptive else "fixed_input_alpha",
        clipping="C2V only; prior clipped to cap; posterior retains sum invariant" if cap else "none",
        degree_one_llr=125,hard_error_criterion="posterior<=0")

def library_policy(lib):
    if not hasattr(lib,"br_numeric_policy"):return policy_dict(PROFILES['legacy_q8'])
    lib.br_numeric_policy.argtypes=[C.c_void_p];values=(C.c_uint32*4)();lib.br_numeric_policy(values)
    return policy_dict(values)

def compiler_flags(profile):
    bits,cap,adaptive,early=PROFILES[profile]
    return [f'-DBR_FP_BITS={bits}',f'-DBR_LLR_CAP={cap}',f'-DBR_ADAPTIVE_ALPHA={adaptive}',f'-DBR_EARLY_STOP={early}']

def apply_policy(graph,policy):
    """Recompute from probabilities, never upscale an already rounded Q8 prior."""
    bits=policy['fraction_bits'];cap=policy['message_llr_cap'];g=dict(graph)
    if bits!=8 or cap:
        if 'prob' not in g:raise ValueError("graph probabilities required for policy conversion")
        probabilities=g['prob']
        if not np.all((probabilities>0)&(probabilities<.5)):raise ValueError("invalid graph probabilities")
        scale=1<<bits
        priors=[math.floor(min(math.log((1-p)/p),cap if cap else math.inf)*scale) for p in probabilities]
        if max(priors,default=0)>np.iinfo(np.int32).max:raise ValueError("prior exceeds int32")
        g['prior']=np.asarray(priors,dtype='<i4')
    if cap:
        degrees=np.bincount(g['ev'].astype(np.int64),minlength=g['nv'])
        bound=(int(degrees.max(initial=0))+2)*cap*(1<<bits)
        if bound>np.iinfo(np.int32).max:raise ValueError("graph exceeds safe numeric-policy bound")
        g['numeric_int32_bound']=bound
    return g

def dpu_defines(policy):
    return ''.join(f'#define CIRCUIT_{name} {int(value)}\n' for name,value in (
        ('FP_BITS',policy['fraction_bits']),('LLR_CAP',policy['message_llr_cap']),
        ('ADAPTIVE_ALPHA',policy['adaptive_alpha']),('EARLY_STOP',policy['early_stop'])))
