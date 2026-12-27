"""Pack independent X/Z samples into the published colored BP10 MRAM ABI."""
import ctypes as C
import hashlib
import json
from pathlib import Path
import struct
import numpy as np
from circuit_numeric_policy import apply_policy, dpu_defines, library_policy

MAGIC = 0x42524331

def read_graph(path):
    with Path(path).open("rb") as f:
        h=struct.unpack("<8I",f.read(32));magic,nc,nv,ne,no,nl,ng,degree=h
        if magic!=MAGIC:raise ValueError("invalid graph magic")
        def rd(dtype,n):return np.frombuffer(f.read(np.dtype(dtype).itemsize*n),dtype=dtype).copy()
        off=rd("<u4",nc+1);ev=rd("<u4",ne);pri=rd("<i4",nv);prob=rd("<f8",nv)
        lo=rd("<u4",no+1);lv=rd("<u4",nl);groups=rd("<u4",ng+1)
    return dict(nc=nc,nv=nv,ne=ne,no=no,ng=ng,degree=degree,off=off,ev=ev,prior=pri,prob=prob,groups=groups,lo=lo,lv=lv)


def dimensions(graphs):
    nc=max(g["nc"] for g in graphs);nv=max(g["nv"] for g in graphs)
    stride=(max(g["degree"] for g in graphs)+1)&~1
    base=11*1024+11*stride*12+((nc+1)&~1)*4+((nc+2)&~1)*4+((nc+7)&~7)+1024
    wram=base+((nv+1)&~1)*4<=64*1024-512
    return dict(nc=nc,nv=nv,stride=stride,lambda_wram=wram,estimated_static_wram_with_stacks=base+(((nv+1)&~1)*4 if wram else 0))


def payload(graph,dim,iterations,alpha_num=3,alpha_den=4):
    g=graph;data=bytearray(64);offsets=[]
    def add(b):
        offset=len(data);data.extend(b);data.extend(b"\0"*((-len(data))%8));offsets.append(offset);return offset
    add(np.diff(g["off"]).astype("<u4").tobytes());add(g["groups"].astype("<u4").tobytes())
    variables=np.zeros((g["nc"],dim["stride"]),dtype="<u4")
    for c in range(g["nc"]):variables[c,:g["off"][c+1]-g["off"][c]]=g["ev"][g["off"][c]:g["off"][c+1]]
    add(variables.tobytes());add(g["prior"].astype("<i4").tobytes());add(bytes(g["nc"]))
    add(bytes(g["nv"]*8) if not dim["lambda_wram"] else b"")
    add(bytes(g["nc"]*dim["stride"]*4));add(bytes(g["nv"]*4))
    header=[MAGIC,g["nc"],g["nv"],dim["stride"],g["ng"],iterations,alpha_num,alpha_den,*offsets]
    data[:64]=struct.pack("<16I",*header)
    if len(data)>64*1024*1024:raise ValueError("MRAM capacity exceeded")
    return data,header




def prepare(workload, directory, library, count, seed):
    meta = json.loads((workload / "workload.json").read_text())
    lib = C.CDLL(str(library))
    policy = library_policy(lib)
    assert (policy["fraction_bits"], policy["message_llr_cap"], policy["early_stop"],
            policy["adaptive_alpha"]) == (16, 256, False, False)
    paths = [workload / name for name in ("Z.graph", "X.graph", "faults.bin")]
    for path, digest in zip(paths, [g["sha256"] for g in meta["graphs"]] + [meta["fault_file_sha256"]]):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected workload digest: {path}")
    for name in ("br_graph_load", "br_faults_load"):
        fn = getattr(lib, name)
        fn.argtypes = [C.c_char_p]
        fn.restype = C.c_void_p
    lib.br_sample.argtypes = [C.c_void_p, C.c_uint64, C.c_uint64, C.c_void_p]
    lib.br_decode_fixed.argtypes = [C.c_void_p, C.c_void_p, C.c_int, C.c_int, C.c_int, C.c_void_p]
    graphs = [apply_policy(read_graph(path), policy) for path in paths[:2]]
    native = [lib.br_graph_load(bytes(path)) for path in paths[:2]]
    faults = lib.br_faults_load(bytes(paths[2]))
    if not (faults and all(native)):
        raise ValueError("Cannot load workload")
    dim = dimensions(graphs)
    dim["lambda_wram"] = True
    header = dict(MAX_NC=dim["nc"], MAX_NV=dim["nv"], MAX_NG=max(g["ng"] for g in graphs), STRIDE=dim["stride"], LAMBDA_WRAM=1)
    (directory / "circuit_dimensions.h").write_text(
        "".join(f"#define CIRCUIT_{key} {n}\n" for key, n in header.items()) + dpu_defines(policy))
    layouts = [payload(graph, dim, 10) for graph in graphs]
    sample = np.empty(sum(g["nc"] + g["no"] for g in graphs), np.uint8)
    for trial in range(count):
        lib.br_sample(faults, seed, trial, sample.ctypes.data)
        start = 0
        for basis, graph, ptr, (data, offsets) in zip(("Z", "X"), graphs, native, layouts):
            n = graph["nc"]
            syn = sample[start:start+n]
            start += n + graph["no"]
            data[offsets[12]:offsets[12]+n] = syn.tobytes()
            (directory / f"input_{trial}_{basis}.bin").write_bytes(data)
            posterior = np.empty(graph["nv"], "<i4")
            lib.br_decode_fixed(ptr, syn.ctypes.data, 10, 3, 4, posterior.ctypes.data)
            (directory / f"posterior_{trial}_{basis}.bin").write_bytes(posterior.tobytes())
    return {"mram_per_dpu_bytes": max(len(data) for data, _ in layouts),
            "syndrome_bytes_per_pair": sum((g["nc"] + 7) & ~7 for g in graphs),
            "input_bytes_per_pair": sum(len(data) for data, _ in layouts),
            "output_bytes_per_pair": sum((g["nv"] * 4 + 7) & ~7 for g in graphs)}
