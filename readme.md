# BP-PIM · Offloading quantum belief propagation to UPMEM DPUs

BP-PIM은 양자 LDPC 코드의 belief propagation(BP) 디코딩을 UPMEM DPU로 오프로딩하는 연구용 소프트웨어입니다. 독립적인 코드 블록을 서로 다른 DPU에 배분하고, 각 DPU에서는 tasklet들이 같은 변수를 공유하지 않는 검사 행을 병렬로 갱신합니다.

![Independent blocks go to separate DPUs. Cooperating tasklets update disjoint checks and return posteriors to the host.](docs/decoder-offload.svg)

[CPU–DPU overview figure](https://github.com/user-attachments/assets/aaca9324-454a-4be1-bfe8-dd0c48c44d40)

## Decoder and evaluation

One decode comprises both Z- and X-error passes. The CPU and DPU use the same layered normalized Min-Sum schedule, bounded Q16 messages, normalization 0.75, and ten iterations. The DPU keeps the BP state in WRAM and returns both posterior arrays for comparison with the CPU reference. The main throughput configuration uses 11 tasklets per DPU.

The workloads cover three bivariate bicycle codes and three hypergraph product codes at four error probabilities. Each qubit has independent X and Z flips with probability `p` per component, giving a total nonidentity probability of `2p − p²`. Syndromes are perfect. The experiments characterize classical decoding under this code-capacity model. Circuit-level fault tolerance and end-to-end feedback latency remain open.

## Run from the repository root

Use Bash and Python 3 to inspect the archived results. These commands read the packaged tables directly.

```bash
bash decode.sh bp --reference               # all 24 throughput points
bash decode.sh bp --reference dpu_tail      # BB144, 10,000 X+Z kernel samples
bash decode.sh bp --help                    # available reference tables and code names
```

For a new simulation, use x86-64 Linux or WSL2 with Go 1.22+, GCC/OpenMP, Python 3 with NumPy, CMake, Ninja, GNU binutils, patch and util-linux. The runner builds the bundled DPU SDK support and uPIMulator in a separate output directory. Start with a short posterior check, then run the full selected configuration as needed.

```bash
ARRAY_VERIFY=0 BP_SAMPLES=2 BP_CPU_TRIALS=1024 BP_CPU_REPEATS=1 BP_TAIL_TRIALS=10 LER_TRIALS=32 bash decode.sh bp
bash decode.sh bp --code bb144 --p .002
```

For BB144 at `p=0.002`, the archived CPU16 median is **143,062 complete decodes/s**. Single-DPU kernel cycles project to **1,097,052 decodes/s** for 2,560 ideally balanced DPUs at 350 MHz. Including the modeled host transfers gives a serial ceiling of **375,101 decodes/s** for the full-block layout at zero launch latency. The CPU result was measured on an Intel Core i9-10900 under WSL2. Both DPU figures depend on their stated timing assumptions.

The BP10 guide covers the supported codes, tasklet settings, DPU tail sample count, output files and supplemental results. [BP10 usage and data](bp10/README.md)

## Third-party software

The DPU timing experiments use uPIMulator, developed by VIA Research, and the UPMEM SDK toolchain. The BP10 runner applies the BP-specific simulator patch in its build directory. The top-level phase scripts are available for the separate layered-decoder experiments.

B. Hyun et al., “Pathfinding Future PIM Architectures by Demystifying a Commercial PIM Technology,” IEEE International Symposium on High-Performance Computer Architecture (HPCA), 2024. [uPIMulator repository](https://github.com/VIA-Research/uPIMulator)
