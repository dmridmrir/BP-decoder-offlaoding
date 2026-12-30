# BP-PIM · Offloading quantum belief propagation to UPMEM DPUs

BP-PIM은 양자 LDPC 코드의 belief propagation(BP) 디코딩을 UPMEM DPU로 오프로딩하는 연구용 소프트웨어입니다. 독립적인 코드 블록을 서로 다른 DPU에 배분하고, 각 DPU에서는 tasklet들이 같은 변수를 공유하지 않는 검사 행을 병렬로 갱신합니다.

![Independent blocks go to separate DPUs. Cooperating tasklets update disjoint checks and return posteriors to the host.](docs/decoder-offload.svg)

[CPU–DPU overview figure](https://github.com/user-attachments/assets/aaca9324-454a-4be1-bfe8-dd0c48c44d40)

## Decoder and evaluation

One decode comprises both Z- and X-error passes. Both the CPU and DPU run **horizontal layered normalized Min-Sum** for ten iterations with bounded Q16 messages and normalization 0.75. Within a layer, checks touch disjoint variables and can update in parallel. Each layer uses the posterior values updated by the preceding layer. The `decode.sh bp` entry point selects this schedule automatically. The DPU keeps the BP state in WRAM and returns both posterior arrays for comparison with the CPU reference. The main throughput configuration uses 11 tasklets per DPU.

The workloads cover three bivariate bicycle codes and three hypergraph product codes at four error probabilities. Each qubit has independent X and Z flips with probability `p` per component, giving a total nonidentity probability of `2p − p²`. Syndromes are perfect. The experiments characterize classical decoding under this code-capacity model. Circuit-level fault tolerance and end-to-end feedback latency remain open.

## Run from the repository root

Use Bash and Python 3 to inspect the archived results. These commands read the packaged tables directly.

```bash
bash decode.sh bp --reference               # all 24 throughput points
bash decode.sh bp --reference dpu_tail      # BB144, 10,000 X+Z kernel samples
bash decode.sh bp --reference decoder_memory      # device and host memory in bytes
bash decode.sh bp --reference conditional_energy  # assumed power and modeled batch energy
bash decode.sh bp --help                    # available reference tables and code names
```

For a new simulation, use x86-64 Linux or WSL2 with Go 1.22+, GCC/OpenMP, Python 3 with NumPy, CMake, Ninja, GNU binutils, patch and util-linux. The runner builds the bundled DPU SDK support and uPIMulator in a separate output directory. Start with a short posterior check, then run the full selected configuration as needed.

```bash
ARRAY_VERIFY=0 BP_SAMPLES=2 BP_CPU_TRIALS=1024 BP_CPU_REPEATS=1 BP_TAIL_TRIALS=10 LER_TRIALS=32 bash decode.sh bp
bash decode.sh bp --code bb144 --p .002
```

On Ubuntu or Ubuntu under WSL, the following installs the host build tools. Check that the installed Go version is 1.22 or later before running a simulation.

```bash
sudo apt update
sudo apt install -y build-essential libgomp1 golang-go cmake ninja-build python3 python3-numpy binutils patch util-linux coreutils gawk grep sed
go version
```

For BB144 at `p=0.002`, the archived CPU16 median is **143,062 complete decodes/s**. Single-DPU kernel cycles project to **1,097,052 decodes/s** for 2,560 ideally balanced DPUs at 350 MHz. Including the modeled host transfers gives a serial ceiling of **375,101 decodes/s** for the full-block layout at zero launch latency. The CPU result was measured on an Intel Core i9-10900 under WSL2. Both DPU figures depend on their stated timing assumptions.

The BP10 guide covers the supported codes, tasklet settings, DPU tail sample count, output files and supplemental results. [BP10 usage and data](bp10/README.md)

## Experiment scripts

For the six-code Q16 experiment, run `bash decode.sh bp` from the repository root. [decode.sh](decode.sh) calls [bp10/run.sh](bp10/run.sh), which builds the decoder and simulator for that run. The [DPU kernel](bp10/task_code_capacity_colored_wram.c) implements the layered updates. Use `--reference` to read the published tables.

### Q16 BP10 experiment results

| Experiment | What the result covers | Published data |
| --- | --- | --- |
| Throughput | CPU16 median and ideal 2,560-DPU kernel throughput for six codes at four error probabilities. A separate model includes host transfers. | [24-point grid](bp10/reference/throughput.csv) · [Transfer model](bp10/reference/transfer_model.csv) |
| DPU tail latency | Single-DPU kernel latency for 10,000 complete X+Z inputs on BB144 at `p=0.002`, including p99 and p99.9. | [DPU percentiles](bp10/reference/dpu_tail.csv) |
| Memory footprint | For six codes at `p=0.002`, the byte inventory counts WRAM decoder data, the MRAM block reused across passes, and host input/output buffers per DPU. The allocation summary gives the linked WRAM reservation and measured CPU process memory (RSS/PSS). | [Decoder bytes](bp10/reference/decoder_memory.csv) · [Allocation summary](bp10/reference/memory_summary.csv) |
| Conditional power and energy | For six codes at `p=0.002`, the model multiplies assumed average system power by the time to complete 10 million X+Z decodes. CPU time uses measured CPU16 throughput. DPU time uses the ideal 2,560-DPU kernel projection and excludes transfers, launch and queueing. | [Energy estimates](bp10/reference/conditional_energy.csv) · [Power assumptions and provenance](bp10/reference/power_conditional.csv) |

For **BB144**, the decoder uses **9.59 KiB on the DPU** (4,772 B in WRAM and 5,048 B in MRAM). The host holds another **11.12 KiB** for both component inputs, returned posteriors and shared scratch, giving **20.71 KiB** in total. For the same code, the assumed system powers of **184.75 W** (CPU16) and **769.91 W** (2,560 DPUs) yield **12.91 kJ** and **7.02 kJ** per 10 million decodes, respectively. The **45.65%** energy reduction depends on those power and timing assumptions. BP execution power was not measured on hardware.

A fresh `bash decode.sh bp --code bb144 --p .002` run writes device memory sizes, CPU phase peak RSS/PSS, assumed watts and conditional energy in mJ per X+Z decode to `throughput.json` in the run directory.

### Layered v2 throughput and tail experiments

These BB144 experiments sweep 1–10 iterations at p = 0.001, 0.003, 0.005, 0.007 and 0.009 with 11 tasklets per DPU. Run phase 1 and then phase 2 for the experiment you need. Run one phase-1 job at a time in a checkout because the jobs use the same simulator source and build files.

| Experiment | Phase 1 | Phase 2 |
| --- | --- | --- |
| Throughput and logical error rate | [run_bp_increase_layered_v2_phase1.sh](run_bp_increase_layered_v2_phase1.sh) uses the v2 cycle collector and writes `layered_v2_cycles_raw.txt` and `layered_v2_meta.txt`. | [run_bp_increase_layered_v2_phase2.sh](run_bp_increase_layered_v2_phase2.sh) reads those files, measures CPU throughput, evaluates logical error rate and reports projected DPU throughput. |
| DPU tail latency | [bp_tail_layered_v2_phase1.sh](bp_tail_layered_v2_phase1.sh) records per-component kernel cycles and verifies posteriors. Its default outputs are `tail_layered_v2_cycles_raw.txt` and `tail_layered_v2_meta.txt`. | [bp_tail_layered_v2_phase2.sh](bp_tail_layered_v2_phase2.sh) computes DPU latency percentiles at 350 MHz. Its X+Z estimate doubles a single component time. The Q16 BP10 runner times the two component passes separately and sums each pair. |

```bash
# Layered v2 throughput and logical error rate
bash run_bp_increase_layered_v2_phase1.sh
bash run_bp_increase_layered_v2_phase2.sh

# Layered v2 DPU tail latency
bash bp_tail_layered_v2_phase1.sh
bash bp_tail_layered_v2_phase2.sh
```

### Other top-level scripts

| Script | Purpose |
| --- | --- |
| [setup.sh](setup.sh) | Sets up the shared simulator build for the top-level benchmarks on Linux or WSL. From the repository root, run `bash setup.sh`. It installs build dependencies, rewrites local build paths and rebuilds the simulator. |
| [run_bp_increase_layered.sh](run_bp_increase_layered.sh) | Runs cooperative v1 throughput phases in order. [Phase 1](run_bp_increase_layered_phase1.sh) collects simulated DPU cycles. [Phase 2](run_bp_increase_layered_phase2.sh) measures CPU throughput and logical error rate and combines the results. |
| [bp_tail_layered.sh](bp_tail_layered.sh) | Runs cooperative v1 tail phases in order. [Phase 1](bp_tail_layered_phase1.sh) collects DPU cycle statistics. [Phase 2](bp_tail_layered_phase2.sh) runs the host timing benchmark and reads the phase-1 summary. |
| [run_bp_bench.sh](run_bp_bench.sh) | Benchmarks CPU and simulated DPU throughput for the baseline BP decoder with convergence-based stopping and a 20-iteration limit. |
| [run_bp_increase.sh](run_bp_increase.sh) | Sweeps the optimized BP iteration count from 1 to 10 across error rates. |
| [bp_tail.sh](bp_tail.sh) | Runs the baseline tail-latency experiment at ten iterations and p = 0.001 and 0.009. |
| [BP_cpu_scaling.sh](BP_cpu_scaling.sh), [BP_linear_scaling.sh](BP_linear_scaling.sh) | Sweep the CPU thread count and the simulated DPU count, respectively, at p = 0.001 and five iterations. |
| [repro_cycle_tie.sh](repro_cycle_tie.sh) | Checks whether two error rates yield identical simulated cycles at one iteration. Its simulator path is hard-coded to `/home/bp_bench_pkg/uPIMulator`. |
| [run_bfuf_bench.sh](run_bfuf_bench.sh) | Benchmarks the separate BF-UF decoder on the CPU and simulated DPU. |

## Third-party software

The DPU timing experiments use uPIMulator, developed by VIA Research, and the UPMEM SDK toolchain. The BP10 runner applies the BP-specific simulator patch in its build directory. The top-level phase scripts are available for the separate layered-decoder experiments.

B. Hyun et al., “Pathfinding Future PIM Architectures by Demystifying a Commercial PIM Technology,” IEEE International Symposium on High-Performance Computer Architecture (HPCA), 2024. [uPIMulator repository](https://github.com/VIA-Research/uPIMulator)
