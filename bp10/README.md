# Q16 BP10 code-capacity experiment

One decode includes both X and Z. One DPU runs the two component kernels in sequence. Its tasklets (11 by default) update disjoint checks in parallel within a color group. Both implementations use the same ordered checks, Q16 messages stored in int32, a message cap of 256, fixed normalization 3/4 and ten iterations. Each data-qubit component flips independently with probability `p`. The total nonidentity Pauli probability is 2p − p². Syndrome extraction is perfect. OSD and early termination are disabled.

From the repository root, on x86-64 Linux or WSL with Bash, Go 1.22+, GCC with OpenMP, Python 3 with NumPy, patch, binutils, CMake and Ninja:

```bash
bash decode.sh bp                          # BB144, p=0.002, CPU16 vs 8 x 5 x 64 DPUs
bash decode.sh bp --code bb288 --p .003
bash decode.sh bp --reference              # archived 24-point throughput table
for code in bb72 bb144 bb288 hgp_rep_5 hgp_rep_9 hgp_rep_15; do
    for p in .001 .002 .003 .004; do bash decode.sh bp --code "$code" --p "$p"; done
done
```

The CPU timing binary uses the campaign's uninstrumented GCC -O3/OpenMP build. Input generation is outside the stopwatch. Reported throughput is the median of the timed runs. The checked native implementation computes expected values for every Q16 posterior word. The simulator schedules Z and X as separate launches, transfers both complete input blocks and checks the returned posterior for each DPU. The default batch cycles through the same 100 distinct joint samples as the research throughput cohort. Repeated placement on the array does not increase the statistical sample size.

| Terminal result | Meaning |
| --- | --- |
| Research reference | Archived CPU median and ideal kernel projection for the selected point. |
| CPU16 median | Complete pairs per second on the local CPU using 16 logical workers. |
| DPU2560 ideal kernel | 2,560 × 350 MHz divided by the **mean of the paired Z + X kernel cycles**, with equal weight for each distinct input. |
| Simulated array | Number of devices divided by the sum of both launch makespans and the busiest channel's read and write times. Host packing, runtime launch latency and queueing are excluded. |
| DPU2560 bandwidth model | Paper's serial and complete-overlap bounds with rank-serialized 6.68 / 4.74 GB/s H2D / D2H and zero launch latency. The resident-graph scenario transfers only the syndromes and assumes the same kernel time. |
| Tail and error | Single-DPU kernel time in µs, with the complete X+Z sample count. Monte Carlo reports the fraction of complete pairs with a syndrome inconsistency or a logical mismatch after BP10. |
| Memory and energy | Per-device native linked WRAM reservation, ELF text, serialized MRAM and transfer sizes. Conditional mJ per pair use the archived system power assumptions with the new CPU and ideal-kernel rates. |

`DECODER_WORK_DIR` selects the output root. Each invocation creates a fresh `results/bp10.*` directory with `throughput.json`, CPU timing and accuracy CSVs, the ELF and section listing, sampled input/expected posterior files, and per-device and channel counters under `array/`. A BP-specific patch configures the repository's uPIMulator for 64 KiB WRAM, active tasklet stacks, aligned DMA and the campaign's ISA behavior inside the private build directory.

| Option | Default |
| --- | --- |
| `BP_SAMPLES` / `BP_SEED` | 100 independent X+Z inputs / 20261125 |
| `BP_CPU_TRIALS` / `BP_CPU_REPEATS` | BB72 12M, HGP5 45M, HGP9 14M (5 repeats each); BB144, BB288 and HGP15 1M (3 repeats each) |
| `BP_TASKLETS` | 11 by default; 11, 12, 16 and 24 supported. The research throughput grid uses 11. |
| `BP_DPU_TAIL_TRIALS` | Defaults to `BP_SAMPLES`. Set to 10000 for a 10,000-pair DPU kernel distribution. Further batches continue the same seeded sequence. |
| `BP_TAIL_TRIALS` / `LER_TRIALS` | 10,000 single-worker timing trials / 100,000 joint accuracy trials |
| `SYSTEM_CHANNELS` | 8 channels sharing 40 ranks of 64 DPUs |
| `ARRAY_VERIFY=0` | Short run with one simulated DPU per distinct sample. The terminal labels the actual device count. |

For a quick build and functional check:

```bash
ARRAY_VERIFY=0 BP_SAMPLES=3 BP_CPU_TRIALS=2000 BP_CPU_REPEATS=2 BP_TAIL_TRIALS=50 LER_TRIALS=200 bash decode.sh bp
```

## Archived results

Use `bash decode.sh bp --reference TABLE` to read a published table without compiling or simulating. With no table name, the command displays the throughput grid. A local simulation prints the 11-tasklet reference point followed by the results for its own configuration.

| Table | Conditions and interpretation |
| --- | --- |
| [throughput](reference/throughput.csv) | Six codes × four values of p. CPU16 uses the local i9-10900 under WSL2 with logical CPUs 0–15. Each DPU projection uses 100 paired kernel timings at 350 MHz. |
| [dpu_tail](reference/dpu_tail.csv) | BB144, p=0.002, 10,000 complete sampled X+Z inputs, 11 tasklets. Percentiles describe the kernel on one DPU. |
| [decoder_memory](reference/decoder_memory.csv) | Bytes per complete input at p=0.002. DPU inner data include WRAM decoder objects and one reused MRAM block. Host I/O includes both serialized component blocks, returned posteriors and shared header/syndrome scratch. Tasklet scratch is counted once in WRAM decoder data. The linked WRAM reservation is reported separately. |
| [conditional_energy](reference/conditional_energy.csv) | Six codes at p=0.002. Assumed average system powers multiplied by completion times for 10 million pairs using the accepted CPU medians and kernel projection. |
| [ler](reference/ler.csv) | Fixed BP10, package BP and package BP+OSD-CS7 (ldpc 2.4.1) share the same trial prefix. Stop at 100 fixed-BP complete failures or 10 million pairs per point. The table gives component and joint counts and nominal Wilson intervals across 46,055,618 pairs. OSD is used only by the comparator. |
| [tasklet_sweep](reference/tasklet_sweep.csv) | Six codes × 11, 12, 16 or 24 tasklets at p=0.002. Each setting uses the same 100 pairs for its code. All 4,800 component posteriors match the CPU reference. |
| [transfer_model](reference/transfer_model.csv) | Six codes × full-block or hypothetical resident-graph layout. The model serializes 40 ranks at 6.68 GB/s host-to-DPU and 4.74 GB/s DPU-to-host. Each pair uses two component launches. The CSV includes a formula for per-launch latency and a separate steady-state overlap ceiling. [Bandwidth source, Fig. 10(b)](https://scholarworks.aub.edu.lb/bitstream/handle/10938/25613/2022-5714.pdf?isAllowed=y&sequence=1#page=16) |
| [cpu_scaling](reference/cpu_scaling.csv) | CPU16 and CPU20 medians for the same 24 points. CPU20 uses logical CPUs 0–19 on the i9-10900. CPU16 and CPU20 timings were collected in separate sessions. |

The main 24-point workload uses the colored-WRAM kernel, the fixed-point CPU implementation and the stored graph and input manifests. The CPU timings use three or five repetitions according to code size. The [memory allocation summary](reference/memory_summary.csv) gives process RSS/PSS and linked sections. The [power assumptions](reference/power_conditional.csv) document the source of the wattages. The conditional energy table above incorporates the selected CPU medians.

To exercise the 12-tasklet kernel and collect tail inputs beyond the first batch in a short run:

```bash
BP_TASKLETS=12 ARRAY_VERIFY=0 BP_SAMPLES=2 BP_DPU_TAIL_TRIALS=4 BP_CPU_TRIALS=1024 BP_CPU_REPEATS=1 BP_TAIL_TRIALS=10 LER_TRIALS=32 bash decode.sh bp --code bb144 --p .002
```
