# Q16 BP10 code-capacity experiment

One decode includes both X and Z. One DPU runs the two component kernels in sequence. Its 11 tasklets update disjoint checks in parallel within a color group. Both implementations use the same ordered checks, Q16 messages stored in int32, a message cap of 256, fixed normalization 3/4 and ten iterations. Each data-qubit component flips independently with probability `p`. Syndrome extraction is perfect. OSD and early termination are disabled.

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
| Tail and error | CPU1 wall time and single-DPU kernel time in µs, with sample counts. Monte Carlo reports the fraction of complete pairs with a syndrome inconsistency or a logical mismatch after BP10. |
| Memory and energy | Per-device native linked WRAM reservation, ELF text, serialized MRAM and transfer sizes. Conditional mJ per pair use the archived system power assumptions with the new CPU and ideal-kernel rates. |

`DECODER_WORK_DIR` selects the output root. Each invocation creates a fresh `results/bp10.*` directory with `throughput.json`, CPU timing and accuracy CSVs, the ELF and section listing, sampled input/expected posterior files, and per-device and channel counters under `array/`. A BP-specific patch configures the repository's uPIMulator for 64 KiB WRAM, active tasklet stacks, aligned DMA and the campaign's ISA behavior inside the private build directory.

| Option | Default |
| --- | --- |
| `BP_SAMPLES` / `BP_SEED` | 100 independent X+Z inputs / 20261125 |
| `BP_CPU_TRIALS` / `BP_CPU_REPEATS` | 1,000,000 per run / 3 or 5 by code |
| `BP_TAIL_TRIALS` / `LER_TRIALS` | 10,000 single-worker timing trials / 100,000 joint accuracy trials |
| `SYSTEM_CHANNELS` | 8 channels sharing 40 ranks of 64 DPUs |
| `ARRAY_VERIFY=0` | Short run with one simulated DPU per distinct sample. The terminal labels the actual device count. |

For a quick build and functional check:

```bash
ARRAY_VERIFY=0 BP_SAMPLES=3 BP_CPU_TRIALS=2000 BP_CPU_REPEATS=2 BP_TAIL_TRIALS=50 LER_TRIALS=200 bash decode.sh bp
```

## Research snapshot

The checked-in files are a snapshot from `bp_bench_pkg/experiments/results/code_capacity_bp_only`. The colored-WRAM kernel, reference C implementation and numeric policy come from `bp_only_iter10_20261210_colored_wram01_KST/source`. The 24 workload directories come from that completed campaign and `throughput_grid_20261214_171815_KST`. Graph and fault-file hashes are checked against each workload manifest before simulation.

[Throughput](reference/throughput.csv) combines the December 14 grid's 100-sample DPU cohorts with the accepted five-run CPU medians from `cpu_long_20261214_175607_KST` where available. The other CPU points use the original three-run median. The reference grid corresponds to the throughput table in `main_v27.tex`. Local CPU speed varies with the machine and load. The paper's longer CPU measurements and its 10,000-sample DPU tail are separate experiments. Use `ARRAY_VERIFY=0` only for shorter arrays.

The completed four-domain campaign supplies the [BB144 tail](reference/tail_summary.csv), [six-code memory](reference/memory_summary.csv) and [conditional power](reference/power_conditional.csv) tables at p=0.002. CPU RSS/PSS in the memory table is a recorded process measurement. The fresh Monte Carlo error rate is from the selected deployment run. Conditional energy uses transferred power assumptions and models kernel-only DPU completion.
