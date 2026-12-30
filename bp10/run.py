"""Run and report complete X+Z code-capacity BP10 experiments."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import statistics
import subprocess

HERE = Path(__file__).resolve().parent
CLOCK = 350_000_000
CODES = ("bb72", "bb144", "bb288", "hgp_rep_5", "hgp_rep_9", "hgp_rep_15")


def records(path):
    with path.open() as file:
        return list(csv.DictReader(file))


def integer(name, default, limit=None):
    value = int(os.environ.get(name, default))
    if value < 1 or (limit and value > limit):
        raise ValueError(f"Invalid {name}={value}")
    return value


def reference(code, p):
    rows = records(HERE / "reference/throughput.csv")
    return next(row for row in rows if row["code"] == code and float(row["p"]) == p)


def display_reference(row):
    print(f"Research reference | {row['code']} p={row['p']} | CPU16 "
          f"{float(row['cpu16_median_per_s']):,.0f} | DPU2560 ideal kernel "
          f"{float(row['dpu2560_kernel_per_s']):,.0f} X+Z/s | {float(row['speedup']):.2f}x", flush=True)


def run_array(build, case, count, topology, array, tasklets):
    devices = topology[0] * topology[1] * topology[2]
    array.mkdir()
    print(f"Running {topology[0]} channels x {topology[1]} ranks x {topology[2]} DPUs "
          f"with {count} independent X+Z samples; checking both posteriors on every DPU.", flush=True)
    cmd = [build / "uPIMulator", "--root_dirpath", build, "--bin_dirpath", array,
           "--benchmark", "BPMS", "--num_tasklets", str(tasklets), "--data_prep_params", "8",
           "--num_channels", str(topology[0]), "--num_ranks_per_channel", str(topology[1]),
           "--num_dpus_per_rank", str(topology[2]), "--num_simulation_threads", "16", "-independent_kernels"]
    env = dict(os.environ, BP10_CASE_DIR=str(case), BP10_TRIAL_COUNT=str(count))
    with (array / "stdout.txt").open("w") as log:
        process = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env)
    if process.returncode:
        raise RuntimeError((array / "stdout.txt").read_text()[-4000:])
    launches = re.findall(r"^BP10 kernel (\d+) (\d+)$", (array / "stdout.txt").read_text(), re.M)
    if len(launches) != 2*devices:
        raise ValueError("Incomplete X/Z kernel counters")
    z, x = (dict((int(i), int(n)) for i,n in group) for group in (launches[:devices], launches[devices:]))
    pairs = [z[i]+x[i] for i in range(count)]
    kernel_cycles = max(z.values()) + max(x.values())
    log = (array / "log.txt").read_text()
    def channel_max(direction):
        values = re.findall(rf"^Channel\[(\d+)\]_{direction}_cycles: (\d+)$", log, re.M)
        if {int(i) for i,_ in values} != set(range(topology[0])):
            raise ValueError("Incomplete channel counters")
        return max(int(n) for _,n in values)
    read, write = channel_max("read"), channel_max("write")
    return pairs, kernel_cycles, read, write


def simulate(args, workload, row):
    tasklets = int(os.environ.get("BP_TASKLETS", "11"))
    available = sorted(os.sched_getaffinity(0))
    cpu_ids = available[:16]
    cpu_env = dict(os.environ, OMP_DYNAMIC="FALSE", OMP_PLACES="threads", OMP_PROC_BIND="spread")
    import numpy as np
    from prepare import prepare
    out = args.out.resolve()
    build = out / "build"
    case = out / "case"
    case.mkdir()
    count = integer("BP_SAMPLES", 100, 2560)
    verify = os.environ.get("ARRAY_VERIFY", "1")
    if verify not in ("0", "1"):
        raise ValueError("ARRAY_VERIFY must be 0 or 1")
    channels = integer("SYSTEM_CHANNELS", 8)
    if 40 % channels:
        raise ValueError("SYSTEM_CHANNELS must divide 40")
    topology = (channels, 40 // channels, 64) if verify == "1" else (1, count, 1)
    devices = int(np.prod(topology))
    seed = int(os.environ.get("BP_SEED", row["seed"]))
    sizes = prepare(workload, case, build / "reference.so", count, seed)
    # A loaded OpenMP library may bind the Python main thread to its first place.
    os.sched_setaffinity(0, available)
    assembly = build / "benchmark/build/BPMS/dpu/CMakeFiles/BPMS_device.dir/task.c.o"
    assembly.parent.mkdir(parents=True)
    cc = ["dpu-upmem-dpurte-clang", "-O2", "-g0", f"-DNR_TASKLETS={tasklets}",
          "-I", case, "-I", args.support, HERE / "task_code_capacity_colored_wram.c"]
    subprocess.run(cc + ["-S", "-fno-stack-size-section", "-o", assembly], check=True)
    elf = out / "kernel.elf"
    subprocess.run(cc + ["-o", elf], check=True)
    sections = subprocess.check_output(["readelf", "-SW", elf], text=True)
    symbols = subprocess.check_output(["readelf", "-sW", elf], text=True)
    (out / "native_sections.txt").write_text(sections)
    heap = re.search(r"^\s*\d+:\s+([0-9a-f]+).*\s__sys_heap_pointer_reset$", symbols, re.M)
    text = re.search(r"\]\s+\.text\s+\S+\s+\S+\s+\S+\s+([0-9a-f]+)", sections)
    sizes.update(wram_reserved_bytes=int(heap[1], 16), iram_text_bytes=int(text[1], 16))
    if sizes["wram_reserved_bytes"] > 65536:
        raise ValueError("Kernel exceeds 64 KiB WRAM")

    long_run_sizes = {"bb72": 12_000_000, "hgp_rep_5": 45_000_000, "hgp_rep_9": 14_000_000}
    trials = integer("BP_CPU_TRIALS", long_run_sizes.get(args.code, 1_000_000))
    repeats = integer("BP_CPU_REPEATS", row["cpu_repeats"])
    def cpu(mode, n, threads, filename, offset=0):
        dest = out / filename
        with (out / "cpu.log").open("a") as log:
            mask = ",".join(map(str, cpu_ids[:threads]))
            subprocess.run(["taskset", "-c", mask, build / "cpu", workload, dest, mode, str(n),
                            str(seed+offset), str(threads), "10", ".75"], stderr=log, env=cpu_env, check=True)
        return records(dest)

    rates = [float(cpu("timing", trials, 16, f"cpu16-{i}.csv", i)[0]["complete_decode_per_second"])
             for i in range(repeats)]
    cpu_rate = statistics.median(rates)
    print(f"CPU16 median ({len(cpu_ids)} logical CPUs, {repeats} x {trials:,} trials): {cpu_rate:,.0f} X+Z/s", flush=True)
    tail_trials = integer("BP_TAIL_TRIALS", 10_000)
    cpu_tail = [float(r["complete_xz_us"]) for r in cpu("tail", tail_trials, 1, "cpu1-tail.csv")]
    ler = cpu("accuracy", integer("LER_TRIALS", 100_000), 16, "accuracy.csv")[-1]
    cpu_memory = {}
    for workers, batch in ((1, 1), (1, 1024), (16, 1024)):
        key = f"cpu{workers}_batch{batch}"
        mask = ",".join(map(str, available[:workers]))
        raw = subprocess.check_output(["taskset", "-c", mask, build / "memory", workload, str(workers), "10",
                                       str(batch), str(seed)], text=True, env=cpu_env)
        (out / f"{key}-memory.jsonl").write_text(raw)
        phases = [r for r in map(json.loads, raw.splitlines()) if r["kind"] == "phase"]
        cpu_memory[key] = {k: max(r[k] for r in phases) for k in ("rss_kib", "pss_kib")}

    array = out / "array"
    pairs, kernel_cycles, read, write = run_array(build, case, count, topology, array, tasklets)
    dpu_tail_count = integer("BP_DPU_TAIL_TRIALS", count)
    tail_pairs = list(pairs[:dpu_tail_count])
    while len(tail_pairs) < dpu_tail_count:
        first = len(tail_pairs)
        batch = min(64, dpu_tail_count - first)
        tail_case = out / "tail" / str(first) / "case"
        tail_case.mkdir(parents=True)
        prepare(workload, tail_case, build / "reference.so", batch, seed, first=first)
        extra, _, _, _ = run_array(build, tail_case, batch, (1, batch, 1), tail_case.parent / "array", tasklets)
        tail_pairs.extend(extra)
    projected = 2560 * CLOCK / statistics.mean(pairs)
    transfer_model = {}
    for label, field in (("current", "input_bytes_per_pair"), ("resident_graph", "syndrome_bytes_per_pair")):
        transfer_s = 2560 * (sizes[field] / 6.68e9 + sizes["output_bytes_per_pair"] / 4.74e9)
        kernel_s = statistics.mean(pairs) / CLOCK
        transfer_model[label] = {"serial_per_s": 2560 / (kernel_s + transfer_s),
                                 "overlap_bound_per_s": 2560 / max(kernel_s, transfer_s)}
    array_rate = devices * CLOCK / (kernel_cycles + read + write)
    def tails(data):
        quantiles = np.percentile(data, [50, 95, 99, 99.9, 100])
        return dict(mean=float(np.mean(data)), **dict(zip(("p50", "p95", "p99", "p999", "max"), map(float, quantiles))))
    cpu_latency = tails(cpu_tail)
    dpu_latency = tails(np.array(tail_pairs)*1e6/CLOCK)
    ref_power = next(r for r in records(HERE / "reference/power_conditional.csv") if r["code"] == args.code)
    watts = [float(ref_power[k]) for k in ("cpu_assumed_average_W","dpu_assumed_average_W")]
    energy = [watts[0]*1000/cpu_rate, watts[1]*1000/projected]
    result = dict(code=args.code, p=args.p, iterations=10, tasklets=tasklets, seed=seed, samples=count,
                  cpu16_logical_cpus=cpu_ids, cpu16_trials_per_repeat=trials,
                  verified_dpus=devices, topology=topology, cpu16_per_s=rates, cpu16_median_per_s=cpu_rate,
                  mean_xz_cycles=statistics.mean(pairs), xz_cycles=pairs, dpu2560_ideal_kernel_per_s=projected,
                  ideal_kernel_speedup=projected/cpu_rate, array_kernel_cycles=kernel_cycles,
                  array_read_cycles=read, array_write_cycles=write, array_transfer_and_kernel_per_s=array_rate,
                  array_speedup_vs_cpu16=array_rate/cpu_rate, cpu1_tail_trials=tail_trials,
                  dpu1_tail_trials=len(tail_pairs), cpu1_tail_us=cpu_latency, dpu1_kernel_tail_us=dpu_latency,
                  logical_error=ler, logical_error_rate=int(ler["complete_fail"])/int(ler["trials"]),
                  memory=sizes, cpu_phase_peak_memory=cpu_memory, assumed_cpu_dpu_W=watts,
                  conditional_cpu_dpu_kernel_mJ_per_pair=energy,
                  transfer_model_zero_launch=transfer_model,
                  research_reference=row)
    (out/"throughput.json").write_text(json.dumps(result, indent=2)+"\n")
    print(f"DPU2560 ideal kernel projection: {projected:,.0f} X+Z/s ({projected/cpu_rate:.2f}x CPU16)")
    print(f"DPU{devices} simulated array, kernel + channel transfers: {array_rate:,.0f} X+Z/s "
          f"({array_rate/cpu_rate:.2f}x CPU16)")
    print(f"DPU1 kernel tail ({len(tail_pairs)} trials, us): {dpu_latency}")
    print(f"Final X+Z error rate: {ler['complete_fail']}/{ler['trials']} = {result['logical_error_rate']:.6g}")
    print(f"Per-DPU memory (bytes): {sizes}")
    print(f"CPU phase peak RSS/PSS (KiB): {cpu_memory}")
    print(f"DPU2560 bandwidth model (zero launch latency, X+Z/s): {transfer_model}")
    print(f"Conditional energy (mJ/X+Z, CPU16 / ideal DPU2560): {energy[0]:.4f} / {energy[1]:.4f}")
    print(f"Results: {out/'throughput.json'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", nargs="?", const="throughput",
                        choices=("throughput", "ler", "tasklet_sweep", "transfer_model", "cpu_scaling",
                                 "dpu_tail", "decoder_memory", "conditional_energy"),
                        help="display an archived table without building the simulator")
    parser.add_argument("--code", choices=CODES, default="bb144")
    parser.add_argument("--p", type=float, choices=(.001,.002,.003,.004), default=.002)
    parser.add_argument("--out", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--support", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.reference:
        table = HERE / "reference" / f"{args.reference}.csv"
        if args.reference == "throughput":
            for row in records(table):
                display_reference(row)
        else:
            print(table.read_text().rstrip())
        return
    row = reference(args.code,args.p)
    display_reference(row)
    simulate(args, HERE/"workloads"/f"{args.code}_p{args.p:.6f}", row)


if __name__ == "__main__":
    main()
