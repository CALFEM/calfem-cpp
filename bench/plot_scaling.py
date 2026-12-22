#!/usr/bin/env python3
"""Plot cantilever3d results (CSV files from --csv or run_scaling.sh) against the problem size.

    python3 bench/plot_scaling.py scaling.csv [more.csv ...] [--output scaling.png] [--show]

One line per variant (version, solver, assembly), e.g. serial cg and serial mf now, and the OpenMP,
MPI and CUDA versions later when their programs write the same columns. Four panels: time of the
main phases, CG iterations, operator kernel throughput, and memory. Needs matplotlib.
"""

import argparse
import csv
import sys
from collections import defaultdict


def read_rows(files):
    rows = []
    for name in files:
        with open(name, newline="") as f:
            rows.extend(csv.DictReader(f))
    return rows


def variant(row):
    label = f"{row['version']} {row['solver']}"
    if row.get("assembly") not in (None, "", "none", "search"):
        label += f" ({row['assembly']})"
    return label


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("csv", nargs="+", help="CSV files written by cantilever3d --csv")
    parser.add_argument("--output", default="scaling.png", help="image file (default scaling.png)")
    parser.add_argument("--show", action="store_true", help="also show the figure in a window")
    args = parser.parse_args()

    try:
        import matplotlib

        if not args.show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        sys.exit("plot_scaling.py needs matplotlib (pip install matplotlib)")

    groups = defaultdict(list)
    for row in read_rows(args.csv):
        groups[variant(row)].append(row)
    if not groups:
        sys.exit("no results in " + ", ".join(args.csv))

    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    (ax_time, ax_iter), (ax_kernel, ax_mem) = axes

    for label, rows in sorted(groups.items()):
        rows.sort(key=lambda r: int(r["dofs"]))
        dofs = [int(r["dofs"]) for r in rows]

        def col(name):
            return [float(r[name]) for r in rows]

        line = ax_time.loglog(dofs, col("time_total"), "o-", label=f"{label}: total")[0]
        ax_time.loglog(dofs, col("time_solve"), "s--", color=line.get_color(), label=f"{label}: solve")
        ax_time.loglog(dofs, col("time_assembly"), "^:", color=line.get_color(), label=f"{label}: assembly/setup")

        if rows[0]["solver"] != "direct":
            ax_iter.loglog(dofs, col("iterations"), "o-", color=line.get_color(), label=label)

        ax_kernel.semilogx(dofs, col("kernel_gflops"), "o-", color=line.get_color(), label=f"{label}: GFLOP/s")
        ax_kernel.semilogx(dofs, col("kernel_gbytes_per_second"), "s--", color=line.get_color(),
                           label=f"{label}: GB/s")

        ax_mem.loglog(dofs, [b / 1e6 for b in col("operator_bytes")], "o-", color=line.get_color(),
                      label=f"{label}: operator")
        ax_mem.loglog(dofs, [b / 1e6 for b in col("peak_rss_bytes")], "s--", color=line.get_color(),
                      label=f"{label}: peak RSS")

    ax_time.set(title="Time per phase", xlabel="dofs", ylabel="seconds")
    ax_iter.set(title="CG iterations", xlabel="dofs", ylabel="iterations")
    ax_kernel.set(title="Operator kernel (spmv / soli8_apply)", xlabel="dofs", ylabel="GFLOP/s, GB/s")
    ax_mem.set(title="Memory", xlabel="dofs", ylabel="MB")
    for ax in axes.flat:
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=7)

    fig.tight_layout()
    fig.savefig(args.output, dpi=120)
    print(f"wrote {args.output}")
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
