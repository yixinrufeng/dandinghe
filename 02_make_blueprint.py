#!/usr/bin/env python3

import argparse
import math
from pathlib import Path


parser = argparse.ArgumentParser()

parser.add_argument("--pop", required=True)
parser.add_argument("--sfs", required=True)
parser.add_argument("--bamlist", required=True)
parser.add_argument("--software", required=True)
parser.add_argument("--mu", required=True, type=float)
parser.add_argument("--generation", type=float, default=12.55)
parser.add_argument("--ninput", type=int, default=200)
parser.add_argument("--seed", type=int, default=12345)

args = parser.parse_args()

with open(args.bamlist) as f:
    bams = [x.strip() for x in f if x.strip()]

N = len(bams)

if N < 2:
    raise ValueError("At least two diploid individuals are required")

if len(set(bams)) != N:
    raise ValueError("Duplicated BAM files")

nseq = N * 2


with open(args.sfs) as f:
    lines = [x.strip() for x in f if x.strip()]

if len(lines) != 1:
    raise ValueError("Expected one genome-wide SFS")

sfs = [float(x) for x in lines[0].split()]

if any(not math.isfinite(x) or x < 0 for x in sfs):
    raise ValueError("Invalid SFS values")

# ANGSD可能在折叠SFS后保留零值类别
if len(sfs) == nseq + 1:

    if any(x > 1e-8 for x in sfs[N + 1:]):
        raise ValueError("Input SFS does not appear to be folded")

    sfs = sfs[:N + 1]

elif len(sfs) != N + 1:

    raise ValueError(
        f"Unexpected SFS length: {len(sfs)}"
    )


L = round(sum(sfs))

monomorphic = sfs[0]

polymorphic = sfs[1:]

if sum(polymorphic) <= 0:
    raise ValueError("No polymorphic sites")

sfs_string = " ".join(
    f"{x:.6f}" for x in polymorphic
)

max_breakpoints = nseq - 2

nrand = sorted(set(
    max(1, round(max_breakpoints * p))
    for p in [0.25, 0.50, 0.75, 1.00]
))

nrand_string = " ".join(map(str, nrand))

Path("blueprint").mkdir(exist_ok=True)
Path("Results").mkdir(exist_ok=True)

project_dir = Path(
    f"Results/{args.pop}"
).resolve()

software = Path(args.software).resolve()

if not (software / "Stairbuilder.class").exists():
    raise ValueError("Cannot find Stairbuilder.class")


blueprint = f"""# Stairway Plot 2 blueprint

popid: {args.pop}
nseq: {nseq}
L: {L}
whether_folded: true
SFS: {sfs_string}

smallest_size_of_SFS_bin_used_for_estimation: 1
largest_size_of_SFS_bin_used_for_estimation: {N}

pct_training: 0.67
nrand: {nrand_string}

project_dir: {project_dir}
stairway_plot_dir: {software}

ninput: {args.ninput}
random_seed: {args.seed}

mu: {args.mu}
year_per_generation: {args.generation}

plot_title: {args.pop}
xrange: 0,0
yrange: 0,0
xspacing: 2
yspacing: 2
fontsize: 14
"""

outfile = Path(
    f"blueprint/{args.pop}.blueprint"
)

outfile.write_text(blueprint)


print("Population:", args.pop)
print("Diploid individuals:", N)
print("Number of sequences:", nseq)
print("Callable sequence length:", L)
print("Monomorphic sites:", monomorphic)
print("Polymorphic sites:", sum(polymorphic))
print("SFS bins:", len(polymorphic))
print("Random breakpoints:", nrand_string)
print("Mutation rate:", args.mu)
print("Generation time:", args.generation)
print("Blueprint:", outfile)
