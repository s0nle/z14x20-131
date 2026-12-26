These are the scripts that ran searches 1 and 2 on the Hummingbird cluster (Slurm, Linux), kept as a record.
`build.sh`, `run132.py` and `job132.sh` belong to search 1 (1,600 chunks), `chk.py` and `job.sh` to search 2 (4,800 chunks).
They expect the folder layout used there: sources in `src/speed`, programs in `tools/bin`, the starting shapes unpacked as `data/s132.s5`.
To repeat parts of the searches from this repository, use `search.py` in the main folder instead.

`src/speed/hybrid.py` differs from the version that ran on the cluster in one place: the default folder of the programs. The runner always set that folder itself, so the default was not used. The other sources of searches 1 and 2 are unchanged.
