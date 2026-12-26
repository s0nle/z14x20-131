#!/bin/bash
# Build the programs into tools/bin (names keep .exe so hybrid.py is the same file as on Windows).
set -e; cd "$(dirname "$0")"; S=src/speed; B=tools/bin; A="-O3 -march=haswell -mtune=broadwell"
gcc $A -ffast-math -fno-finite-math-only -DNUDGE=400 -DDEFL=0.95f -DEVERY=10 $S/bnb.c -o $B/bnb10t.exe -lm
gcc $A -ffast-math -fno-finite-math-only -DNUDGE=400 -DDEFL=0.95f -DEVERY=10 -DTCHK=0 $S/bnb.c -o $B/bnb10t_t0.exe -lm
F="$A -DSKIP=7 -DHEAD=1 -DLATE=1 -DLAZY=1 -DBUDGET=1 -DSCORE=1"
gcc $F $S/fast.c -o $B/rowscore3.exe -lm; cp $B/rowscore3.exe $B/rowscore2.exe; cp $B/rowscore3.exe $B/rowscore.exe
gcc $F -DLIVESC=6 $S/fast.c -o $B/rowscore5.exe -lm
ls -l $B; sha256sum $B/* src/speed/* zcheck.py 2>/dev/null | cut -c1-16,65-
