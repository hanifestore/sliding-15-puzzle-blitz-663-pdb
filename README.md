# Sliding 15-Puzzle Blitz: 6-6-3 Additive PDB IDA*

Entry for the make.fun bounty "Sliding 15-Puzzle Blitz: Fastest Solver".

Reads boards from standard input (4 lines of 4 integers each, 0 = blank,
several boards back to back) and writes, one per line, the minimum number
of single-tile slides to reach the solved board.

Method: IDA* with a transposition table, guided by additive (disjoint)
pattern databases. Tiles are partitioned 6-6-3 (left half / right half /
bottom row); reading the same partition on the transposed board gives a
second lower bound and the heuristic is the maximum of the two. The
right-half group is the mirror image of the left-half group, so a single
precomputed 6-tile table serves both. Tables live in `data.txt`
(base64 + lzma text) and store, per placement of the group tiles, the
pattern-database value minus the group's Manhattan sum, so the heuristic
is the Manhattan total plus the sum of group deltas.

Run it:

    python3 -P -s main.py < sample.txt

Standard library only, no network.

MIT License

SPDX-License-Identifier: MIT
