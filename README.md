# JuliaATria

Julia port of the **ATria** (Ablatio Triadum) centrality algorithm for
PluMA, the [Plugin-based Microbiome Analysis](https://github.com/FIUBioRG/PluMA)
framework. ATria computes node centrality on signed weighted correlation
networks by iteratively removing triads; it was introduced in
Cickovski et al. (2015, 2017) and is the canonical centrality measure
in the upstream PluMA microbiome pipelines.

This implementation is a faithful, byte-for-byte port of the original
C++ plugin at
[movingpictures83/ATria](https://github.com/movingpictures83/ATria).
On the reference 126-node oral-microbiome correlation network
(`example/corrP.never.csv`), the output is sort-identical to the C++
plugin's output.

## Requirements

- PluMA built with `--with-julia` (the Julia plugin loader merged
  upstream in [FIUBioRG/PluMA#15](https://github.com/FIUBioRG/PluMA/pull/15))
- Julia 1.9+ (tested on 1.12)
- `libjulia` discoverable by `pluma` at runtime (via `LD_LIBRARY_PATH`
  or `JULIA_HOME`)

## Installation

```bash
git clone https://github.com/quinnjr/JuliaATria.git
ln -sfn "$(pwd)/JuliaATria" /path/to/PluMA/plugins/JuliaATria
```

PluMA's Julia loader globs `<plugins>/<Name>/<Name>Plugin.jl` and
invokes the `input(filepath::String)` / `run()` / `output(filepath::String)`
methods defined inside; no other glue is needed.

## Usage

```text
# config.txt
Prefix plugins/JuliaATria/example/
Plugin JuliaATria  inputfile corrP.never.csv  outputfile corrP.never.JuliaATria.noa
```

```bash
cd /path/to/PluMA
./pluma plugins/JuliaATria/example/config.txt
```

## Algorithm

For a signed weighted N × N correlation matrix:

1. **Split-vertex expansion** — each node `i` becomes a "+" vertex `2i`
   and a "−" vertex `2i+1`. Positive edges run `+↔+` and `−↔−`;
   negative edges run `+↔−` and `−↔+`; diagonal `+↔+` and `−↔−` start
   at 1. The result is a 2N × 2N matrix `G`.
2. **Iterate** for up to N rounds:
   1. Copy `G` and run a modified Floyd-Warshall on the copy: candidate
      path weight is `G[i,k] * G[k,j]` (multiplicative, not additive);
      parity of `i + j` selects max (even) or min (odd) update.
   2. For each node `i`, define **pay** as `Σⱼ G[2i, j] − 1`.
   3. Pick the node with the largest `|pay|`. If 0, stop.
   4. Record the iteration rank for that node (tied nodes share the
      rank; the next iteration's rank skips past the tie count).
   5. Remove the selected node's triads: zero every edge between two
      nodes that are both still connected to the selected node, plus
      the selected node's own edges.
3. **Output** a Cytoscape-format NOA file:

   ```text
   Name<TAB>Centrality<TAB>Rank
   <name>   #<rank> <name>   <rank>       # if ranked
   <name>   <name>            NR            # if never selected
   ```

## Test fixture

`example/` contains the canonical ATria fixture from the upstream C++
plugin:

| File | Contents |
|---|---|
| `corrP.never.csv` | 126-node oral-microbiome signed correlation network |
| `corrP.never.JuliaATria.noa.expected` | Reference NOA output (byte-identical to the C++ plugin's output on the same input) |
| `config.txt` | PluMA pipeline driving JuliaATria on the fixture |

To exercise via PluMA's official test harness:

```bash
cd /path/to/PluMA
python3 testPluMA.py JuliaATria
# Testing JuliaATria...                            [PASS]
# Passing Rate: 100.0%
```

## License

MIT — see [`LICENSE`](LICENSE).

## References

- Cickovski, T. et al. (2015, 2017). The Ablatio Triadum (ATria) centrality
  algorithm.
- Original C++ implementation: <https://github.com/movingpictures83/ATria>.
