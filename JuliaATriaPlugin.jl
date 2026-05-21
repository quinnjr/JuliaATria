#=
JuliaATria — Julia port of the ATria (Ablatio Triadum) centrality algorithm.

Faithful reimplementation of the original C++ plugin at
https://github.com/movingpictures83/ATria (Cickovski et al. 2015, 2017).

Algorithm (high-level):
  1. Read an N×N signed weighted correlation CSV.
  2. Expand to a 2N×2N matrix: each node i is split into a "+" vertex (2i)
     and a "-" vertex (2i+1). Positive edges go +↔+ and −↔−; negative
     edges go +↔− and −↔+; diagonal +↔+ and −↔− start at 1.
  3. Iterate:
     a. Copy the 2N×2N matrix.
     b. Run a modified Floyd-Warshall that multiplies path weights and
        uses even/odd parity of (i + j) to switch between max and min.
     c. For each node i, "pay" is the sum of row 2i minus 1.
     d. Pick the node with the largest |pay|. If 0, stop.
     e. Assign that node the current rank. Tied nodes share the rank.
     f. Triad removal: mark and zero edges between connected nodes and
        the selected node.
     g. Next iteration starts at currentrank += |maxnodes|.
  4. Output a Cytoscape-format NOA file matching the C++ original:
        Name<TAB>Centrality<TAB>Rank
        <name>   #<rank> <name>   <rank>      if ranked
        <name>   <name>            NR           if never selected

Contract: PluMA's Julia loader (src/languages/Julia.cxx) invokes
`input(filepath)` with the CSV path, then `run()`, then `output(filepath)`
with the destination NOA path.

Copyright (C) 2026 Joseph R. Quinn
SPDX-License-Identifier: MIT
=#

using DelimitedFiles

# ---------------------------------------------------------------------------
# Plugin state (PluMA calls input/run/output in order; state lives between
# calls as module-level globals, matching the C++ Plugin class members).
# ---------------------------------------------------------------------------

input_file::String = ""
output_file::String = ""
bacteria::Vector{String} = String[]
orig_graph::Matrix{Float32} = Matrix{Float32}(undef, 0, 0)
ranks::Vector{Int} = Int[]
gsize::Int = 0

# ---------------------------------------------------------------------------
# Modified Floyd-Warshall.
#
# Operates on an n×n matrix (n = 2 * GSIZE). At each (i, j, k), candidate
# path weight is g[i,k] * g[k,j]; parity of (i + j) selects max (even)
# or min (odd) update. Skip the diagonal and j == k. The 1-based / 0-based
# parity is preserved because both indices shift by 1 (i + j parity is
# invariant under i → i+1, j → j+1 ⇒ (i+j) → (i+j+2)).
# ---------------------------------------------------------------------------
function floyd_warshall!(g::Matrix{Float32}, n::Int)
    @inbounds for k in 1:n
        for i in 1:n
            g_ik = g[i, k]
            for j in 1:n
                if i == j || j == k
                    continue
                end
                product = g_ik * g[k, j]
                current = g[i, j]
                if iseven(i + j)
                    if current < product
                        g[i, j] = product
                    end
                else
                    if current > product
                        g[i, j] = product
                    end
                end
            end
        end
    end
    return g
end

# ---------------------------------------------------------------------------
# Build the 2N × 2N split-vertex adjacency matrix from an N × N
# signed-correlation table. Mirrors the C++ ATriaPlugin::input loop.
# ---------------------------------------------------------------------------
function build_adjacency_matrix(data::AbstractMatrix, n::Int)
    sz = 2 * n
    g = zeros(Float32, sz, sz)
    @inbounds for bac1 in 1:n
        for bac2 in 1:n
            # 1-based indices: "+" row/col for node i is row 2i-1, "-" is 2i.
            i_plus = 2 * (bac1 - 1) + 1
            i_minus = i_plus + 1
            j_plus = 2 * (bac2 - 1) + 1
            j_minus = j_plus + 1

            if bac1 != bac2
                w = Float32(data[bac1, bac2])
                if w > 0
                    g[i_plus, j_plus] = w
                    g[i_minus, j_minus] = w
                elseif w < 0
                    g[i_minus, j_plus] = w
                    g[i_plus, j_minus] = w
                end
                # w == 0: leave all four at 0.
            else
                # Diagonal: + and − vertices start at 1.
                g[i_plus, j_plus] = 1f0
                g[i_minus, j_minus] = 1f0
            end
        end
    end
    return g
end

# ---------------------------------------------------------------------------
# Main ATria loop. Returns the per-node rank vector (0 for never-selected
# nodes; positive integers, with ties sharing a rank, for selected ones).
# ---------------------------------------------------------------------------
function run_atria!(orig::Matrix{Float32}, n_nodes::Int, names::Vector{String})
    sz = 2 * n_nodes
    h_pay = zeros(Float32, n_nodes)
    rank_of = zeros(Int, n_nodes)
    currentrank = 1

    for _ in 1:n_nodes
        # 1. Copy graph for this iteration's Floyd-Warshall.
        h_g = copy(orig)

        # 2. Modified Floyd-Warshall (in place on the copy).
        floyd_warshall!(h_g, sz)

        # 3. Per-node pay: sum of the "+" row minus 1.
        for i in 1:n_nodes
            row = 2 * (i - 1) + 1
            s = 0f0
            @inbounds for j in 1:sz
                s += h_g[row, j]
            end
            h_pay[i] = s - 1f0
        end

        # 4. Find the largest |pay|.
        maxpay = -1f0
        mnode = 0
        for i in 1:n_nodes
            ap = abs(h_pay[i])
            if ap > maxpay
                mnode = i
                maxpay = ap
            end
        end
        if maxpay == 0f0
            break
        end

        # 5. Collect ties at this |pay|.
        maxnodes = Int[mnode]
        for i in 1:n_nodes
            if i != mnode && abs(h_pay[i]) == maxpay
                push!(maxnodes, i)
            end
        end

        # 6. Assign rank + remove triads for each tied node.
        for maxnode in maxnodes
            println("Node with highest pay: ", names[maxnode], ": ", h_pay[maxnode])
            rank_of[maxnode] = currentrank

            # Triad removal: zero edges connecting maxnode to anything,
            # plus edges between every pair of nodes both still connected
            # to maxnode. C++ marks with 2 then sweeps; same here.
            mp = 2 * (maxnode - 1) + 1   # maxnode "+" row (1-based)
            mm = mp + 1                  # maxnode "−" row

            @inbounds for i in 1:sz
                if div(i - 1, 2) + 1 != maxnode
                    edge_pos = orig[mp, i] != 0f0
                    edge_neg = orig[mm, i] != 0f0
                    if edge_pos || edge_neg
                        for j in (i + 1):sz
                            if div(j - 1, 2) + 1 != maxnode
                                conn_j = orig[mp, j] != 0f0 || orig[mm, j] != 0f0
                                if conn_j && orig[i, j] != 0f0
                                    orig[i, j] = 2f0
                                    orig[j, i] = 2f0
                                end
                            end
                        end
                        if edge_pos
                            orig[mp, i] = 2f0
                            orig[i, mp] = 2f0
                        end
                        if edge_neg
                            orig[mm, i] = 2f0
                            orig[i, mm] = 2f0
                        end
                    end
                end
            end

            @inbounds for idx in eachindex(orig)
                if orig[idx] == 2f0
                    orig[idx] = 0f0
                end
            end
        end

        currentrank += length(maxnodes)
    end

    return rank_of
end

# ---------------------------------------------------------------------------
# PluMA contract: input(filepath), run(), output(filepath).
#
# `filepath` here is the literal CSV path that PluMA pre-resolved against
# the pipeline Prefix; no parameter-file indirection.
# ---------------------------------------------------------------------------
function input(filepath::String)
    global input_file, bacteria, orig_graph, gsize

    input_file = filepath
    println("JuliaATria: reading network from $filepath")

    raw = readdlm(filepath, ',')

    # Header row: skip the leading "" cell, the rest are node names.
    # readdlm with a delimiter handles quotes for us; just coerce to String.
    headers = [String(strip(string(x), ['"', ' '])) for x in raw[1, 2:end]]
    bacteria = headers
    gsize = length(headers)

    # Data block: row i column j is the weight of edge i → j.
    data = Float32.(raw[2:end, 2:end])
    orig_graph = build_adjacency_matrix(data, gsize)

    println("JuliaATria: loaded $gsize nodes")
    return nothing
end

function run()
    global orig_graph, bacteria, gsize, ranks
    println("JuliaATria: running ATria on $gsize nodes")
    ranks = run_atria!(orig_graph, gsize, bacteria)
    println("JuliaATria: algorithm finished")
    return nothing
end

function output(filepath::String)
    global output_file, bacteria, ranks, gsize
    output_file = filepath
    println("JuliaATria: writing $filepath")

    # Stable sort by rank ascending. Rank 0 (unranked) sorts to the top,
    # matching the C++ bubble sort that compared 0 < any positive rank.
    perm = sortperm(ranks; alg = MergeSort)

    open(filepath, "w") do io
        println(io, "Name\tCentrality\tRank")
        for k in perm
            name = bacteria[k]
            r = ranks[k]
            if r != 0
                # Ranked: "Name<TAB>#<rank> <name><TAB><rank>"
                println(io, name, "\t#", r, " ", name, "\t", r)
            else
                # Never reached max-pay: "Name<TAB><name><TAB>NR"
                println(io, name, "\t", name, "\tNR")
            end
        end
    end

    println("JuliaATria: output complete")
    return nothing
end
