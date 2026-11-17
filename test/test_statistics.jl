@testitem "Statistics graph/hypergraph utilities" tags=[:statistics] begin

using PBCCompiler
using PBCCompiler: CompilationResult, MeasurementResult, find_depth, layer_assignment
using Random
using .MeasurementResult: QuantumRes
using SparseArrays
using KaHyPar
using Graphs: add_edge!, nv, ne
using SimpleWeightedGraphs: SimpleWeightedGraph, get_weight
using QuantumClifford: @P_str, @S_str, PauliOperator, nqubits
using PBCCompiler: Circuit, CircuitOp, ExpEighPiPauli, Measurement, DummyRuntime,
    DummyStabilizerRuntime, run, to_result

# Two tiny hypergraphs over 3 vertices (incidence matrices are 1-based;
# KaHyPar stores vertices 0-based internally):
#   h1: edges {1,2} and {2,3}
#   h2: edge {1,2}
A1 = sparse([1, 2, 2, 3], [1, 1, 2, 2], ones(Int, 4), 3, 2)
h1 = KaHyPar.HyperGraph(A1, ones(Int, 3), [1, 1])
A2 = sparse([1, 2], [1, 1], ones(Int, 2), 3, 1)
h2 = KaHyPar.HyperGraph(A2, ones(Int, 3), [1])

@testset "hyperedge_frequency" begin
    freq = PBCCompiler.hyperedge_frequency([h1, h2])
    @test freq == Dict([1, 2] => 2, [2, 3] => 1)
end

@testset "variant_hypergraph" begin
    vh = PBCCompiler.variant_hypergraph([h1, h2])
    # {1,2} appears in both graphs (weight +1); {2,3} only in h1 (weight -1)
    @test Int(vh.n_vertices) == 3
    @test sort(Int.(vh.e_weights)) == [-1, 1]
    verts_by_weight = Dict(
        sort(Int.(vh.hyperedges[vh.edge_indices[j]+1:vh.edge_indices[j+1]]) .+ 1) => Int(vh.e_weights[j])
        for j in 1:length(vh.edge_indices)-1)
    @test verts_by_weight == Dict([1, 2] => 1, [2, 3] => -1)
end

@testset "hyperedge_size_distribution" begin
    @test PBCCompiler.hyperedge_size_distribution(h1) == Dict(2 => 2)
end

@testset "HyperedgeCut and HyperedgeConnectivity" begin
    # parts[v+1] is the block of 0-based vertex v: blocks (0,0,1)
    parts = Int64[0, 0, 1]
    # {1,2} uncut; {2,3} spans blocks 0 and 1
    @test PBCCompiler.HyperedgeCut(h1, parts) == 1
    @test PBCCompiler.HyperedgeConnectivity(h1, parts) == 1
    all_one_block = Int64[0, 0, 0]
    @test PBCCompiler.HyperedgeCut(h1, all_one_block) == 0
    @test PBCCompiler.HyperedgeConnectivity(h1, all_one_block) == 0
end

@testset "variant_graph" begin
    g1 = SimpleWeightedGraph(3)
    add_edge!(g1, 1, 2, 1); add_edge!(g1, 2, 3, 1)
    g2 = SimpleWeightedGraph(3)
    add_edge!(g2, 1, 2, 5)
    vg = PBCCompiler.variant_graph([g1, g2])
    @test nv(vg) == 3 && ne(vg) == 2
    @test get_weight(vg, 1, 2) == 1    # present in both
    @test get_weight(vg, 2, 3) == -1   # missing from g2
end

@testset "find_depth" begin
    # find_depth only reads result.QPU_workload; stabilizer_group and
    # measurement_results are irrelevant, so a minimal dummy suffices.
    make_result(paulis) = CompilationResult(
        MeasurementResult.Type[],
        MeasurementResult.Type[QuantumRes(p, true) for p in paulis],
        S"Z",
        length(paulis),
    )

    @testset "empty QPU_workload" begin
        @test find_depth(make_result(PauliOperator[])) == []
    end

    @testset "single measurement is not dropped" begin
        layers = find_depth(make_result([P"XII"]))
        @test layers == [[Set([1])]]
    end

    @testset "all-disjoint measurements merge into one layer (previously infinite-looped)" begin
        layers = find_depth(make_result([P"XII", P"IXI", P"IIX"]))
        @test length(layers) == 1
        @test layers[1] == [Set([1]), Set([2]), Set([3])]
    end

    @testset "all-mutually-conflicting measurements each get their own layer, none dropped" begin
        layers = find_depth(make_result([P"XX", P"XX", P"XX"]))
        @test layers == [[Set([1, 2])], [Set([1, 2])], [Set([1, 2])]]
    end

    @testset "mixed: disjoint pair followed by a conflicting one starts a new layer" begin
        layers = find_depth(make_result([P"XII", P"IXI", P"XII"]))
        @test length(layers) == 2
        @test layers[1] == [Set([1]), Set([2])]
        @test layers[2] == [Set([1])]
    end

    @testset "a measurement moves ahead of an earlier one it is disjoint from" begin
        result = make_result([P"XII", P"IXI", P"XII", P"IIX"])
        @test layer_assignment(result) == [1, 1, 2, 1]
        @test find_depth(result) == [[Set([1]), Set([2]), Set([3])], [Set([1])]]
    end

    @testset "a conflict does not cut the layer short" begin
        # consecutive-run binning gave 3 layers here: {1}, {2,3}, {4}
        result = make_result([P"XII", P"XII", P"IXI", P"IXI"])
        @test layer_assignment(result) == [1, 2, 1, 2]
        @test length(find_depth(result)) == 2
    end

    @testset "identity Pauli has no support and lands in the first layer" begin
        result = make_result([P"XI", P"XI", P"II"])
        @test layer_assignment(result) == [1, 2, 1]
    end

    @testset "random workloads: valid and minimal layering" begin
        support(p) = Set(q for q in 1:nqubits(p) if p[q] != (false, false))
        # the consecutive-run binning this replaced
        function consecutive_run_depth(supports)
            depth, i, n = 0, 1, length(supports)
            while i <= n
                layer = [supports[i]]
                i += 1
                while i <= n && all(isdisjoint(supports[i], s) for s in layer)
                    push!(layer, supports[i])
                    i += 1
                end
                depth += 1
            end
            return depth
        end
        # longest chain of pairwise-ordered (overlapping) measurements
        function longest_chain(supports)
            len = ones(Int, length(supports))
            for j in eachindex(supports), i in 1:j-1
                isdisjoint(supports[i], supports[j]) || (len[j] = max(len[j], len[i] + 1))
            end
            return maximum(len; init=0)
        end
        rng = Random.MersenneTwister(7)
        for _ in 1:200
            nq, nm = rand(rng, 1:8), rand(rng, 0:25)
            paulis = PauliOperator[
                PauliOperator(0x0, rand(rng, nq) .< 0.3, rand(rng, nq) .< 0.3) for _ in 1:nm]
            supports = support.(paulis)
            result = make_result(paulis)
            assignment = layer_assignment(result)
            layers = find_depth(result)

            @test length(assignment) == nm
            @test sum(length, layers; init=0) == nm
            @test all(!isempty, layers)
            # find_depth is layer_assignment grouped, in workload order
            @test all(layers[l] == supports[findall(==(l), assignment)] for l in eachindex(layers))
            # measurements sharing a qubit keep their order, so no layer holds two of them
            @test all(assignment[i] < assignment[j]
                      for j in 1:nm for i in 1:j-1 if !isdisjoint(supports[i], supports[j]))
            @test length(layers) == longest_chain(supports)
            @test length(layers) <= consecutive_run_depth(supports)
        end
    end

    @testset "layer count never exceeds QPUDuration" begin
        result = make_result([P"XII", P"IXI", P"XII", P"IIX"])
        @test length(find_depth(result)) <= result.QPUDuration
    end

    @testset "terminates and stays within QPUDuration on a real compiled circuit" begin
        circuit() = Circuit(CircuitOp.Type[
            ExpEighPiPauli(P"Z", [1]),
            Measurement(P"Z", 1, [1]),
            Measurement(P"Z", 2, [2]),
        ])
        for rt in (DummyRuntime(), DummyStabilizerRuntime())
            state = run(copy(circuit()), rt)
            result = to_result(state)
            layers = find_depth(result)
            @test length(layers) <= result.QPUDuration
            @test sum(length, layers; init=0) == length(result.QPU_workload)
        end
    end
end

end
