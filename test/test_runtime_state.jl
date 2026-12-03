@testitem "CompilerState copy isolates runtime state" tags=[:runtime] begin
##
using PBCCompiler
using PBCCompiler: Circuit, CircuitOp, Measurement, ExpEighPiPauli, SimRuntime,
    DummyRuntime, DummyStabilizerRuntime, HybridRuntime, StabilizerRuntime,
    DummyHybridRuntime, DummyHybridStabilizerRuntime,
    build_compilerstate, do_quantum_step
using QuantumClifford: @P_str

# One pi/8 rotation -> one gadget, so the runtime carries a
# GeneralizedStabilizer, an `activated` bit, and telemetry to be isolated.
gadget_circuit() = Circuit(CircuitOp.Type[
    CircuitOp.ExpEighPiPauli(P"Z", [1]),
    CircuitOp.Measurement(P"Z", 1, [1]),
])

@testset "copy does not alias gadget-state memory" begin
    state = build_compilerstate(gadget_circuit(), SimRuntime(), nothing)
    @test state.runtime.quantum_memory !== nothing
    @test !any(state.runtime.activated)
    @test !any(state.runtime.collapsed)

    original_chi = length(state.runtime.quantum_memory.destabweights)

    other = copy(state)
    @test other.runtime !== state.runtime
    @test other.runtime.quantum_memory !== state.runtime.quantum_memory
    @test other.runtime.activated !== state.runtime.activated
    @test other.runtime.collapsed !== state.runtime.collapsed
    @test other.runtime.invsparsity_history !== state.runtime.invsparsity_history

    # Drive a full measurement on the copy. It activates a gadget qubit (applying
    # the deferred T), projects the gadget register, and records telemetry.
    other = do_quantum_step(other)
    @test any(other.runtime.activated)

    # None of that may be visible through the original, which has not measured
    # anything yet. Before the deep copy this failed: the original saw the
    # activation bit set and would skip its own deferred T gate.
    @test !any(state.runtime.activated)
    @test isempty(state.runtime.invsparsity_history)
    @test length(state.runtime.quantum_memory.destabweights) == original_chi
end

@testset "copy does not alias activated for DummyRuntime" begin
    state = build_compilerstate(gadget_circuit(), DummyRuntime(), nothing)
    @test !any(state.runtime.activated)
    @test !any(state.runtime.collapsed)

    other = copy(state)
    @test other.runtime !== state.runtime
    @test other.runtime.activated !== state.runtime.activated
    @test other.runtime.collapsed !== state.runtime.collapsed

    other = do_quantum_step(other)
    @test any(other.runtime.activated)
    # Must not be visible through the original -- same aliasing bug class as
    # SimRuntime's gadget register, now for the dummy's activation bits.
    @test !any(state.runtime.activated)
end

@testset "copy does not alias activated for DummyStabilizerRuntime" begin
    state = build_compilerstate(gadget_circuit(), DummyStabilizerRuntime(), nothing)
    @test !any(state.runtime.activated)

    other = copy(state)
    @test other.runtime !== state.runtime
    @test other.runtime.activated !== state.runtime.activated

    other = do_quantum_step(other)
    @test any(other.runtime.activated)
    @test !any(state.runtime.activated)
end

@testset "copy does not alias gadget-state memory for HybridRuntime" begin
    state = build_compilerstate(gadget_circuit(), HybridRuntime(), nothing)
    @test state.runtime.quantum_memory !== nothing
    @test !any(state.runtime.activated)
    @test !any(state.runtime.collapsed)

    original_chi = length(state.runtime.quantum_memory.destabweights)

    other = copy(state)
    @test other.runtime !== state.runtime
    @test other.runtime.quantum_memory !== state.runtime.quantum_memory
    @test other.runtime.activated !== state.runtime.activated
    @test other.runtime.collapsed !== state.runtime.collapsed
    @test other.runtime.invsparsity_history !== state.runtime.invsparsity_history

    other = do_quantum_step(other)
    @test any(other.runtime.activated)
    # gadget_circuit() has a single isolated gadget qubit, so the same
    # `_mark_collapsed!` structural detection SimRuntime uses (see the
    # "copy does not alias gadget-state memory" testset above) fires here too.
    @test any(other.runtime.collapsed)

    # Before HybridRuntime was added to `_RuntimeWithMutableFields`, `copy`
    # fell through to the identity fallback and this state was shared.
    @test !any(state.runtime.activated)
    @test !any(state.runtime.collapsed)
    @test isempty(state.runtime.invsparsity_history)
    @test length(state.runtime.quantum_memory.destabweights) == original_chi
end

@testset "copy does not alias activated for DummyHybridRuntime" begin
    state = build_compilerstate(gadget_circuit(), DummyHybridRuntime(), nothing)
    @test !any(state.runtime.activated)
    @test !any(state.runtime.collapsed)

    other = copy(state)
    @test other.runtime !== state.runtime
    @test other.runtime.activated !== state.runtime.activated
    @test other.runtime.collapsed !== state.runtime.collapsed

    other = do_quantum_step(other)
    @test any(other.runtime.activated)
    @test any(other.runtime.collapsed)
    @test !any(state.runtime.activated)
    @test !any(state.runtime.collapsed)
end

@testset "copy does not alias activated for DummyHybridStabilizerRuntime" begin
    state = build_compilerstate(gadget_circuit(), DummyHybridRuntime(0), nothing)
    other = PBCCompiler.transition(state)
    @test other.runtime isa DummyHybridStabilizerRuntime
    @test !any(other.runtime.activated)

    copied = copy(other)
    @test copied.runtime !== other.runtime
    @test copied.runtime.activated !== other.runtime.activated

    copied = do_quantum_step(copied)
    @test any(copied.runtime.activated)
    @test !any(other.runtime.activated)
end

@testset "copy leaves the tableau and circuit independent" begin
    state = build_compilerstate(gadget_circuit(), SimRuntime(), nothing)
    other = copy(state)
    @test other.stabilizer_group !== state.stabilizer_group
    @test other.circuit !== state.circuit
    @test other.classical_register !== state.classical_register
    @test other.measurement_results !== state.measurement_results
end

@testset "shots do not concatenate invsparsity telemetry" begin
    # `run` takes the runtime by value, but its contents used to be shared: the
    # history vector was never reset, so shot N returned shot 1..N's telemetry.
    rt = SimRuntime()
    circuit = gadget_circuit()
    lengths = Int[]
    for _ in 1:3
        result_state = PBCCompiler.run(copy(circuit), rt, nothing)
        push!(lengths, length(result_state.runtime.invsparsity_history))
    end
    @test allequal(lengths)
    @test isempty(rt.invsparsity_history)
end
##
end

@testitem "execution loop is type stable" tags=[:runtime] begin
##
using PBCCompiler
using PBCCompiler: Circuit, CircuitOp, SimRuntime, build_compilerstate, execute!,
    do_quantum_step, get_measurement_result, quantum_measurement
using QuantumClifford: @P_str

state = build_compilerstate(Circuit(CircuitOp.Type[
    CircuitOp.ExpEighPiPauli(P"Z", [1]),
    CircuitOp.Measurement(P"Z", 1, [1]),
]), SimRuntime(), nothing)

# `run` itself is deliberately not checked: whether a circuit has magic-state
# gadgets is a runtime property, so the compiled state's type genuinely varies
# and `run` is the function barrier in front of it. What must stay concrete is
# everything *inside* the per-measurement loop -- when these infer as `Any`,
# every stabilizer-row commutation check becomes a dynamic dispatch.
@testset "per-measurement loop infers concretely" begin
    S = typeof(state)
    @test isconcretetype(S)
    @test Base.return_types(execute!, (S,)) == [S]
    @test Base.return_types(do_quantum_step, (S, Vector{Int})) == [S]

    rt = typeof(state.runtime)
    @test isconcretetype(rt)
    @test Base.return_types(quantum_measurement, (rt, CircuitOp.Type, Int)) == [Tuple{rt, Bool}]

    measres = only(Base.return_types(get_measurement_result, (S, CircuitOp.Type)))
    @test !(measres === Any)
    @test S <: measres.b.parameters[2]  # Union{Nothing, Tuple{MeasurementResult, S}}
end
##
end

@testitem "compile-once sampling matches repeated run" tags=[:runtime] begin
##
using PBCCompiler
using PBCCompiler: Circuit, CircuitOp, SimRuntime, get_distribution,
    build_compilerstate, execute!, get_bit_number
using QuantumClifford: @P_str
using Random: seed!

# Two T gates and two measurements: enough for gadget measurements and for
# dependent outcomes, so a desynced gadget register would show up in the counts.
circuit = Circuit(CircuitOp.Type[
    CircuitOp.ExpEighPiPauli(P"XY", [1, 2]),
    CircuitOp.ExpQuatPiPauli(P"ZX", [1, 2]),
    CircuitOp.ExpEighPiPauli(P"YZ", [1, 2]),
    CircuitOp.Measurement(P"Z", 1, [1]),
    CircuitOp.Measurement(P"Z", 2, [2]),
])

"Sampling loop as it was before compilation was amortized across shots."
function run_per_shot(input_circuit, rt, num_shots)
    num_bits = get_bit_number(input_circuit)
    data = zeros(Int, num_shots)
    for i in 1:num_shots
        register = PBCCompiler.run(copy(input_circuit), rt, nothing).classical_register
        bits = join(Int.(register[1:num_bits]))
        data[i] = parse(Int, bits; base=2)
    end
    return data
end

@testset "same outcomes as compiling per shot" begin
    for shots in (25, 100)
        seed!(4242); expected = run_per_shot(circuit, SimRuntime(), shots)
        seed!(4242); (_, actual) = get_distribution(circuit, SimRuntime(), nothing, shots)
        @test actual == expected
    end
end

@testset "sampling is reproducible under a seed" begin
    seed!(7); first_run  = get_distribution(circuit, SimRuntime(), nothing, 50)
    seed!(7); second_run = get_distribution(circuit, SimRuntime(), nothing, 50)
    @test first_run == second_run
end

@testset "sampling does not mutate the input circuit" begin
    before = copy(circuit)
    get_distribution(circuit, SimRuntime(), nothing, 10)
    @test length(circuit) == length(before)
    @test all(circuit[i] == before[i] for i in eachindex(circuit))
end

@testset "shots off one compilation are independent" begin
    # Each shot must start from the compiled state, not from the previous
    # shot's collapsed one. If `copy` aliased the gadget register every shot
    # after the first would be forced onto one branch.
    compiled = build_compilerstate(copy(circuit), SimRuntime(), nothing)
    seed!(31)
    function run_shot(compiled)
        s = copy(compiled)
        while !PBCCompiler._execution_complete(s)
            s = execute!(s)
        end
        return s.classical_register[1:2]
    end
    outcomes = [run_shot(compiled) for _ in 1:60]
    @test !allequal(outcomes)
    # The compiled state itself is untouched: nothing measured yet.
    @test all(isnothing, compiled.classical_register)
    @test !any(compiled.runtime.activated)
end
##
end

@testitem "HybridRuntime converts into HybridStabilizerRuntime at its threshold" tags=[:runtime] begin
##
using PBCCompiler
using PBCCompiler: Circuit, CircuitOp, HybridRuntime, HybridStabilizerRuntime,
    SimRuntime, StabilizerRuntime, to_result, num_gadget_qubits
using PBCCompiler: MeasurementResult, _gadget_block_qpu_load
using .MeasurementResult: QuantumRes
using QuantumClifford: @P_str, nqubits
using Random: seed!
using Moshi.Data: isa_variant

# Three independent pi/8 rotations -> three magic-state gadgets on 3 input
# qubits, so a maximum width of 4 (input width + 1) is exceeded partway through
# the run (one gadget resolves pre-transition, two post-transition) rather than
# on the very first or last step.
three_gadget_circuit = Circuit(CircuitOp.Type[
    CircuitOp.ExpEighPiPauli(P"Z", [1]),
    CircuitOp.ExpEighPiPauli(P"Z", [2]),
    CircuitOp.ExpEighPiPauli(P"Z", [3]),
    CircuitOp.Measurement(P"Z", 1, [1]),
    CircuitOp.Measurement(P"Z", 2, [2]),
    CircuitOp.Measurement(P"Z", 3, [3]),
])

@testset "converts before the width would exceed maximum_width" begin
    result = PBCCompiler.run(copy(three_gadget_circuit), HybridRuntime(4), nothing)
    @test result.runtime isa HybridStabilizerRuntime
    @test count(result.runtime.activated) >= 1

    # Pins the collapse-detection this fix adds: the first measurement here
    # touches only one (not-yet-activated) gadget qubit and is resolved
    # pre-transition, so it must classify ClassicalBiasedRes just like
    # SimRuntime would -- not QuantumRes, which is what it would classify as
    # if collapse detection silently stopped firing pre-transition.
    @test isa_variant(result.measurement_results[1], MeasurementResult.ClassicalBiasedRes)

    out = to_result(result)
    num_input_qubits = nqubits(result.stabilizer_group) - num_gadget_qubits(result.runtime)
    expected_width = num_input_qubits + count(result.runtime.activated_at_transition)
    @test nqubits(out.stabilizer_group) == expected_width
    # activated_at_transition is a snapshot: it must not grow as `activated`
    # keeps being mutated for the rest of the run after conversion.
    @test count(result.runtime.activated_at_transition) <= count(result.runtime.activated)
    @test out.QPUDuration == length(out.QPU_workload)

    # Regression check for the pre/post-transition QPU_workload width
    # mismatch. `three_gadget_circuit`'s own pre-transition measurement only
    # ever touches one gadget qubit, so the natural run above never actually
    # exercises the multi-qubit padding path. Force a pre-transition
    # measurement with joint support on two gadget qubits to confirm it still
    # comes out at
    # the same width as the post-transition entries, with the input-qubit
    # segment (qubit 1) forced to identity rather than leaking its Z support.
    num_qubits = nqubits(result.stabilizer_group)
    @test num_qubits == 6   # 3 input qubits + 3 gadgets, per three_gadget_circuit above
    padded_state = copy(result)
    padded_state.measurement_results[1] = QuantumRes(P"Z__XZ_", true)
    padded_out = to_result(padded_state)
    @test all(nqubits(entry.pauli) == num_qubits for entry in padded_out.QPU_workload)
    kept = padded_out.QPU_workload[1]
    @test all(kept.pauli[i] == (false, false) for i in 1:num_input_qubits)
end

@testset "never converts when maximum_width is nothing" begin
    seed!(1)
    result = PBCCompiler.run(copy(three_gadget_circuit), HybridRuntime(), nothing)
    @test result.runtime isa HybridRuntime

    # A HybridRuntime that never converts now behaves exactly like
    # SimRuntime for the whole run: it shares SimRuntime's `collapsed` field
    # and collapse-aware `to_result`, so isolated gadgets are reclassified
    # ClassicalBiasedRes and excluded from QPU_workload the same way.
    hybrid_out = to_result(result)
    seed!(1)
    sim_result = PBCCompiler.run(copy(three_gadget_circuit), SimRuntime(), nothing)
    sim_out = to_result(sim_result)
    @test nqubits(hybrid_out.stabilizer_group) == nqubits(sim_out.stabilizer_group)
    @test length(hybrid_out.QPU_workload) == length(sim_out.QPU_workload)
    @test result.runtime.collapsed == sim_result.runtime.collapsed
    @test any(result.runtime.collapsed)
end

@testset "_gadget_block_qpu_load embed_width pads with identity on the complement" begin
    gadgetqubits = 3:5
    embed_width = 6
    quantum = MeasurementResult.Type[
        QuantumRes(P"IIXZII", true),
        QuantumRes(P"IIIZYI", false),
    ]
    narrow = _gadget_block_qpu_load(quantum, gadgetqubits)
    padded = _gadget_block_qpu_load(quantum, gadgetqubits, embed_width)

    @test length(padded) == length(narrow)
    @test all(nqubits(entry.pauli) == embed_width for entry in padded)
    # Restricted back to gadgetqubits, padded entries agree with the narrow ones.
    @test all(padded[i].pauli[gadgetqubits] == narrow[i].pauli for i in eachindex(narrow))
    # The complement of gadgetqubits (the input-qubit segment) is identity.
    complement = setdiff(1:embed_width, gadgetqubits)
    @test all(entry.pauli[i] == (false, false) for entry in padded, i in complement)
end
##
end

@testitem "DummyHybridRuntime converts into DummyHybridStabilizerRuntime at its threshold" tags=[:runtime] begin
##
using PBCCompiler
using PBCCompiler: Circuit, CircuitOp, DummyHybridRuntime, DummyHybridStabilizerRuntime,
    DummyRuntime, to_result, num_gadget_qubits
using QuantumClifford: @P_str, nqubits
using Random: seed!

# Same shape as the HybridRuntime testitem: three independent pi/8 rotations
# -> three magic-state gadgets on 3 input qubits, so a maximum width of 4 is
# exceeded partway through the run rather than on the very first or last step.
three_gadget_circuit = Circuit(CircuitOp.Type[
    CircuitOp.ExpEighPiPauli(P"Z", [1]),
    CircuitOp.ExpEighPiPauli(P"Z", [2]),
    CircuitOp.ExpEighPiPauli(P"Z", [3]),
    CircuitOp.Measurement(P"Z", 1, [1]),
    CircuitOp.Measurement(P"Z", 2, [2]),
    CircuitOp.Measurement(P"Z", 3, [3]),
])

@testset "converts before the width would exceed maximum_width" begin
    result = PBCCompiler.run(copy(three_gadget_circuit), DummyHybridRuntime(4), nothing)
    @test result.runtime isa DummyHybridStabilizerRuntime
    @test count(result.runtime.activated) >= 1

    out = to_result(result)
    num_input_qubits = nqubits(result.stabilizer_group) - num_gadget_qubits(result.runtime)
    expected_width = num_input_qubits + count(result.runtime.activated_at_transition)
    @test nqubits(out.stabilizer_group) == expected_width
    # activated_at_transition is a snapshot: it must not grow as `activated`
    # keeps being mutated for the rest of the run after conversion.
    @test count(result.runtime.activated_at_transition) <= count(result.runtime.activated)
    @test out.QPUDuration == length(out.QPU_workload)
end

@testset "never converts when maximum_width is nothing" begin
    seed!(1)
    result = PBCCompiler.run(copy(three_gadget_circuit), DummyHybridRuntime(), nothing)
    @test result.runtime isa DummyHybridRuntime

    # A DummyHybridRuntime that never converts now behaves exactly like
    # DummyRuntime for the whole run: it shares DummyRuntime's `collapsed`
    # field and collapse-aware `to_result`, so isolated gadgets are
    # reclassified ClassicalBiasedRes and excluded from QPU_workload the same way.
    hybrid_out = to_result(result)
    seed!(1)
    dummy_result = PBCCompiler.run(copy(three_gadget_circuit), DummyRuntime(), nothing)
    dummy_out = to_result(dummy_result)
    @test nqubits(hybrid_out.stabilizer_group) == nqubits(dummy_out.stabilizer_group)
    @test length(hybrid_out.QPU_workload) == length(dummy_out.QPU_workload)
    @test result.runtime.collapsed == dummy_result.runtime.collapsed
    @test any(result.runtime.collapsed)
end
##
end

@testitem "hybrid threshold endpoints reproduce the stabilizer and sim runtimes exactly" tags=[:runtime] begin
##
using PBCCompiler
using PBCCompiler: Circuit, CircuitOp, HybridRuntime, HybridStabilizerRuntime,
    DummyHybridRuntime, DummyHybridStabilizerRuntime, SimRuntime, StabilizerRuntime,
    DummyRuntime, DummyStabilizerRuntime, to_result
using QuantumClifford: @P_str
using Random: seed!
using Moshi.Data: variant_name

# 3 input qubits + 3 gadgets: n_input = 3, full width N = 6
three_gadget_circuit = Circuit(CircuitOp.Type[
    CircuitOp.ExpEighPiPauli(P"Z", [1]),
    CircuitOp.ExpEighPiPauli(P"Z", [2]),
    CircuitOp.ExpEighPiPauli(P"Z", [3]),
    CircuitOp.Measurement(P"Z", 1, [1]),
    CircuitOp.Measurement(P"Z", 2, [2]),
    CircuitOp.Measurement(P"Z", 3, [3]),
])
n_input, N = 3, 6

# Everything a sweep result file stores, in comparable form
signature(r) = (
    [(variant_name(m), m.pauli, m.result) for m in r.measurement_results],
    [(variant_name(m), m.pauli, m.result) for m in r.QPU_workload],
    r.stabilizer_group, r.QPUDuration)

# Same seed, so identical code paths draw identical outcomes
function same_shots(rt_a, rt_b; seeds=1:20)
    all(seeds) do s
        seed!(s); a = to_result(PBCCompiler.run(copy(three_gadget_circuit), rt_a(), nothing))
        seed!(s); b = to_result(PBCCompiler.run(copy(three_gadget_circuit), rt_b(), nothing))
        signature(a) == signature(b)
    end
end

@testset "maximum_width <= n_input converts before the first measurement" begin
    # Every measurement of three_gadget_circuit touches a gadget qubit, so
    # look-ahead converts before measurement 1
    for m in (n_input - 1, n_input)
        state = PBCCompiler.run(copy(three_gadget_circuit), DummyHybridRuntime(m), nothing)
        @test state.runtime isa DummyHybridStabilizerRuntime
        @test state.runtime.n_measurements_at_transition == 0
        @test !any(state.runtime.activated_at_transition)
        @test same_shots(() -> DummyHybridRuntime(m), DummyStabilizerRuntime)
        @test same_shots(() -> HybridRuntime(m), StabilizerRuntime)
    end
end

@testset "maximum_width >= N never converts" begin
    for m in (N, N + 1)
        state = PBCCompiler.run(copy(three_gadget_circuit), DummyHybridRuntime(m), nothing)
        @test state.runtime isa DummyHybridRuntime
        @test same_shots(() -> DummyHybridRuntime(m), DummyHybridRuntime)
        @test same_shots(() -> DummyHybridRuntime(m), DummyRuntime)
        @test same_shots(() -> HybridRuntime(m), HybridRuntime)
        @test same_shots(() -> HybridRuntime(m), SimRuntime)
    end
    @test same_shots(DummyHybridRuntime, DummyRuntime)
    @test same_shots(HybridRuntime, SimRuntime)
end
##
end

@testitem "SimRuntime/DummyRuntime size QPU_workload from num_gadget_qubits, not the QuantumRes count" tags=[:runtime] begin
##
using PBCCompiler
using PBCCompiler: CircuitOp, SimRuntime, DummyRuntime, CompilerState, MeasurementResult, to_result,
    _gadget_block_qpu_load
using QuantumClifford: @P_str, MixedDestabilizer, Stabilizer, one

# The generic `to_result(state::CompilerState)` infers the gadget-qubit window
# from `length(quantum)` (the QuantumRes count). SimRuntime/DummyRuntime
# reclassify some gadget measurements as ClassicalBiasedRes once their
# support collapses -- so the QuantumRes count can undercount the true number
# of gadget/gadget qubits. Build a state by hand (2 gadget qubits: qubits 3 and
# 4 of a 4-qubit register) with one QuantumRes spanning both gadget qubits and
# one ClassicalBiasedRes, and check the gadget-qubit window used to
# restrict/embed the QuantumRes Pauli is sized from `activated` (2 gadget
# qubits), not from the QuantumRes count (which is only 1).
@testset "to_result keeps both gadget qubits' support on a joint QuantumRes ($RT)" for (RT, rt) in [
    (SimRuntime, SimRuntime(nothing, falses(2), falses(2), Int[])),
    (DummyRuntime, DummyRuntime(0.5, falses(2), falses(2))),
]
    num_qubits = 4
    stab = MixedDestabilizer(one(Stabilizer, num_qubits; basis=:Z))
    meas = MeasurementResult.Type[
        MeasurementResult.QuantumRes(P"__XX", false),
        MeasurementResult.ClassicalBiasedRes(P"__X_", true),
    ]
    state = CompilerState(; measurement_results=meas, stabilizer_group=stab,
        classical_register=Union{Nothing,Bool}[], circuit=CircuitOp.Type[],
        instruction_pointer=1, runtime=rt)

    result = to_result(state)
    # Before SimRuntime/DummyRuntime had their own to_result, the generic
    # method sized the gadget-qubit window from `length(quantum) == 1` instead
    # of the true `num_gadget_qubits(rt) == 2`, silently dropping the X on
    # qubit 3 and returning an empty QPU_workload.
    @test length(result.QPU_workload) == 1
    # Restricted to the 2-qubit gadget-block width (qubits 3:4), not embedded
    # back to the full 4-qubit register.
    @test result.QPU_workload[1].pauli == P"XX"
    @test result.QPUDuration == 1
end
##
end

@testitem "SimRuntime/DummyRuntime/HybridRuntime/DummyHybridRuntime end-to-end: isolated gadget touches classify as ClassicalBiasedRes, not QuantumRes" tags=[:runtime] begin
##
using PBCCompiler
using PBCCompiler: Circuit, CircuitOp, SimRuntime, DummyRuntime, HybridRuntime, DummyHybridRuntime,
    MeasurementResult, build_compilerstate, _execution_complete, execute!, to_result
using QuantumClifford: @P_str
using Random: seed!
using Moshi.Data: isa_variant

# A single pi/8 rotation measured by itself never shares its gadget qubit with
# another gadget, so `_mark_collapsed!` finds exactly one remaining
# non-identity (not-yet-activated) gadget qubit on the very first touch and
# marks it collapsed -- the measurement is classified `ClassicalBiasedRes`
# instead of `QuantumRes`. This is intended: an isolated T-gadget's statistics
# don't depend on entangling it with the live gadget register, so it never
# needs to be actual QPU work.
circuit = Circuit(CircuitOp.Type[
    CircuitOp.ExpEighPiPauli(P"Z", [1]),
    CircuitOp.Measurement(P"Z", 1, [1]),
])

@testset "isolated gadget produces ClassicalBiasedRes and empty QPU_workload ($RT)" for RT in (SimRuntime, DummyRuntime, HybridRuntime, DummyHybridRuntime)
    seed!(1)
    state = build_compilerstate(circuit, RT(), nothing)
    while !_execution_complete(state)
        state = execute!(state)
    end
    assigned = [state.measurement_results[i] for i in 1:length(state.measurement_results)
                if isassigned(state.measurement_results, i)]
    @test any(mr -> isa_variant(mr, MeasurementResult.ClassicalBiasedRes), assigned)
    @test !any(mr -> isa_variant(mr, MeasurementResult.QuantumRes), assigned)
    @test any(state.runtime.collapsed)
    @test any(state.runtime.activated)

    result = to_result(state)
    @test isempty(result.QPU_workload)
    @test result.QPUDuration == 0
end
##
end

@testitem "DummyRuntime/DummyHybridRuntime with p1_outcome_probs 0 or 1 are deterministic" tags=[:runtime] begin
##
using PBCCompiler
using PBCCompiler: Circuit, CircuitOp, DummyRuntime, DummyHybridRuntime, MeasurementResult,
    random_test_circuit
using QuantumClifford: @P_str
using Random: Xoshiro, seed!
using Moshi.Data: isa_variant

# Random rotations followed by X then Z measurements on every qubit: the X
# measurements anticommute with the |0> input stabilizers wherever the
# rotations left them alone, so the coin-flip (ClassicalRandomRes) branch is
# exercised, not only the QuantumRes/ClassicalBiasedRes one.
function fixed_outcome_circuit(seed)
    n = 3
    c = random_test_circuit(8, n; rng=Xoshiro(seed))
    # Drop the circuit's own Z readout (bits 1:n); ours replaces it
    c = filter(op -> !isa_variant(op, CircuitOp.Measurement), c)
    for q in 1:n
        push!(c, CircuitOp.Measurement(P"X", q, [q]))
    end
    for q in 1:n
        push!(c, CircuitOp.Measurement(P"Z", n + q, [q]))
    end
    return Circuit(c)
end

# Variant, Pauli and bit of every measurement, for comparing whole runs
outcomes(state) = repr.(state.measurement_results)
is_sampled(r) = isa_variant(r, MeasurementResult.ClassicalRandomRes) ||
                isa_variant(r, MeasurementResult.QuantumRes) ||
                isa_variant(r, MeasurementResult.ClassicalBiasedRes)

saw_random = false
for seed in 1:10, p in (0.0, 1.0)
    circuit = fixed_outcome_circuit(seed)
    runtimes = [() -> DummyRuntime(p),
                () -> DummyHybridRuntime(p, nothing, nothing, nothing),
                () -> DummyHybridRuntime(p, nothing, nothing, 1),
                () -> DummyHybridRuntime(p, nothing, nothing, 5)]
    for mk in runtimes
        seed!(seed)
        a = PBCCompiler.run(copy(circuit), mk(), nothing)
        seed!(seed + 1000)
        b = PBCCompiler.run(copy(circuit), mk(), nothing)
        @test outcomes(a) == outcomes(b)
        # Every sampled outcome takes the bias's value, the coin-flip branch included
        @test all(r -> r.result == (p == 1), filter(is_sampled, a.measurement_results))
        global saw_random |= any(r -> isa_variant(r, MeasurementResult.ClassicalRandomRes), a.measurement_results)
    end
end
@test saw_random
##
end

@testitem "hybrid maximum_width equal to the full width behaves like the sim runtime" tags=[:runtime] begin
##
using PBCCompiler
using PBCCompiler: DummyHybridRuntime, DummyHybridStabilizerRuntime, DummyRuntime,
    HybridRuntime, SimRuntime, parse_input, num_gadget_qubits
using QuantumClifford: nqubits
using Random: seed!

# The four-variant demo circuit: 2 input + 3 gadget qubits, full width N = 5.
# Its 5th measurement activates the last gadget qubit, and the 6th (X on that
# gadget) is a coin flip under DummyRuntime. Converting on *reaching* the
# threshold (rather than before exceeding it) switched measurement 6 into
# stabilizer mode, where it came out QuantumRes instead of ClassicalRandomRes.
qasm = """
OPENQASM 2.0;
include "qelib1.inc";
qreg q[2];
h q[0];
t q[0];
h q[0];
t q[0];
t q[1];
"""
path = tempname() * ".qasm"
write(path, qasm)
circuit = parse_input(path)
rm(path)

probe = PBCCompiler.run(copy(circuit), DummyRuntime(), nothing)
n_input = nqubits(probe.stabilizer_group) - num_gadget_qubits(probe.runtime)
N = nqubits(probe.stabilizer_group)
@test (n_input, N) == (2, 5)

outcomes(s) = repr.(s.measurement_results)

for p in (0.0, 0.5, 1.0), seed in 1:10
    seed!(seed); a = PBCCompiler.run(copy(circuit), DummyRuntime(p), nothing)
    seed!(seed); b = PBCCompiler.run(copy(circuit), DummyHybridRuntime(p, nothing, nothing, N), nothing)
    @test b.runtime isa DummyHybridRuntime
    @test outcomes(a) == outcomes(b)
end
for seed in 1:10
    seed!(seed); a = PBCCompiler.run(copy(circuit), SimRuntime(), nothing)
    seed!(seed); b = PBCCompiler.run(copy(circuit), HybridRuntime(N), nothing)
    @test b.runtime isa HybridRuntime
    @test outcomes(a) == outcomes(b)
end

# One below the full width must convert, and before the measurement that
# would have activated the last gadget qubit
seed!(1)
s = PBCCompiler.run(copy(circuit), DummyHybridRuntime(1.0, nothing, nothing, N - 1), nothing)
@test s.runtime isa DummyHybridStabilizerRuntime
@test n_input + count(s.runtime.activated_at_transition) == N - 1
##
end

@testitem "hybrid sim mode never runs wider than maximum_width" tags=[:runtime] begin
##
using PBCCompiler
using PBCCompiler: DummyHybridRuntime, HybridRuntime, HybridStabilizerRuntime,
    DummyHybridStabilizerRuntime, random_test_circuit, num_gadget_qubits
using QuantumClifford: nqubits
using Random: seed!, Xoshiro

# Random circuits can activate several gadget qubits in one joint measurement,
# which a check made only after each step lets through above the threshold
sim_width(s) = begin
    n_input = nqubits(s.stabilizer_group) - num_gadget_qubits(s.runtime)
    converted = s.runtime isa Union{HybridStabilizerRuntime,DummyHybridStabilizerRuntime}
    n_input + count(converted ? s.runtime.activated_at_transition : s.runtime.activated)
end

for cseed in 1:15
    circuit = random_test_circuit(12, 3; rng=Xoshiro(cseed))
    probe = PBCCompiler.run(copy(circuit), DummyHybridRuntime(), nothing)
    N = nqubits(probe.stabilizer_group)
    n_input = N - num_gadget_qubits(probe.runtime)
    for m in n_input:N, seed in 1:3
        seed!(seed)
        @test sim_width(PBCCompiler.run(copy(circuit), DummyHybridRuntime(m), nothing)) <= max(m, n_input)
        seed!(seed)
        @test sim_width(PBCCompiler.run(copy(circuit), HybridRuntime(m), nothing)) <= max(m, n_input)
    end
end
##
end

@testitem "stabilizer-mode runtimes classify a fresh magic-state readout as ClassicalBiasedRes" tags=[:runtime] begin
##
using PBCCompiler
using PBCCompiler: StabilizerRuntime, DummyStabilizerRuntime, DummyHybridRuntime, HybridRuntime,
    DummyRuntime, MeasurementResult, parse_input, to_result, num_gadget_qubits, random_test_circuit
using QuantumClifford: nqubits, embed, @P_str
using Random: seed!, Xoshiro
using Moshi.Data: isa_variant

isbiased(r) = isa_variant(r, MeasurementResult.ClassicalBiasedRes)
isquantum(r) = isa_variant(r, MeasurementResult.QuantumRes)

# Four-variant demo circuit (2 input + 3 gadget qubits)
path = tempname() * ".qasm"
write(path, """
OPENQASM 2.0;
include "qelib1.inc";
qreg q[2];
h q[0];
t q[0];
h q[0];
t q[0];
t q[1];
""")
circuit = parse_input(path)
rm(path)

@testset "fresh gadget with a determined remainder is biased" begin
    for mk in (StabilizerRuntime, () -> DummyStabilizerRuntime(1.0), () -> DummyHybridRuntime(1.0, nothing, nothing, 2), () -> HybridRuntime(2))
        seed!(1)
        s = PBCCompiler.run(copy(circuit), mk(), nothing)
        # Z on untouched |0> input qubit 2, times Z on fresh gadget qubit 5
        m5 = only(filter(r -> r.pauli.xz == embed(5, [2, 5], P"ZZ").xz, s.measurement_results))
        @test isbiased(m5)
        # Undetermined remainder (X on |0> input qubit 1) stays quantum
        m1 = s.measurement_results[1]
        @test isquantum(m1)
        out = to_result(s)
        @test !any(isbiased, out.QPU_workload)
        @test out.QPUDuration == count(isquantum, s.measurement_results)
    end
end

# Structural check on random circuits: every stabilizer-mode Biased measurement
# touches exactly one gadget qubit no earlier non-deterministic measurement
# touched (deterministic and coin-flip ones never activate a gadget)
@testset "biased readouts touch exactly one fresh gadget qubit" begin
    for cseed in 1:20, mk in (StabilizerRuntime, DummyStabilizerRuntime)
        c = random_test_circuit(12, 3; rng=Xoshiro(cseed))
        seed!(cseed)
        s = PBCCompiler.run(copy(c), mk(), nothing)
        n = nqubits(s.stabilizer_group)
        n_in = n - num_gadget_qubits(s.runtime)
        touched = falses(n - n_in)
        for r in s.measurement_results
            isquantum(r) || isbiased(r) || continue
            g = [k for k in 1:n-n_in if r.pauli[n_in+k] != (false, false)]
            fresh = filter(k -> !touched[k], g)
            isbiased(r) && @test length(fresh) == 1
            touched[g] .= true
        end
    end
end
##
end
