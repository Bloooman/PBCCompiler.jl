"""
Helper functions to check the first PPM in circuit, determine MeasurementResultType: ClassicalDetermRes, ClassicalRandomRes, QuantumRes
"""
##
using QuantumClifford: project!, Stabilizer, one, GeneralizedStabilizer, apply!, pcT, projectrand!, nqubits, comm, stabilizerview, phases, UnitaryPauliChannel, invsparsity, MixedDestabilizer, rank, logicalxview, logicalzview
using Moshi.Data: variant_name, isa_variant
using Accessors: @reset
##

"""
    validate_input(circuit::Circuit, input::Stabilizer)

Check that a user-supplied input state can be used with `circuit`: it must fit
within the circuit's qubit register, and it must be fully stabilized — one
independent generator per qubit.

Throws an `ArgumentError` describing the violation; returns `nothing` otherwise.
"""
function validate_input(circuit::Circuit, input::Stabilizer)
    num_qubits = nqubits(input)
    if get_circuit_width(circuit) < num_qubits
        throw(ArgumentError("Input state has more qubits than circuit input"))
    end
    # Gadget measurements factor into an input part and a gadget part, and
    # `input_part_eigenvalue` requires the input part to have a definite eigenvalue
    # under the stabilizer group — which holds only at full rank. Reject a
    # mixed/underdetermined state here, where the message can name the cause,
    # rather than deep inside a gadget measurement. `rank` (not the row count)
    # also catches generators that are present but linearly dependent.
    state_rank = rank(MixedDestabilizer(input))
    if state_rank != num_qubits
        throw(ArgumentError(
            "Input state must be fully stabilized: it has rank $state_rank over " *
            "$num_qubits qubits ($(length(input)) generators given). Mixed or " *
            "underdetermined input states are not supported by the compilation pipeline."))
    end
    return nothing
end

function create_hadamard_basis_state(num_qubit::Int)
    n = num_qubit

    generators = one(Stabilizer, n; basis=:X)

    return Stabilizer(generators)
end

function create_magic_state(num_gadget::Int)
    # The T gates are NOT applied here: they are deferred to
    # `quantum_measurement`, which activates each gadget qubit right before the
    # first measurement touching it. This keeps the chi-expansion of the
    # GeneralizedStabilizer at 4^(live qubits) instead of 4^(total), which is
    # exact because T_i commutes with every op not touching qubit i.
    return GeneralizedStabilizer(create_hadamard_basis_state(num_gadget))
end

const EmbeddedPcT = typeof(UnitaryPauliChannel(map(p -> embed(1, 1, p), pcT.paulis), pcT.weights))

# One entry per (register width, gadget qubit). The channel depends only on those
# two numbers, so rebuilding it on every T activation -- and on every shot of a
# sampling run -- was pure repeat work. Guarded by a lock: the cache outlives any
# single `run`, and nothing else stops two threads from sampling concurrently.
const EMBEDDED_PCT_CACHE = Dict{Tuple{Int,Int}, EmbeddedPcT}()
const EMBEDDED_PCT_LOCK = ReentrantLock()

"""Embed the single-qubit `pcT` channel on qubit `i` of an `n`-qubit register."""
function embedded_pcT(n::Int, i::Int)
    @lock EMBEDDED_PCT_LOCK get!(EMBEDDED_PCT_CACHE, (n, i)) do
        UnitaryPauliChannel(map(p -> embed(n, i, p), pcT.paulis), pcT.weights)
    end
end

"""
    check_PPM(s::Stabilizer,op::CircuitOp.Type, num_qubits::Int) -> Tuple{MixedStabilizer, Int64, Any}

Function that performs commutation and dependency checks on Pauli Product Measurement according to stabilizer list

It returns
- a stabilizer that might not be in canonical form
- the index of the row where the non-commuting operator was (that row is now equal to pauli; its phase is not updated and for a faithful measurement simulation it needs to be randomized by the user)
- and the result of the projection if there was no non-commuting operator (nothing otherwise)

In the case that PPM is commuting and independent, second field will return index = length(Stabilizer)+1, third field nothing
"""
function check_PPM(s::Stabilizer,op::CircuitOp.Type, num_qubits::Int)
    if !isa_variant(op,CircuitOp.Measurement)
        return nothing
    else
        Paulilen = num_qubits
        Pauli = embed(Paulilen, op.qubits, op.pauli)
        return project!(copy(s),Pauli)
    end
end

"""
Resolve the anticommuting-stabilizer-row branch of a measurement, common to
every runtime that can hit it: splice compensating rotations into the circuit
(instead of projecting) so the state update happens through the circuit, and
return the `ClassicalRandomRes` outcome. `result` is the coin flip already
decided by the caller (random for a faithful runtime, biased by
`p1_outcome_probs` for `TraversalRuntime`, `DummyRuntime` and `DummyHybridRuntime`).
"""
function _resolve_anticommuting_measurement!(state::CompilerState, op::CircuitOp.Type, sv, anticom::Int, num_qubits::Int, pauli, result::Bool)
    q_1=[1:num_qubits;]
    # copy: the row is a view into the tableau, which later projections
    # mutate in place
    Q_1=ExpQuatPiPauli(copy(sv[anticom]),q_1)
    p_2=(-1)^result*op.pauli
    Q_2=ExpQuatPiPauli(p_2,op.qubits)
    pushfirst!(state.circuit,Q_1,Q_2,Q_1)
    # The inserted rotations are Clifford, so commuting them out is all
    # the preprocessing pipeline would do here
    absorb_cliffords!(state.circuit)
    return (ClassicalRandomRes(pauli, result), state)
end

"""
Record the measured sign onto the stabilizer row `project!` grew in place at
`projection[2]`. The post-measurement state is stabilized by the SIGNED
observable: outcome -1 (`result=true`) stabilizes -P, not +P. Recording +P
unconditionally flips later dependent outcomes on half the shots.
"""
function _record_projection!(md, projection, result::Bool)
    phs = phases(stabilizerview(md))
    phs[projection[2]] = (phs[projection[2]] + (result ? 0x2 : 0x0)) & 0x3
    return nothing
end

"""
    get_measurement_result(state::CompilerState, op::CircuitOp.Type) -> Union{Tuple{MeasurementResult.Type, CompilerState}, Nothing}

Perform Joint Measurement on a CircuitOp.Measurement

Returns `nothing` if `op` is not a `Measurement`; otherwise returns
- a MeasurementResult with corresponding MeasurementResultType (true denotes 0, false denotes 1)
- the updated `CompilerState` (its tableau reflects the post-measurement state;
  for a coin-flip outcome the update happens through compensating rotations
  spliced into the circuit instead)
"""
function get_measurement_result(state::CompilerState, op::CircuitOp.Type)
    isa_variant(op, CircuitOp.Measurement) || return nothing
    rt = state.runtime
    md = state.stabilizer_group
    num_qubits = nqubits(md)
    sv = stabilizerview(md)
    # Full-width Pauli: all result types share absolute qubit positions
    pauli = embed(num_qubits, op.qubits, op.pauli)
    # An anticommuting stabilizer row means a coin-flip outcome. Detect it by a
    # row scan so the tableau stays untouched: this branch updates the state by
    # splicing compensating rotations into the circuit, not by projecting.
    anticom = findfirst(i -> comm(pauli, sv, i) != 0x0, 1:length(sv))
    if anticom !== nothing
        return _resolve_anticommuting_measurement!(state, op, sv, anticom, num_qubits, pauli, rand(Bool))
    end
    projection = project!(md, pauli)
    if projection[3] === nothing
        # Commuting and independent of the group: project! grew the rank in
        # place, adding `pauli` as the row at index projection[2]
        (rt, result) = quantum_measurement(rt, op, num_qubits)
        # The joint observable factors as (input part) ⊗ (gadget part).
        # quantum_measurement projects only the gadget part, so the
        # input part's eigenvalue under the current stabilizer group
        # (-1 for e.g. a -Z input row) must multiply the outcome.
        result ⊻= input_part_eigenvalue(state, op, num_qubits)
        _record_projection!(md, projection, result)
        @reset state.runtime = rt
        return (QuantumRes(pauli, result), state)
    else
        result = Bool(projection[3]>>1)
        return (ClassicalDetermRes(pauli, result), state)
    end
end

"""
Whether the full-register measurement `pauli` is, in a stabilizer-mode run,
just a readout of one fresh magic state: it acts on exactly one gadget qubit
that no earlier measurement has activated, and the rest of it (input qubits
plus already-activated gadget qubits) has a definite eigenvalue under the
current stabilizer group. Its outcome is then a known sign times an
independent biased coin -- the stabilizer-mode counterpart of `SimRuntime`'s
`collapsed` detection -- and it is recorded as `ClassicalBiasedRes`.

A gadget qubit read out this way is left with a determined factor in the
tableau, so a later measurement touching it plus one fresh gadget qubit is
classified the same way, as `SimRuntime` ignores `collapsed` qubits.
"""
function _is_fresh_gadget_readout(state::CompilerState{<:AbstractStabilizerRuntime}, pauli)
    activated = state.runtime.activated
    activated === nothing && return false
    num_qubits = nqubits(pauli)
    num_input = num_qubits - length(activated)
    fresh = 0
    for k in eachindex(activated)
        (x, z) = pauli[num_input + k]
        if (x || z) && !activated[k]
            fresh == 0 || return false
            fresh = k
        end
    end
    fresh == 0 && return false
    rest = copy(pauli)
    rest[num_input + fresh] = (false, false)
    iszero(rest.xz) && return true
    # Only whether the eigenvalue exists matters, not its sign. In a
    # MixedDestabilizer, `rest` lies in the stabilizer group (up to sign)
    # exactly when it commutes with every stabilizer and every logical
    # operator -- checked in place, without copying the tableau to project.
    md = state.stabilizer_group
    commutes_all(t) = all(i -> comm(rest, t, i) == 0x0, 1:length(t))
    return commutes_all(stabilizerview(md)) &&
           commutes_all(logicalxview(md)) && commutes_all(logicalzview(md))
end

function get_measurement_result(state::CompilerState{<:AbstractStabilizerRuntime}, op::CircuitOp.Type)
    isa_variant(op, CircuitOp.Measurement) || return nothing
    rt = state.runtime
    md = state.stabilizer_group
    num_qubits = nqubits(md)
    pauli = embed(num_qubits, op.qubits, op.pauli)
    # Decided before `project!` grows the tableau and before
    # `quantum_measurement` marks the gadget activated
    biased = _is_fresh_gadget_readout(state, pauli)
    projection = project!(md, pauli)
    if projection[3] === nothing
        (rt, result) = quantum_measurement(rt, op, num_qubits)
        _record_projection!(md, projection, result)
        @reset state.runtime = rt
        return (biased ? ClassicalBiasedRes(pauli, result) : QuantumRes(pauli, result), state)
    else
        # Determined outcome: `project!` reports anticom index 0 here
        result = Bool(projection[3]>>1)
        return (ClassicalDetermRes(pauli, result), state)
    end
end

function get_measurement_result(state::CompilerState{<:Union{SimRuntime,HybridRuntime}}, op::CircuitOp.Type)
    isa_variant(op, CircuitOp.Measurement) || return nothing
    rt = state.runtime
    md = state.stabilizer_group
    num_qubits = nqubits(md)
    sv = stabilizerview(md)
    collapsed = copy(rt.collapsed)
    # Full-width Pauli: all result types share absolute qubit positions
    pauli = embed(num_qubits, op.qubits, op.pauli)
    # An anticommuting stabilizer row means a coin-flip outcome. Detect it by a
    # row scan so the tableau stays untouched: this branch updates the state by
    # splicing compensating rotations into the circuit, not by projecting.
    anticom = findfirst(i -> comm(pauli, sv, i) != 0x0, 1:length(sv))
    if anticom !== nothing
        return _resolve_anticommuting_measurement!(state, op, sv, anticom, num_qubits, pauli, rand(Bool))
    end
    projection = project!(md, pauli)
    if projection[3] === nothing
        # Commuting and independent of the group: project! grew the rank in
        # place, adding `pauli` as the row at index projection[2]
        (rt, result) = quantum_measurement(rt, op, num_qubits)
        # The joint observable factors as (input part) ⊗ (gadget part).
        # quantum_measurement projects only the gadget part, so the
        # input part's eigenvalue under the current stabilizer group
        # (-1 for e.g. a -Z input row) must multiply the outcome.
        result ⊻= input_part_eigenvalue(state, op, num_qubits)
        _record_projection!(md, projection, result)
        if collapsed == rt.collapsed
            @reset state.runtime = rt
            return (QuantumRes(pauli, result), state)
        else
            @reset state.runtime = rt
            return (ClassicalBiasedRes(pauli, result), state)
        end
    else
        result = Bool(projection[3]>>1)
        return (ClassicalDetermRes(pauli, result), state)
    end
end

function get_measurement_result(state::CompilerState{<:Union{DummyRuntime,DummyHybridRuntime}}, op::CircuitOp.Type)
    isa_variant(op, CircuitOp.Measurement) || return nothing
    rt = state.runtime
    md = state.stabilizer_group
    num_qubits = nqubits(md)
    sv = stabilizerview(md)
    # `collapsed` (like `activated`) can be `nothing` on a gadget-free circuit
    collapsed = rt.collapsed === nothing ? nothing : copy(rt.collapsed)
    # Full-width Pauli: all result types share absolute qubit positions
    pauli = embed(num_qubits, op.qubits, op.pauli)
    # An anticommuting stabilizer row means a coin-flip outcome. Detect it by a
    # row scan so the tableau stays untouched: this branch updates the state by
    # splicing compensating rotations into the circuit, not by projecting.
    anticom = findfirst(i -> comm(pauli, sv, i) != 0x0, 1:length(sv))
    if anticom !== nothing
        # Biased like every other outcome of this runtime, so that a bias of 0
        # or 1 makes the whole run deterministic (as for TraversalRuntime)
        return _resolve_anticommuting_measurement!(state, op, sv, anticom, num_qubits, pauli, rand() < rt.p1_outcome_probs)
    end
    projection = project!(md, pauli)
    if projection[3] === nothing
        # Commuting and independent of the group: project! grew the rank in
        # place, adding `pauli` as the row at index projection[2]
        (rt, result) = quantum_measurement(rt, op, num_qubits)
        result ⊻= input_part_eigenvalue(state, op, num_qubits)
        _record_projection!(md, projection, result)
        if collapsed == rt.collapsed
            @reset state.runtime = rt
            return (QuantumRes(pauli, result), state)
        else
            @reset state.runtime = rt
            return (ClassicalBiasedRes(pauli, result), state)
        end
    else
        result = Bool(projection[3]>>1)
        return (ClassicalDetermRes(pauli, result), state)
    end
end

function get_measurement_result(state::CompilerState{TraversalRuntime}, op::CircuitOp.Type)
    isa_variant(op, CircuitOp.Measurement) || return nothing
    result = rand() < state.runtime.p1_outcome_probs
    md = state.stabilizer_group
    num_qubits = nqubits(md)
    sv = stabilizerview(md)
    pauli = embed(num_qubits, op.qubits, op.pauli)
    # See the SimRuntime method for the branch structure
    anticom = findfirst(i -> comm(pauli, sv, i) != 0x0, 1:length(sv))
    anticom !== nothing && return _resolve_anticommuting_measurement!(state, op, sv, anticom, num_qubits, pauli, result)
    projection = project!(md, pauli)
    if projection[3] === nothing
        # The recorded stabilizer row must carry the measured sign
        _record_projection!(md, projection, result)
        return (QuantumRes(pauli, result), state)
    else
        result = Bool(projection[3]>>1)
        return (ClassicalDetermRes(pauli, result), state)
    end
end
##
function _mark_collapsed!(activated::BitVector, collapsed::BitVector, real_p, offset::Int, candidates)
    p = copy(real_p)
    for k in candidates
        m = collapsed[k]
        if m == true
            p[k+offset] = (false, false)
        end
    end
    idx = findall(i -> p[i] != (false, false), 1:length(p))
    if length(idx) == 1
        j = idx[1]-offset
        if !activated[j]
            collapsed[j] = true
        end
    end
end

"""
Mark each index in `candidates` as activated in `activated` (mutating it) if
`real_p[k+offset]` is non-identity there and it hasn't been touched yet.
Return the newly-activated indices, in `activated`'s own numbering, so
callers that hold a real register can `apply!` a T gate per index and
callers that don't (the dummy runtimes) can ignore the return.
"""
function _mark_activated!(activated::BitVector, real_p, offset::Int, candidates)
    newly = Int[]
    for k in candidates
        (x, z) = real_p[k+offset]
        if (x || z) && !activated[k]
            activated[k] = true
            push!(newly, k)
        end
    end
    return newly
end

"""
Apply the deferred T gate to every gadget qubit newly activated by this
measurement (see `_mark_activated!` and `create_magic_state`). `pct_width`/
`pct_offset` locate the qubit within the register `embedded_pcT` is cached
against, which differs between `SimRuntime` (gadget-only register) and
`StabilizerRuntime` (full register).
"""
function _activate_and_apply_T!(quantum_state, activated::BitVector, real_p, offset::Int, candidates, pct_width::Int, pct_offset::Int)
    for k in _mark_activated!(activated, real_p, offset, candidates)
        apply!(quantum_state, embedded_pcT(pct_width, pct_offset + k))
    end
    return nothing
end

"""
    quantum_measurement(state::AbstractRuntime, op::CircuitOp.Type, num_qubits::Int) -> Tuple{AbstractRuntime, Bool}
Perform quantum measurement simulation on given state using QuantumClifford.jl
backend. Generic fallback for any `AbstractRuntime` without a more specific
method. Every concrete runtime currently defined has its own method
(`SimRuntime`/`HybridRuntime` below use [`_mark_collapsed!`](@ref);
`AbstractStabilizerRuntime` subtypes have theirs just above), so this is
unreachable today -- it only guards a future runtime type added without its
own `quantum_measurement`.
"""
function quantum_measurement(rt::S, op::CircuitOp.Type, num_qubits::Int) where S<:AbstractRuntime
    quantum_state = rt.quantum_memory
    if quantum_state === nothing
        throw(ArgumentError("Magic State not initiated"))
    end
    num_input_qubits = num_qubits - num_gadget_qubits(rt)
    # op.pauli is indexed by position within op.qubits; embed it to the full
    # register before slicing by absolute qubit indices (out-of-bounds
    # PauliOperator indexing silently yields identity instead of throwing)
    real_p=embed(num_qubits, op.qubits, op.pauli)
    for i in 1:num_input_qubits
        real_p[i] = (false, false)
    end
    num_gadget = num_gadget_qubits(rt)
    # The activation bit stays set after the qubit collapses back to a
    # stabilizer state — reapplying T there would be wrong
    candidates = (k - num_input_qubits for k in op.qubits if k > num_input_qubits)
    _activate_and_apply_T!(quantum_state, rt.activated, real_p, num_input_qubits, candidates, num_qubits, num_input_qubits)
    bit_result = projectrand!(quantum_state, real_p)[2]
    result=Bool(bit_result>>1)
    append!(rt.invsparsity_history,invsparsity(quantum_state))
    rt = @reset rt.quantum_memory = quantum_state
    return (rt, result)
end

function quantum_measurement(rt::S, op::CircuitOp.Type, num_qubits::Int) where S<:AbstractStabilizerRuntime
    # Guard first: reading `rt.activated` before this made the error unreachable
    quantum_state = rt.quantum_memory
    if quantum_state === nothing
        throw(ArgumentError("Magic State not initiated"))
    end
    # A gadget-free circuit leaves no gadget block, so the whole register is
    # input qubits and the activation loop below is a no-op
    num_input_qubits = num_qubits - num_gadget_qubits(rt)
    real_p=embed(num_qubits, op.qubits, op.pauli)
    # Gadget qubits are selected by value from `op.qubits` (the operation's
    # support), so this is correct regardless of where in the register they land
    candidates = (k - num_input_qubits for k in op.qubits if k > num_input_qubits)
    _activate_and_apply_T!(quantum_state, rt.activated, real_p, num_input_qubits, candidates, num_qubits, num_input_qubits)
    bit_result = projectrand!(quantum_state, real_p)[2]
    result=Bool(bit_result>>1)
    append!(rt.invsparsity_history,invsparsity(quantum_state))
    rt = @reset rt.quantum_memory = quantum_state
    return (rt, result)
end

"""
    quantum_measurement(state::Union{SimRuntime,HybridRuntime}, op::CircuitOp.Type, num_qubits::Int) -> Tuple{AbstractRuntime, Bool}

Perform quantum measurement simulation on given state using QuantumClifford.jl
backend. Unlike the generic `AbstractRuntime` method, this also calls
[`_mark_collapsed!`](@ref) before applying any deferred T gate, so an isolated
gadget qubit's first touch is recorded in `rt.collapsed` and its outcome can be
classified `ClassicalBiasedRes` by the caller instead of `QuantumRes`.
`HybridRuntime` shares this method with `SimRuntime` (pre-transition, it
behaves identically).
"""
function quantum_measurement(rt::Union{SimRuntime,HybridRuntime}, op::CircuitOp.Type, num_qubits::Int)
    quantum_state = rt.quantum_memory
    if quantum_state === nothing
        throw(ArgumentError("Magic State not initiated"))
    end
    num_input_qubits = num_qubits - num_gadget_qubits(rt)
    # op.pauli is indexed by position within op.qubits; embed it to the full
    # register before slicing by absolute qubit indices (out-of-bounds
    # PauliOperator indexing silently yields identity instead of throwing)
    real_p=embed(num_qubits, op.qubits, op.pauli)
    for i in 1:num_input_qubits
        real_p[i] = (false, false)
    end
    num_gadget = num_gadget_qubits(rt)
    # The activation bit stays set after the qubit collapses back to a
    # stabilizer state — reapplying T there would be wrong
    candidates = (k - num_input_qubits for k in op.qubits if k > num_input_qubits)
    _mark_collapsed!(rt.activated, rt.collapsed, real_p, num_input_qubits, candidates)
    _activate_and_apply_T!(quantum_state, rt.activated, real_p, num_input_qubits, candidates, num_qubits, num_input_qubits)
    bit_result = projectrand!(quantum_state, real_p)[2]
    result=Bool(bit_result>>1)
    append!(rt.invsparsity_history,invsparsity(quantum_state))
    rt = @reset rt.quantum_memory = quantum_state
    return (rt, result)
end

"""
    input_part_eigenvalue(state::CompilerState, op::CircuitOp.Type, num_qubits::Int) -> Bool

Return the eigenvalue bit (`true` denotes -1) of the input-register part of the
joint gadget observable `op` under the current stabilizer group.

A gadget measurement whose input part anticommutes with the group takes the
random branch before reaching the quantum branch, and the group is full rank
over the input register, so here the input part always has a definite sign —
`-1` exactly when the input state carries it (e.g. a `-Z` input row). The
observable's own phase is excluded: it is already carried by the gadget-part
slice inside `quantum_measurement`. Runtimes without a gadget-state memory
(e.g. `DummyRuntime`) return `false`.
"""
function input_part_eigenvalue(state::CompilerState, op::CircuitOp.Type, num_qubits::Int)
    memory = state.runtime.quantum_memory
    memory === nothing && return false
    num_input = num_qubits - num_gadget_qubits(state.runtime)
    input_p = embed(num_qubits, op.qubits, op.pauli)[1:num_input]
    input_p.phase[] = 0x00
    any(i -> let (x, z) = input_p[i]; x || z end, 1:num_input) || return false
    input_full = embed(num_qubits, collect(1:num_input), input_p)
    projection = project!(copy(state.stabilizer_group), input_full)
    projection[3] === nothing &&
        error("Input part $input_full of gadget measurement $op has no definite eigenvalue under the stabilizer group")
    return Bool(projection[3] >> 1)
end

input_part_eigenvalue(state::CompilerState{DummyRuntime}, op::CircuitOp.Type, num_qubits::Int) = false
input_part_eigenvalue(state::CompilerState{DummyHybridRuntime}, op::CircuitOp.Type, num_qubits::Int) = false

"""
    quantum_measurement(state::Union{DummyRuntime,DummyHybridRuntime}, op::CircuitOp.Type, num_qubits::Int) -> Tuple{AbstractRuntime, Bool}
Perform quantum measurement simulation using classical sampling according to
weight determined by `p1_outcome_probs`. Also calls [`_mark_collapsed!`](@ref)
on the gadget-block-restricted Pauli, mirroring `SimRuntime`'s collapse
detection so the caller can classify an isolated gadget qubit's first touch as
`ClassicalBiasedRes` instead of `QuantumRes`, even though no real quantum
state is simulated here. `DummyHybridRuntime` shares this method with
`DummyRuntime` (pre-transition, it behaves identically).
"""
function quantum_measurement(rt::Union{DummyRuntime,DummyHybridRuntime}, op::CircuitOp.Type, num_qubits::Int)
    if rt.activated !== nothing
        num_gadget = length(rt.activated)
        gadgetqubits = num_qubits-num_gadget+1:num_qubits
        real_p = embed(num_qubits, op.qubits, op.pauli)[gadgetqubits]
        _mark_collapsed!(rt.activated, rt.collapsed, real_p, 0, 1:num_gadget)
        _mark_activated!(rt.activated, real_p, 0, 1:num_gadget)
    end
    result = rand() < rt.p1_outcome_probs
    return (rt, result)
end

"""
    quantum_measurement(state::DummyStabilizerRuntime, op::CircuitOp.Type, num_qubits::Int) -> Tuple{DummyStabilizerRuntime, Bool}
Perform quantum measurement simulation using classical sampling according to weight determined by `p1_outcome_probs`, tracking which gadget qubits were touched.
"""
function quantum_measurement(rt::DummyStabilizerRuntime, op::CircuitOp.Type, num_qubits::Int)
    if rt.activated !== nothing
        num_input_qubits = num_qubits - length(rt.activated)
        real_p = embed(num_qubits, op.qubits, op.pauli)
        candidates = (k - num_input_qubits for k in op.qubits if k > num_input_qubits)
        _mark_activated!(rt.activated, real_p, num_input_qubits, candidates)
    end
    result = rand() < rt.p1_outcome_probs
    return (rt, result)
end

"""
    quantum_measurement(state::DummyHybridStabilizerRuntime, op::CircuitOp.Type, num_qubits::Int) -> Tuple{DummyHybridStabilizerRuntime, Bool}
Perform quantum measurement simulation using classical sampling according to weight determined by `p1_outcome_probs`, tracking which gadget qubits were touched.
"""
function quantum_measurement(rt::DummyHybridStabilizerRuntime, op::CircuitOp.Type, num_qubits::Int)
    if rt.activated !== nothing
        num_input_qubits = num_qubits - length(rt.activated)
        real_p = embed(num_qubits, op.qubits, op.pauli)
        candidates = (k - num_input_qubits for k in op.qubits if k > num_input_qubits)
        _mark_activated!(rt.activated, real_p, num_input_qubits, candidates)
    end
    result = rand() < rt.p1_outcome_probs
    return (rt, result)
end

"""Resolve conditional circuit operations defined by CircuitOp.BitConditional within circuit defined in state.circuit"""
function resolve_conditionals(state::CompilerState)
    circuit=state.circuit
    creg=state.classical_register
    # Keep resolving until a full scan finds no determined BitConditional.
    # Indices go stale after each splice!/deleteat! (and preprocess_circuit can
    # reorder the circuit), so re-scan from scratch after every resolution.
    while true
        # Find the first BitConditional whose control bit is known. The previous
        # form built the full index vector of every BitConditional and then broke
        # out at the first resolvable one, so all but one entry was discarded
        i = findfirst(op -> isa_variant(op, BitConditional) && creg[op.bit] !== nothing, circuit)
        i === nothing && return
        operation = circuit[i]
        control_bit = creg[operation.bit]
        inner = operation.op
        @debug "Resolving BitConditional at $i" control_bit _group=:api
        if control_bit
            circuit[i] = inner
        else
            deleteat!(circuit, i)
        end
        # A resolved Clifford rotation (the only kind gadgetize emits)
        # just needs commuting past the remaining measurements; other
        # inner ops fall back to the full pipeline
        if !control_bit || isa_variant(inner, ExpHalfPiPauli) || isa_variant(inner, ExpQuatPiPauli)
            absorb_cliffords!(circuit)
        else
            preprocess_circuit(circuit)
        end
    end
end
