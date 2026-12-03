using QuantumClifford: PauliOperator, @P_str, Stabilizer, GeneralizedStabilizer, MixedDestabilizer, stabilizerview
using Moshi.Data: @data, variant_name
using Moshi.Derive: @derive
##
"""Type of a QuantumClifford Pauli operator as produced by the `P"..."` string macro."""
const P = typeof(P"XYZ")

"""
Algebraic data type of the circuit operations understood by the compiler.

Variants: `Measurement`, `Pauli`, `ExpHalfPiPauli`, `ExpQuatPiPauli`, `ExpEighPiPauli`,
`PrepMagic`, `PauliConditional`, and `BitConditional`. Use
`Moshi.Data.isa_variant(op, CircuitOp.Pauli)` (not `op isa CircuitOp.Pauli`) to check
which variant an operation is.
"""
@data CircuitOp begin
    """Measurement of pauli string P (ie., + XY) on qubits in vector at field "qubits" (ie.,[1,3]), measurement result is stored in classical bit denoted in "bit" """
    struct Measurement
        pauli::P
        bit::Int
        qubits::Vector{Int}
    end
    """Apply the Pauli gate given by string `pauli` to the qubits in `qubits`."""
    struct Pauli
        pauli::P
        qubits::Vector{Int}
    end
    """Perform Pauli Product Rotation(PPR) in the form of Pφ = exp(−iP φ), where P is pauli string, φ is an angle Perform pi/2 PPR on qubits denoted in Vector qubits"""
    struct ExpHalfPiPauli
        pauli::P
        qubits::Vector{Int}
    end
    """Perform pi/4 PPR on qubits denoted in Vector qubits"""
    struct ExpQuatPiPauli
        pauli::P
        qubits::Vector{Int}
    end
    """Perform pi/8 PPR on qubits denoted in Vector qubits"""
    struct ExpEighPiPauli
        pauli::P
        qubits::Vector{Int}
    end
    """Prepare a magic (|T⟩) ancilla state on `qubit`, entangling with the register in `qubits`."""
    struct PrepMagic
        qubit::Int
        qubits::Vector{Int}
    end
    """Perform a (pi/2) Pauli rotation (defined by target_pauli) on the target qubits, conditional on the control qubits falling into the -1 eigenspace of control_pauli"""
    struct PauliConditional
        control_pauli::P
        control_qubits::Vector{Int}
        target_pauli::P
        target_qubits::Vector{Int}
    end
    """Apply the wrapped operation `op` only if classical register bit `bit` reads 1."""
    struct BitConditional
        op::CircuitOp
        bit::Int
    end
end

@derive CircuitOp[Hash, Eq, Show]

"""Sequence of abstract circuit operations."""
const Circuit = Vector{CircuitOp.Type}
using .CircuitOp: Measurement, Pauli, ExpHalfPiPauli, ExpQuatPiPauli, ExpEighPiPauli, PrepMagic, PauliConditional, BitConditional
##

"""ADT representing different types of measurement result"""
@data MeasurementResult begin
    """Denoting measurement results that classically determined by a coin flip"""
    struct ClassicalDetermRes
        """Corresponding Pauli String of Measurement"""
        pauli::PauliOperator
        """Single bit measurement result in boolean"""
        result::Bool
    end
    """Denoting measurement results that are classically determined by stored eigenvalues of stabilizers"""
    struct ClassicalRandomRes
        """Corresponding Pauli String of Measurement"""
        pauli::PauliOperator
        """Single bit measurement result in boolean"""
        result::Bool
    end
    struct ClassicalBiasedRes
        """Corresponding Pauli String of Measurement"""
        pauli::PauliOperator
        """Single bit measurement result in boolean"""
        result::Bool
    end
    """Denoting measurement results that require performing actual quantum measurement"""
    struct QuantumRes
        """Corresponding Pauli String of Measurement"""
        pauli::PauliOperator
        """Single bit measurement result in boolean"""
        result::Bool
    end
end

using .MeasurementResult: ClassicalDetermRes, ClassicalRandomRes, QuantumRes, ClassicalBiasedRes

@derive MeasurementResult[Hash, Eq, Show]
##
"""Supertype of the measurement backends a circuit can be compiled/computed against."""
abstract type AbstractRuntime end

"""
Runtime that simulates magic-state measurements with QuantumClifford's
`GeneralizedStabilizer`.

A gadget measurement that touches only one gadget qubit and finds it not yet
`activated` needs no real quantum work: an isolated gadget qubit's statistics
never entangled with the live register, so its outcome is a classical bias,
not a quantum one. This runtime detects that case structurally (see
`_mark_collapsed!`) and records it as `ClassicalBiasedRes` instead of
`QuantumRes`, so `QPU_workload`/`to_result` reflect only measurements that
actually needed the gadget register.
"""
struct SimRuntime{Q} <: AbstractRuntime
    # Q is the concrete GeneralizedStabilizer instantiation (or Nothing before a
    # gadget register exists). Declaring the field as the unparameterized
    # `GeneralizedStabilizer` instead would make it non-concrete, which is
    # enough on its own to infer `run` and `do_quantum_step` as `Any`.
    """GeneralizedStabilizer object holding current quantum state within quantum computer"""
    quantum_memory::Q
    """
    Gadget qubits whose deferred T gate has already been applied. The gadget
    register starts as the stabilizer state |+>^n and each T gate is applied
    lazily, right before the first measurement touching its qubit, keeping the
    chi-expansion of `quantum_memory` at 4^(live qubits) instead of 4^(total)
    """
    activated::Union{BitVector, Nothing}
    """Gadget qubits whose measurement has been reclassified as a classical
    bias rather than a genuine quantum outcome -- see the struct docstring."""
    collapsed::Union{BitVector, Nothing}
    """Number of non-zero elements in the density matrix at each simulation"""
    invsparsity_history::Vector{Int}
end

SimRuntime() = SimRuntime(nothing, nothing, nothing, Int[])

"""Supertype of runtimes that classify every non-deterministic outcome by
projecting the full register (no anticommuting coin-flip branch)."""
abstract type AbstractStabilizerRuntime <: AbstractRuntime end

"""
Runtime that simulates the full register — input qubits and gadget qubits together —
with QuantumClifford's `GeneralizedStabilizer`.

Unlike [`SimRuntime`](@ref) — whose `quantum_memory` is the same full-width
register, but whose input-qubit part sits inert and unmeasured (the sign of the
input part is instead read off `state.stabilizer_group`) — this runtime
performs an actual quantum measurement for every non-deterministic outcome,
and resolves an anticommuting stabilizer row by projecting rather than by
splicing compensating rotations into the circuit. It therefore never produces
a `ClassicalRandomRes` — every non-deterministic outcome is recorded as a
`QuantumRes`, with one exception: a measurement that reads out a single fresh
magic state is recorded as `ClassicalBiasedRes`. That is a measurement acting
on exactly one gadget qubit that no earlier measurement touched, whose
remaining factors (input qubits and already-touched gadget qubits) have a
definite eigenvalue. Its outcome is an independent biased coin that needs no
QPU, so, as under `SimRuntime`, it is excluded from `QPU_workload`. The same
rule applies to every stabilizer-mode runtime (`DummyStabilizerRuntime` and
both hybrid runtimes after conversion).

That is the intended design, not a defect. The consequence is that
`QuantumRes` here means "not determined by the stabilizer group", which is a
broader class than `SimRuntime`'s "needs the gadget register": a measurement that
is random purely because of the input qubits is a `QuantumRes` under this runtime
and a `ClassicalRandomRes` under `SimRuntime`. Expect a substantially larger
`QPU_workload` as a result (roughly 5x on random small circuits). Measurement
*outcomes* are unaffected and agree with `SimRuntime`; only the classification
and the metrics derived from it differ, so do not compare QPU-workload figures
across the two runtimes.
"""
struct StabilizerRuntime{Q} <: AbstractStabilizerRuntime
    # See `SimRuntime` on why the memory type is a parameter
    """GeneralizedStabilizer object holding current quantum state within quantum computer"""
    quantum_memory::Q
    """
    Gadget qubits whose deferred T gate has already been applied. The gadget
    register starts as the stabilizer state |+>^n and each T gate is applied
    lazily, right before the first measurement touching its qubit, keeping the
    chi-expansion of `quantum_memory` at 4^(live qubits) instead of 4^(total)
    """
    activated::Union{BitVector, Nothing}
    """Number of non-zero elements in the density matrix at each simulation"""
    invsparsity_history::Vector{Int}
end

StabilizerRuntime() = StabilizerRuntime(nothing, nothing, Int[])

"""Runtime that replaces quantum measurements with classical coin flips of a
fixed bias, while still tracking which gadget qubits a measurement touched
(mirrors `SimRuntime.activated`) and which have collapsed to a classical bias
(mirrors `SimRuntime.collapsed`) for parity/diagnostics. The bias applies to
every non-deterministic outcome, including the coin flips `SimRuntime` makes
for a measurement that anticommutes with the stabilizer group, so
`p1_outcome_probs` of `0` or `1` makes a run fully deterministic."""
struct DummyRuntime <: AbstractRuntime
    """Probability of sampling the +1 measurement outcome (the -1 outcome has probability `1 - p1_outcome_probs`)"""
    p1_outcome_probs::Float64
    """Gadget qubits touched by a measurement so far, mirroring
    `SimRuntime.activated`; `nothing` before `build_rt_data` runs (or when the
    circuit has no gadgets)."""
    activated::Union{BitVector, Nothing}
    """Gadget qubits reclassified as a classical bias, mirroring
    `SimRuntime.collapsed`."""
    collapsed::Union{BitVector, Nothing}
end

DummyRuntime() = DummyRuntime(0.5, nothing, nothing)
DummyRuntime(p::Float64) = DummyRuntime(p, nothing, nothing)

"""Cheap stand-in for `StabilizerRuntime`: same control flow (no anticommuting
coin-flip branch), same `activated` bookkeeping of which gadget qubits a
measurement touched, but replaces the actual quantum measurement with a
classical coin flip of a fixed bias instead of simulating the register.
`to_result`/`QPU_workload` extraction work the same way they do for
`StabilizerRuntime`; only the outcome bias is not physically faithful."""
struct DummyStabilizerRuntime <: AbstractStabilizerRuntime
    """Probability of sampling the +1 measurement outcome (the -1 outcome has probability `1 - p1_outcome_probs`)"""
    p1_outcome_probs::Float64
    """Gadget qubits touched by a measurement so far, mirroring
    `StabilizerRuntime.activated`; `nothing` before `build_rt_data` runs."""
    activated::Union{BitVector, Nothing}
end

DummyStabilizerRuntime() = DummyStabilizerRuntime(0.5, nothing)
DummyStabilizerRuntime(p::Float64) = DummyStabilizerRuntime(p, nothing)

"""
Runtime that starts out simulating the gadget register like `SimRuntime`, then
converts in place into a `HybridStabilizerRuntime` before the run's width
would exceed `maximum_width`.

The width of a run is the number of input qubits plus the number of gadget
qubits activated so far. `PBCCompiler.run` calls `transition` before every
measurement step and converts when performing that measurement in sim mode
would make the width (input qubits plus activated gadget qubits plus any
not-yet-activated gadget qubit in the measurement's support) larger than
`maximum_width`. Sim mode therefore never runs wider than `maximum_width`.

- `maximum_width` at least the total qubit count (input plus gadget qubits)
  never converts: the run behaves exactly like `maximum_width = nothing`
  (the default), i.e. like `SimRuntime` for the whole run, including
  `SimRuntime`'s `collapsed`/`ClassicalBiasedRes` reclassification of an
  isolated gadget qubit's first touch.
- `maximum_width` at or below the number of input qubits converts before the
  first measurement that touches a gadget qubit; measurements on input
  qubits alone before that point still run in sim mode.
"""
struct HybridRuntime{Q} <: AbstractRuntime
    """GeneralizedStabilizer object holding current quantum state within quantum computer"""
    quantum_memory::Q
    """Gadget qubits whose deferred T gate has already been applied, mirroring `SimRuntime.activated`"""
    activated::Union{BitVector, Nothing}
    """Gadget qubits whose measurement has been reclassified as a classical
    bias rather than a genuine quantum outcome, mirroring `SimRuntime.collapsed`."""
    collapsed::Union{BitVector, Nothing}
    """Number of non-zero elements in the density matrix at each simulation"""
    invsparsity_history::Vector{Int}
    """Maximum width (input qubits plus activated gadget qubits) the run may reach before converting into a `HybridStabilizerRuntime`; `nothing` means never convert"""
    maximum_width::Union{Int, Nothing}
end

HybridRuntime() = HybridRuntime(nothing, nothing, nothing, Int[], nothing)
HybridRuntime(m::Int64) = HybridRuntime(nothing, nothing, nothing, Int[], m)

"""
Runtime a `HybridRuntime` converts into once its width would exceed its
`maximum_width`. Behaves exactly like
`StabilizerRuntime` from that point on, but remembers the transition
snapshot [`to_result`](@ref) needs: which gadget qubits were already live in
`quantum_memory`, and how many measurements had been resolved, at the moment
of conversion. Without this snapshot that information would be
unrecoverable -- `activated` keeps being mutated by every measurement for
the rest of the run, so it no longer reflects the state at transition time
once the run finishes.
"""
struct HybridStabilizerRuntime{Q} <: AbstractStabilizerRuntime
    """GeneralizedStabilizer object holding current quantum state within quantum computer"""
    quantum_memory::Q
    """Gadget qubits whose deferred T gate has already been applied, mirroring `StabilizerRuntime.activated`"""
    activated::Union{BitVector, Nothing}
    """Number of non-zero elements in the density matrix at each simulation"""
    invsparsity_history::Vector{Int}
    """`activated`, snapshotted at the moment of transition"""
    activated_at_transition::BitVector
    """Number of measurements resolved (bits assigned in `measurement_results`) at the moment of transition"""
    n_measurements_at_transition::Int
end

"""
Cheap stand-in for `HybridRuntime`: same conversion control flow (starts out
coin-flipping like `DummyRuntime`, then converts in place into a
`DummyHybridStabilizerRuntime` before the run's width would exceed
`maximum_width`), but replaces the actual quantum measurement
with a classical coin flip of a fixed bias instead of simulating the gadget
register. With `maximum_width = nothing` (the default) it never
converts and behaves exactly like `DummyRuntime` for the whole run, including
`DummyRuntime`'s `collapsed`/`ClassicalBiasedRes` reclassification of an
isolated gadget qubit's first touch. The endpoints match `HybridRuntime`'s:
at or above the total qubit count it behaves exactly like the default, and at
or below the number of input qubits it converts before the first measurement
that touches a gadget qubit. As for `DummyRuntime`, `p1_outcome_probs` biases every
non-deterministic outcome, so `0` or `1` makes a run fully deterministic at
any threshold.
"""
struct DummyHybridRuntime <: AbstractRuntime
    """Probability of sampling the +1 measurement outcome (the -1 outcome has probability `1 - p1_outcome_probs`)"""
    p1_outcome_probs::Float64
    """Gadget qubits touched by a measurement so far, mirroring `HybridRuntime.activated`"""
    activated::Union{BitVector, Nothing}
    """Gadget qubits reclassified as a classical bias, mirroring `HybridRuntime.collapsed`."""
    collapsed::Union{BitVector, Nothing}
    """Maximum width (input qubits plus activated gadget qubits) the run may reach before converting into a `DummyHybridStabilizerRuntime`; `nothing` means never convert"""
    maximum_width::Union{Int, Nothing}
end

DummyHybridRuntime() = DummyHybridRuntime(0.5, nothing, nothing, nothing)
DummyHybridRuntime(m::Int64) = DummyHybridRuntime(0.5, nothing, nothing, m)

"""
Runtime a `DummyHybridRuntime` converts into once its width would exceed its
`maximum_width`. Behaves exactly like
`DummyStabilizerRuntime` from that point on, but remembers the transition
snapshot [`to_result`](@ref) needs, mirroring `HybridStabilizerRuntime`.
"""
struct DummyHybridStabilizerRuntime <: AbstractStabilizerRuntime
    """Probability of sampling the +1 measurement outcome (the -1 outcome has probability `1 - p1_outcome_probs`)"""
    p1_outcome_probs::Float64
    """Gadget qubits touched by a measurement so far, mirroring `DummyStabilizerRuntime.activated`"""
    activated::Union{BitVector, Nothing}
    """`activated`, snapshotted at the moment of transition"""
    activated_at_transition::BitVector
    """Number of measurements resolved (bits assigned in `measurement_results`) at the moment of transition"""
    n_measurements_at_transition::Int
end

"""Runtime that samples every measurement outcome classically with a fixed bias, used to traverse compilation branches deterministically."""
struct TraversalRuntime <: AbstractRuntime
    """Probability of sampling the +1 measurement outcome (the -1 outcome has probability `1 - p1_outcome_probs`)"""
    p1_outcome_probs::Float64
end

TraversalRuntime() = TraversalRuntime(1)
##
"""Struct that contains information describing current compiler state"""
Base.@kwdef struct CompilerState{R<:AbstractRuntime, T<:MixedDestabilizer}
    # R comes first so existing `CompilerState{<:SomeRuntime}` dispatch keeps
    # working. T is a parameter for the same reason as SimRuntime's Q: an
    # unparameterized `MixedDestabilizer` field is not concrete, which makes
    # `stabilizerview(state.stabilizer_group)` non-inferrable and turns the
    # per-row commutation scan in `get_measurement_result` into one dynamic
    # dispatch per stabilizer row per measurement.
    """Vector that holds all MeasurementResult in temporal order -- first measurement result is the first CircuitOp.Measurement being measured"""
    measurement_results::Vector{MeasurementResult.Type}
    """
    MixedDestabilizer tableau that describes the current quantum state
    It spans n qubits where n is the number of total qubits (gadget and input qubits)
    Its rank is below n before compilation is finished; the destabilizer half
    makes measurement projections cheap (no re-canonicalization per measurement)
    """
    stabilizer_group::T
    """Result of Measurement(..., bit, ...) is stored in classical_register[bit]"""
    classical_register::Vector{Union{Nothing,Bool}}
    """Contain current circuit object"""
    circuit::Circuit
    """Denote the Pauli Product Measurement that is being processed"""
    instruction_pointer::Int
    """Runtime backend used to obtain measurement results"""
    runtime::R
end

"""
    copy(rt::AbstractRuntime) -> AbstractRuntime

Copy a runtime deeply enough that measurements on the copy cannot be observed
through the original.

`TraversalRuntime` holds only a probability, so it is returned as-is.
`SimRuntime`, `StabilizerRuntime`, `DummyRuntime`, `DummyStabilizerRuntime`,
`HybridRuntime`, `HybridStabilizerRuntime`, `DummyHybridRuntime`, and
`DummyHybridStabilizerRuntime` are immutable structs but their *contents* are
not: `activated` is set element-wise (and, for the runtimes with a
`quantum_memory`, `quantum_memory` is projected in place and
`invsparsity_history` is appended to). Sharing any of those between two
states makes the second one skip its deferred T gate (or, for the dummies,
misreport which gadget qubits were touched) — a silently wrong outcome with no
error.
"""
Base.copy(rt::AbstractRuntime) = rt

# `SimRuntime`/`StabilizerRuntime`/`DummyRuntime`/`DummyStabilizerRuntime`/
# `HybridRuntime`/`HybridStabilizerRuntime`/`DummyHybridRuntime`/
# `DummyHybridStabilizerRuntime` all copy the same way -- copy every field,
# nil-guarded since `activated`/`quantum_memory`/`collapsed` can legitimately
# be `nothing` -- and differ only in their field lists, so one
# reflection-driven method covers all eight instead of one hand-written copy
# per type.
const _RuntimeWithMutableFields = Union{SimRuntime,StabilizerRuntime,DummyRuntime,DummyStabilizerRuntime,HybridRuntime,HybridStabilizerRuntime,DummyHybridRuntime,DummyHybridStabilizerRuntime}

function Base.copy(rt::R) where R<:_RuntimeWithMutableFields
    fields = ntuple(fieldcount(R)) do i
        f = getfield(rt, i)
        f === nothing ? nothing : copy(f)
    end
    return R(fields...)
end

function Base.copy(s::CompilerState)
    CompilerState(
        copy(s.measurement_results),
        copy(s.stabilizer_group),
        copy(s.classical_register),
        copy(s.circuit),
        s.instruction_pointer,
        copy(s.runtime)
    )
end
##
"""Final outcome of compiling/running a circuit, produced by [`to_result`](@ref)."""
struct CompilationResult
    """Vector that holds all MeasurementResult in temporal order -- first measurement result is the first CircuitOp.Measurement being measured"""
    measurement_results::Vector{MeasurementResult.Type}
    """Joint Pauli measurements that must be executed on the QPU, restricted to the gadget qubits"""
    QPU_workload::Vector{MeasurementResult.Type}
    """
    Stabilizer object that describes current quantum state
    It has n columns where n is the number of total qubits (gadget and input qubits)
    The tableau is not square (full-rank) before compilation is finished
    """
    stabilizer_group::Stabilizer
    """Number of sequential joint measurements the QPU must perform"""
    QPUDuration::Int
end
##
function _result_type_str(t)
    t == :ClassicalDetermRes && return "ClassicalDeterministic"
    t == :ClassicalRandomRes && return "ClassicalRandom"
    t == :ClassicalBiasedRes && return "ClassicalBiased"
    t == :QuantumRes         && return "Quantum"
    return string(t)
end

_bool_str(::Nothing) = "nothing"
_bool_str(b::Bool) = string(b)

"""
Print one indented line per measurement result in `measurement_results`
(`"undefined"` for unassigned slots), shared by the `CompilerState` and
`CompilationResult` `show` methods.
"""
function _print_measurements(io::IO, measurement_results)
    n = length(measurement_results)
    println(io, "  Measurements ($n):")
    for i in 1:n
        if !isassigned(measurement_results, i)
            println(io, "    [$i] undefined")
            continue
        end
        m = measurement_results[i]
        println(io, "    [$i] ", m.pauli,
                    "  →  ", _bool_str(m.result),
                    "  (", _result_type_str(variant_name(m)), ")")
    end
end

"""
    show(io::IO, result::CompilerState)

Pretty-print all debug-relevant fields of a `CompilerState`.

# Arguments
- `io`: output stream
- `result`: compiler state to display

# Returns
Nothing; writes to `io`.
"""
function Base.show(io::IO, result::CompilerState)
    println(io, "CompilerState [debug]")
    println(io, "  Instruction Pointer: ", result.instruction_pointer)
    _print_measurements(io, result.measurement_results)
    reg = join(map(_bool_str, result.classical_register), ", ")
    println(io, "  Classical Register: [", reg, "]")
    print(io, "  Stabilizer Group:\n")
    show(io, stabilizerview(result.stabilizer_group))
end

"""
    show(io::IO, r::CompilationResult)

Pretty-print a `CompilationResult`.

# Arguments
- `io`: output stream
- `r`: compilation result to display

# Returns
Nothing; writes to `io`.
"""
function Base.show(io::IO, r::CompilationResult)
    println(io, "Compilation Result")
    _print_measurements(io, r.measurement_results)
    nq = length(r.QPU_workload)
    println(io, "  QPU Workload ($nq):")
    for (j, m) in enumerate(r.QPU_workload)
        println(io, "    [$j] ", m.pauli,
                    "  →  ", _bool_str(m.result))
    end
    println(io, "  QPU Duration: ", r.QPUDuration)
    print(io, "  Stabilizer Group:\n")
    show(io, r.stabilizer_group)
end
