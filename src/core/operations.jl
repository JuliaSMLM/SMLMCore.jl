"""
    cat_smld(smlds::Vector{<:AbstractSMLD})
    cat_smld(smlds::AbstractSMLD...)

Concatenate SMLDs into one, keeping every emitter's frame and dataset numbers.

# Returns
- A new SMLD of the first input's type that holds every input's emitters, in order.

# Notes
- The cameras must be the same: the same type and equal values in every field, calibration
  included (a scalar and a uniform map of the same value differ). Otherwise an `ErrorException`
  names the input and the fields that differ.
- All inputs must hold the same emitter type.
- `n_frames` and `n_datasets` are the largest of the inputs'.
- Metadata is a copy of the first input's, plus `"concatenated_from" => number of inputs`. The
  other inputs' metadata are dropped.
- The result's emitters are the inputs' own objects (see [`@filter`](@ref)).
- With one input, the result is a new SMLD with a new emitter vector and the
  `"concatenated_from"` key, as with several. An empty vector throws an `ErrorException`.
- `cat_smld(xs)` gives the same emitters, `n_frames` and `n_datasets` as `merge_smld(xs)`
  without renumbering; only the metadata keys differ.

# Example
```jldoctest
julia> cam = IdealCamera(64, 64, 0.1);

julia> a = BasicSMLD([Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0)], cam, 1, 1);

julia> b = BasicSMLD([Emitter2DFit{Float64}(3.0, 4.0, 1200.0, 12.0, 0.01, 0.01, 60.0, 2.0)], cam, 1, 1);

julia> c = cat_smld(a, b);

julia> length(c), c.n_frames, c.metadata["concatenated_from"]
(2, 1, 2)
```

# See also
[`merge_smld`](@ref)
"""
function cat_smld(smlds::Vector{<:AbstractSMLD})
    isempty(smlds) && error("No SMLDs to concatenate")

    # One input goes through the same steps as several: the result is a new SMLD with a new
    # emitter vector and the same metadata keys, never the input itself.
    ref_camera = smlds[1].camera
    for k in 2:length(smlds)
        is_same_camera(ref_camera, smlds[k].camera) ||
            error("Cannot concatenate SMLDs with different cameras: ",
                _camera_difference(k, ref_camera, smlds[k].camera))
    end

    # Concatenate emitters
    all_emitters = vcat([smld.emitters for smld in smlds]...)

    # Find maximum frame and dataset numbers
    max_frames = _count_max(smld.n_frames for smld in smlds)
    max_datasets = _count_max(smld.n_datasets for smld in smlds)

    # Combine metadata
    metadata = copy(smlds[1].metadata)
    metadata["concatenated_from"] = length(smlds)

    # Use typeof(smlds[1]) instead of typeof(first(smlds)); a count its type cannot hold exactly
    # throws, as in merge_smld
    result = typeof(smlds[1])(
        all_emitters,
        ref_camera,
        max_frames,
        max_datasets,
        metadata
    )
    isequal(result.n_frames, max_frames) ||
        throw(InexactError(:cat_smld, typeof(result.n_frames), max_frames))
    isequal(result.n_datasets, max_datasets) ||
        throw(InexactError(:cat_smld, typeof(result.n_datasets), max_datasets))
    return result
end

# Varargs version
cat_smld(smlds::AbstractSMLD...) = cat_smld(collect(smlds))

"""
    merge_smld(smlds::Vector{<:AbstractSMLD}; adjust_frames=false, adjust_datasets=false)
    merge_smld(smlds::AbstractSMLD...; adjust_frames=false, adjust_datasets=false)

Merge SMLDs into one, optionally renumbering frames or datasets so that the inputs stay apart.

# Keyword Arguments
- `adjust_frames=false`: place each input's frames after the earlier inputs' frames. Needs
  emitters with a `frame` property.
- `adjust_datasets=false`: place each input's datasets after the earlier inputs' datasets. Needs
  emitters with a `dataset` property.

`Emitter2D` and `Emitter3D` have neither property; renumbering them throws an error that names
the missing field (a `FieldError` from Julia 1.12, an `ErrorException` before).

# Returns
- A new SMLD of the first input's type that holds every input's emitters, in order.

# Notes
- The cameras must be the same, by the rule in [`cat_smld`](@ref), and all inputs must hold the
  same emitter type.
- With `adjust_frames`, each input's frame numbers move by the sum of the earlier inputs'
  `n_frames`, and the result's `n_frames` is that sum over all inputs; without it, `n_frames` is
  the largest of the inputs'. `adjust_datasets` does the same for dataset numbers and
  `n_datasets`. When every input's emitters lie in frames `1:n_frames`, `adjust_frames` therefore
  keeps the inputs' frames apart, and when they lie in datasets `1:n_datasets`,
  `adjust_datasets` keeps the inputs' datasets apart; numbers an input declares but does not use
  stay empty in the result. This is not checked: a number outside that range can equal one from
  another input.
- The inputs are never modified. Each renumbered emitter is a new object, one per entry, even
  when an input lists the same emitter object more than once. Only the requested numbers are
  changed, so an emitter type with a `frame` field and no `dataset` field can be renumbered by
  frame, and immutable emitter types can be renumbered.
- The interface an emitter type gives `merge_smld`: its frame and dataset are its `frame` and
  `dataset` fields, read and written as fields (a mutable type defines no `getproperty` or
  `setproperty!` of its own). A renumbered emitter is built from the input's fields, those two moved:
  the fields that hold arrays or other objects are shared with the input emitter (fields left
  unset stay unset), as `cat_smld` shares whole emitters. A mutable type with an unset field
  before a `const` field that is set is deep-copied.
- A mutable type that defines its own `getproperty` or `setproperty!` is outside that
  interface, whatever names its methods handle (`merge_smld` cannot tell which they change),
  as an array type that breaks the `AbstractArray` interface is outside Base's. It is
  renumbered as 0.1.0 renumbered every mutable emitter, through those methods:
  `c.frame = c.frame + offset`, then `c.dataset = c.dataset + offset`, on a deep copy `c`, so
  nothing they write into the emitter or the objects it holds reaches the input. An immutable
  type is rebuilt from its fields, as in 0.1.0, whatever its own `getproperty` reads.
- A moved number is the exact sum, stored in the field's type (a field of a union or abstract
  type keeps the sum's own type, as in 0.1.0); one that does not fit throws an `OverflowError`
  or `InexactError`, as does a result count that cannot hold its value exactly. A NaN or
  infinite float number, or `missing`, stays as it is; an offset from a count that is not
  finite moves nothing and throws an `InexactError`.
- The first input's emitters (and, without renumbering, every input's) are the inputs' own
  objects, as in [`cat_smld`](@ref).
- Metadata is a copy of the first input's, plus `"merged_from"` (the number of inputs),
  `"frame_adjustment"` and `"dataset_adjustment"` (the two keywords). The other inputs' metadata
  are dropped.
- With one input, the result is a new SMLD with these metadata keys, as with several; its
  numbers do not move. An empty vector throws an `ErrorException`.

# Example
```jldoctest
julia> cam = IdealCamera(64, 64, 0.1);

julia> a = BasicSMLD([Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0; frame=3)], cam, 10, 1);

julia> b = BasicSMLD([Emitter2DFit{Float64}(3.0, 4.0, 1200.0, 12.0, 0.01, 0.01, 60.0, 2.0; frame=3)], cam, 10, 1);

julia> m = merge_smld(a, b; adjust_frames = true);

julia> [e.frame for e in m.emitters], m.n_frames
([3, 13], 20)

julia> b.emitters[1].frame   # the input is unchanged
3
```

# See also
[`cat_smld`](@ref)
"""
function merge_smld(smlds::Vector{<:AbstractSMLD};
    adjust_frames::Bool=false,
    adjust_datasets::Bool=false)
    isempty(smlds) && error("No SMLDs to merge")

    # Check camera compatibility (one input goes through the same steps as several)
    for k in 2:length(smlds)
        is_same_camera(smlds[1].camera, smlds[k].camera) ||
            error("Cannot merge SMLDs with different cameras: ",
                _camera_difference(k, smlds[1].camera, smlds[k].camera))
    end

    # The first input keeps its numbers. Each later input moves by the earlier inputs' total
    # n_frames and n_datasets. Renumbering never changes an emitter in place: the inputs' emitters
    # are shared with the caller (and an input may list one object twice), so each entry becomes
    # a new emitter with the moved numbers.
    renumber = adjust_frames || adjust_datasets
    all_emitters = copy(smlds[1].emitters)
    sizehint!(all_emitters, sum(smld -> length(smld.emitters), smlds))
    # Running totals, summed only when they are used: in Int or the counts' wider type, checked,
    # so a sum never wraps.
    frame_offset = smlds[1].n_frames
    dataset_offset = smlds[1].n_datasets
    cache = IdDict{Any,Any}()  # per emitter type, for the whole merge
    for smld in smlds[2:end]
        if renumber
            _append_renumbered!(all_emitters, smld.emitters,
                adjust_frames ? _offset(frame_offset) : 0,
                adjust_datasets ? _offset(dataset_offset) : 0, cache)
        else
            append!(all_emitters, smld.emitters)
        end
        adjust_frames && (frame_offset = _count_add(frame_offset, smld.n_frames))
        adjust_datasets && (dataset_offset = _count_add(dataset_offset, smld.n_datasets))
    end

    new_n_frames = adjust_frames ? frame_offset : _count_max(smld.n_frames for smld in smlds)
    new_n_datasets = adjust_datasets ? dataset_offset :
                     _count_max(smld.n_datasets for smld in smlds)

    # Combine metadata
    metadata = copy(smlds[1].metadata)
    metadata["merged_from"] = length(smlds)
    metadata["frame_adjustment"] = adjust_frames
    metadata["dataset_adjustment"] = adjust_datasets

    # Create the new SMLD object; a count its type cannot hold exactly (a float total) throws
    result = typeof(first(smlds))(
        all_emitters,
        smlds[1].camera,
        new_n_frames,
        new_n_datasets,
        metadata
    )
    isequal(result.n_frames, new_n_frames) ||
        throw(InexactError(:merge_smld, typeof(result.n_frames), new_n_frames))
    isequal(result.n_datasets, new_n_datasets) ||
        throw(InexactError(:merge_smld, typeof(result.n_datasets), new_n_datasets))
    return result
end



# Varargs version
merge_smld(smlds::AbstractSMLD...; kwargs...) = merge_smld(collect(smlds); kwargs...)

# Function barrier: `emitters` has a concrete type here even when the input vector does not.
# `cache` holds, for the whole merge, whether each emitter type is mutable with its own property
# methods, and so is moved through them on a deep copy as in 0.1.0.
function _append_renumbered!(dest, emitters, df::Real, dd::Real, cache::IdDict{Any,Any})
    for e in emitters
        T = typeof(e)
        # no closure here: with a run-time T, building one per emitter costs more than the move
        own = get(cache, T, nothing)
        own === nothing &&
            (own = cache[T] = ismutabletype(T) && (_has_own_getter(T) || _has_own_setter(T)))
        push!(dest, own::Bool ? _renumbered_by_property(e, df, dd) : _renumbered(e, df, dd))
    end
    return dest
end

# Whether `E` has a `getproperty` or `setproperty!` method other than Base's field access,
# wherever that method is defined.
_own_method(f, sig, default) = any(m -> m !== default, methods(f, sig))
_has_own_getter(E::Type) =
    _own_method(getproperty, Tuple{E,Symbol}, which(getproperty, Tuple{Any,Symbol}))
_has_own_setter(E::Type) =
    _own_method(setproperty!, Tuple{E,Symbol,Any}, which(setproperty!, Tuple{Any,Symbol,Any}))

# A whole number as an integer: a float or Rational count or offset that holds one moves
# numbers exactly.
_whole(x::Integer) = x
_whole(x::AbstractFloat) = isinteger(x) ? BigInt(x) : x
_whole(x::Rational) = isinteger(x) ? BigInt(numerator(x)) : x
_whole(x) = x

# The largest count, compared exactly and kept as given (`maximum` would promote first, and a
# Float32 can round an Int); a NaN count gives NaN, as `maximum` does, in any order, and of
# -0.0 and 0.0 the result is 0.0, as with `maximum`.
_count_max(counts) = reduce(counts) do a, b
    # a `missing` count (an unknown length) gives `missing`, as `maximum` does
    (a === missing || b === missing) && return missing
    (b > a || b != b || (b == a && signbit(a) && !signbit(b))) && a == a ? b : a
end

# A sum of two counts in Int or the counts' wider type, checked so that it cannot wrap; whole
# numbers held as floats or Rationals are summed as integers, and a sum of other numbers must be
# exact in their promoted type.
_count_add(a::Integer, b::Integer) = Base.checked_add(promote(a, b, 0)...)
function _count_add(a, b)
    wa, wb = _whole(a), _whole(b)
    wa isa Integer && wb isa Integer && return _count_add(wa, wb)
    (a isa Real && b isa Real) || return a + b
    T = promote_type(typeof(a), typeof(b))
    r = _sum_as(T, a, b)
    r === nothing && throw(InexactError(:merge_smld, T, (a, b)))
    return r
end

# An offset as an Int when it fits (so Int emitter numbers move in Int), else as it is.
_offset(d::Integer) = d isa Int || !(typemin(Int) <= d <= typemax(Int)) ? d : Int(d)
_offset(d) = (w = _whole(d); w isa Integer ? _offset(w) : w)

# `old + d`, exactly, as a `T`, or `nothing` when a `T` cannot hold it. Whole numbers are
# summed as integers (no BigFloat precision is involved). A NaN or infinite number on either
# side stays as it is, in either order (a finite number is not added in its type, which could
# overflow: -Inf16 moved by 100000 stays -Inf16); two of them give their float sum.
function _sum_as(::Type{T}, old::Real, d::Real) where {T}
    T <: Real || return nothing
    fo, fd = !(old isa AbstractFloat) || isfinite(old), !(d isa AbstractFloat) || isfinite(d)
    if !(fo && fd)
        v = fo ? d : fd ? old : old + d
        r = try convert(T, v) catch err; err isa InterruptException && rethrow(); nothing end
        return r isa T ? r : nothing
    end
    o = _int_or_nothing(old)
    q = if o !== nothing && d isa Integer
        s, wrapped = Base.add_with_overflow(promote(o, d)...)
        wrapped ? BigInt(o) + BigInt(d) : s
    else
        _exact_sum(old, d)
    end
    # The exact sum in `T`: a fraction in a machine float rounded once from integers alone, so no
    # BigFloat precision is involved; then it must equal the exact sum
    r = try
        q isa Rational && T <: Union{Float16,Float32,Float64} ? _nearest_float(T, q) : convert(T, q)
    catch err
        err isa InterruptException && rethrow()
        return nothing
    end
    return r isa T && _exact(r, q) ? r : nothing
end
_sum_as(::Type, old, d) = nothing

# A whole number that an Int holds, as an Int (so a float frame moves without BigInt), or nothing.
_int_or_nothing(x::Integer) = x
_int_or_nothing(x::AbstractFloat) = isinteger(x) && -0x1p62 <= x <= 0x1p62 ? Int(x) : nothing
_int_or_nothing(x) = nothing

# The exact value of `old + d`, and whether `r` is that value.
_exact_sum(old, d) = isinteger(old) && isinteger(d) ? BigInt(old) + BigInt(d) :
                     _exact_rational(old) + _exact_rational(d)
_exact(r, q::Integer) = isfinite(r) && isinteger(r) && r == q
_exact(r, q::Rational) = isfinite(r) && _exact_rational(r) == q
# A finite number as the exact Rational it is; a BigFloat from its own bits (converting one
# rounds it to BigFloat's current precision).
_exact_rational(x) = Rational{BigInt}(x)
function _exact_rational(x::BigFloat)
    m, e, den = Base.decompose(x)
    return e >= 0 ? Rational{BigInt}(m * big(2)^e, den) : Rational{BigInt}(m, den * big(2)^-e)
end

# `old + d` as 0.1.0 computed it, in its promoted type, but exact: a sum that type cannot hold
# throws instead of wrapping or rounding. A number that is not real (`missing`) is summed as is.
function _moved_value(old, d)
    _check_offset(old, d)
    (old isa Real && d isa Real) || return old + d
    T = promote_type(typeof(old), typeof(d))
    r = _sum_as(T, old, d)
    r === nothing && throw(InexactError(:merge_smld, T, (old, d)))
    return r
end

# A moved number stored in a field of type `FT`: the exact sum in that type, or an
# `OverflowError` (an integer sum past its type) or `InexactError` (a field that cannot hold
# it). A field of a union or abstract type keeps the sum in its own type, as in 0.1.0.
_moved_field(::Type{FT}, old::Integer, d::Integer) where {FT<:Integer} =
    convert(FT, Base.checked_add(promote(old, d)...))
function _moved_field(::Type{FT}, old, d) where {FT}
    _check_offset(old, d)
    (old isa Real && d isa Real) || return convert(FT, old + d)   # `missing` stays as it is
    if !isconcretetype(FT)
        v = _moved_value(old, d)
        r = convert(FT, v)
        # a union field can convert the sum to a narrower float, which can round it; the error
        # names that concrete type (an `InexactError` for a union type cannot be printed)
        isequal(r, v) || r == v || throw(InexactError(:merge_smld, typeof(r), (old, d)))
        return r
    end
    r = _sum_as(FT, old, d)
    r === nothing && throw(InexactError(:merge_smld, FT, (old, d)))
    return r
end
# An offset from a count that is not finite (NaN, Inf) moves no number, `missing` included: it
# throws, naming the offset's type (a count sum keeps such a count, as floats do).
_check_offset(old, d) =
    d isa Real && !isfinite(d) && throw(InexactError(:merge_smld, typeof(d), (old, d)))

# A mutable emitter whose type has its own `getproperty` or `setproperty!`: a deep copy, so
# nothing they write can reach `e`, moved through them as 0.1.0 moved it (`c.frame += offset`,
# then `c.dataset += offset`), with the sum exact in its own type. What the type's methods then
# store and read is the result.
function _renumbered_by_property(e, df, dd)
    c = deepcopy(e)
    iszero(df) || (c.frame = _moved_value(c.frame, df))
    iszero(dd) || (c.dataset = _moved_value(c.dataset, dd))
    return c
end

# A new emitter equal to `e` except that its frame and dataset fields are moved by `df` and `dd`;
# `e` is not changed, fields that hold objects are shared, fields left unset stay unset, and a
# number with a zero move is not read or written. Only fields are read and written: no getter or
# setter of the type's own runs. This needs a `frame` field only for a frame move and a `dataset`
# field only for a dataset move.
@generated function _renumbered(e::E, df::Real, dd::Real) where {E<:AbstractEmitter}
    names = fieldnames(E)
    n = length(names)
    mut = ismutabletype(E)
    # A number with no field: for a mutable type `getproperty`'s error (0.1.0 read `e.frame`),
    # for an immutable one an ArgumentError, as in 0.1.0.
    checks = Expr[]
    for (nm, d) in ((:frame, :df), (:dataset, :dd))
        nm in names && continue
        read = mut ? :(getproperty(e, $(QuoteNode(nm)))) : nothing
        push!(checks, :(iszero($d) || ($read;
            throw(ArgumentError(string($E, " has no ", $(string(nm)), " field to renumber"))))))
    end
    move(nm) = nm === :frame ? :df : nm === :dataset ? :dd : nothing
    args = Any[]
    for (i, nm) in enumerate(names)
        d = move(nm)
        push!(args, d === nothing ? :(getfield(e, $i)) :
            :(iszero($d) ? getfield(e, $i) : _moved_field($(fieldtype(E, i)), getfield(e, $i), $d)))
    end
    body = Expr(:new, E, args...)
    objects = findall(j -> !isbitstype(fieldtype(E, j)), 1:n)
    isempty(objects) && return Expr(:block, checks..., body)
    unset_move(j) = (d = move(names[j]); d === nothing ? nothing :
        :(iszero($d) || throw(ArgumentError(string($E, ": cannot move ", $(string(names[j])),
                                                   ", which this emitter leaves unset")))))
    if !mut
        # An immutable emitter can leave fields unset only at the end (`new` with fewer
        # arguments): rebuild with the fields `e` has set, and throw if a requested move falls
        # among the fields it leaves unset.
        for i in reverse(objects)
            lost = [unset_move(j) for j in i:n if unset_move(j) !== nothing]
            body = :(isdefined(e, $i) ? $body : $(Expr(:block, lost..., Expr(:new, E, args[1:i-1]...))))
        end
        return Expr(:block, checks..., body)
    end
    # A mutable emitter with an unset field: `const` fields can only be given to `new`, so build
    # with the fields before the first unset one and set each later field `e` has, when every
    # `const` field from there on is an unset object field; otherwise deep-copy and set the moved
    # fields (a moved `const` field then cannot be moved).
    refuse, moved = Expr[], Expr[]
    for j in 1:n
        d = move(names[j])
        d === nothing && continue
        isconst(E, j) ?
            push!(refuse, :(iszero($d) || throw(ArgumentError(string($E, ": cannot move ",
                $(string(names[j])), ", a const field, in an emitter with an unset field ",
                "before a set const one"))))) :
            push!(moved, :(iszero($d) ||
                ($(j in objects ? :(isdefined(e, $j) || $(unset_move(j))) : nothing);
                 setfield!(c, $j, $(args[j])))))
    end
    hole = Expr(:block, refuse..., :(c = deepcopy(e)), moved..., :c)
    # `e` with object field `i` the first unset one
    function first_unset(i)
        consts = [j for j in i:n if isconst(E, j)]
        all(j -> j in objects, consts) || return hole
        sets = Any[]
        for j in i:n
            isconst(E, j) && (unset_move(j) === nothing || push!(sets, unset_move(j)); continue)
            set = :(setfield!(c, $j, $(args[j])))
            push!(sets, j in objects ? :(isdefined(e, $j) ? $set : $(unset_move(j))) : set)
        end
        build = Expr(:block, :(c = $(Expr(:new, E, args[1:i-1]...))), sets..., :c)
        isempty(consts) && return build
        any_set = foldl((a, b) -> :($a || $b), (:(isdefined(e, $j)) for j in consts))
        return :($any_set ? $hole : $build)
    end
    for i in reverse(objects)
        body = :(isdefined(e, $i) ? $body : $(first_unset(i)))
    end
    return Expr(:block, checks..., body)
end

# Two cameras are the same when they have the same type and the same value in every field: pixel
# edges and calibration (an sCMOS camera's offset, gain, read noise and QE). Each value is compared
# by what it is, and nothing else is entered, so a container's internal storage is never read:
# - numbers by value: `==` (so -0.0 equals 0.0, as before), and NaN equals NaN;
# - arrays element by element, whatever their types (axes must match, and an empty slot matches
#   only an empty slot); dictionaries entry by entry; tuples element by element;
# - a camera held in a field (a camera that wraps another), and any immutable struct, field by
#   field (a field left undefined matches only one left undefined);
# - anything else (a string, or a mutable object such as a lock or an instrument handle) with its
#   own `==`, which for a mutable struct without a `==` method means the same object.
# Values of two different types are different unless both are numbers, arrays, dictionaries or
# tuples. An array whose elements are not plain bits, a dictionary, or a mutable camera met again
# while its own comparison is under way (a cycle) compares as equal so far; the rest of the walk
# decides. A plain-bits field that a constructor leaves unset holds whatever was in memory.
is_same_camera(cam1::AbstractCamera, cam2::AbstractCamera) =
    cam1 === cam2 ||
    (typeof(cam1) === typeof(cam2) && _same_value(cam1, cam2, IdDict{Any,Nothing}()))

# For the error when input k's camera is not the first input's: the two types, or the fields
# whose values differ (each field compared on its own by the rule above).
function _camera_difference(k::Integer, a::AbstractCamera, b::AbstractCamera)
    head = string("input ", k, "'s camera differs from input 1's in ")
    typeof(a) === typeof(b) || return string(head, "type (", typeof(b), ", not ", typeof(a), ")")
    names = String[]
    for i in 1:fieldcount(typeof(a))
        da = isdefined(a, i)
        same = da == isdefined(b, i) &&
            (!da || _same_value(getfield(a, i), getfield(b, i), IdDict{Any,Nothing}()))
        same || push!(names, string(fieldname(typeof(a), i)))
    end
    isempty(names) && return string(head, "its values")
    return string(head, length(names) == 1 ? "field " : "fields ", join(names, ", "))
end
function _same_value(a, b, seen)
    a === b && return true
    a isa Number && b isa Number && return _same_number(a, b)
    if a isa AbstractArray && b isa AbstractArray
        if isbitstype(eltype(a)) && isbitstype(eltype(b))
            (a == b) === true && return true
        else
            _revisit!(seen, a, b) && return true
        end
        return _same_elements(a, b, seen)
    end
    if a isa AbstractDict && b isa AbstractDict
        _revisit!(seen, a, b) && return true
        length(a) == length(b) || return false
        for (k, v) in a
            haskey(b, k) || return false
            _same_value(v, b[k], seen) || return false
        end
        return true
    end
    if a isa Tuple && b isa Tuple
        length(a) == length(b) || return false
        for i in eachindex(a)
            _same_value(a[i], b[i], seen) || return false
        end
        return true
    end
    T = typeof(a)
    T === typeof(b) || return false
    if a isa AbstractCamera
        ismutable(a) && _revisit!(seen, a, b) && return true
        return _same_fields(a, b, seen)
    end
    isstructtype(T) && !ismutabletype(T) && return _same_fields(a, b, seen)
    return (a == b) === true
end
function _same_number(a::Number, b::Number)
    (a == b) === true && return true
    a isa AbstractFloat && b isa AbstractFloat && return isnan(a) && isnan(b)
    a isa Complex && b isa Complex &&
        return _same_number(real(a), real(b)) && _same_number(imag(a), imag(b))
    return false
end
function _same_elements(a::AbstractArray, b::AbstractArray, seen)
    axes(a) == axes(b) || return false
    for i in eachindex(a, b)
        da = isassigned(a, i)
        da == isassigned(b, i) || return false
        da && !_same_value(a[i], b[i], seen) && return false
    end
    return true
end
function _same_fields(a::T, b::T, seen) where {T}
    for i in 1:fieldcount(T)
        da = isdefined(a, i)
        da == isdefined(b, i) || return false
        da && !_same_value(getfield(a, i), getfield(b, i), seen) && return false
    end
    return true
end
# Records the pair (a, b) as under comparison; true if it already was. A pair stays recorded: a
# later meeting finds it either still under way or already found equal, since a difference ends
# the whole walk. Keyed by the pair, so meeting `a` beside a different `b` is not a revisit.
function _revisit!(seen, a, b)
    haskey(seen, (a, b)) && return true
    seen[(a, b)] = nothing
    return false
end
