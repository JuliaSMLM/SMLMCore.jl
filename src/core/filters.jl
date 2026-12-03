"""
    @filter(smld, condition)

Return a new SMLD with the emitters for which `condition` holds, a Julia expression written in
terms of emitter properties.

Each name in `condition` is an emitter property when the emitter has a property of that name
(`hasproperty`), and otherwise the variable or function of that name where `@filter` is called.
A condition can therefore mix properties with local variables, constants and functions:
`@filter(smld, photons > threshold)`, `@filter(smld, abs(x) < 1.0)`,
`@filter(smld, !(frame in skip))`, `@filter(smld, frame in 1:10 && x ≤ x_max)`. A name that is
both an emitter property and a variable reads the property; write `\$name` for the variable:
`@filter(smld, dataset == \$dataset)` keeps the emitters of the data set numbered by the
variable `dataset`, and `\$f(x)` calls the caller's `f`; each `\$expr` is evaluated once, where
`@filter` is called. A name that is neither is read with `getproperty`, so a property that the
emitter computes without listing it in `propertynames` is still read when no variable of that
name is defined where `@filter` is called (names Julia exports, such as `time`, count as
defined), and a missing one throws the error `getproperty` gives. `e` is the emitter itself, so
`e.name` reads its property `name`, as in 0.1.0, and `f(e)` passes the emitter to `f`; write
`\$e` for a caller variable named `e`, and `e.e` for an emitter property named `e`.

A property is read where the condition reaches it, as in 0.1.0, so `photons > 100 && z > 0`
never reads `z` of an emitter with 100 photons or fewer. The data set is evaluated first, then
each `\$expr` and each caller variable the condition names, once, where `@filter` is called.
Names the condition binds itself (an argument of `x -> ...`, a loop or `let` variable, a name
it assigns, a `where` parameter) keep Julia's own scope rules, as in
`@filter(smld, all(s -> s < 0.02, (σ_x, σ_y)))`: each such name starts, before the condition
runs, as the emitter's property or the caller's variable of that name (else `nothing`), and an
assignment in the condition changes only that binding, never the caller's variable (a name it
declares `global` is the module's). `e` follows the same rules, starting as the emitter: inside
a construct that binds `e` (`e -> ...`, a generator or loop over `e` or `(i, e)`, `let e = ...`)
it is that construct's, and `catch e`, `e = ...` or `(i, e) = ...` assigns it, as in Julia. Operators (`>`, `in`, `&&`) are
never properties; keyword names, field names, types in `x::T` (read by Julia where the
condition runs) and quoted code are not names. Other macros in the condition expand first. A
free name inside a nested `@filter` is the inner emitter's property when it has one, and
otherwise follows the outer condition (the outer emitter's property when it has one, read only
then). The condition is the body of a function called once per emitter, so `return v` gives
that emitter's answer. It must give `true` or `false` (or `1` or `0`) for each emitter. A
condition whose truth can be an assignment's value (`dataset = 1` for `==`: alone, last in a
block or `try`, returned, an operand of `&&`, `||`, `&`, `|` or `!`, or the test or a branch of
`if`) is refused with an `ArgumentError` when the macro expands, as is an assignment written
through the name `e` anywhere in it, plain, compound, typed or destructured (`e.dataset = 1`,
`e.v[1] = 0`, `e.photons += 1`, `(e.dataset, t) = (1, 0)`), which would change the input. That
holds even where the condition binds `e` to something else: a copy to be changed takes another
name (`c = deepcopy(e); c.photons -= 1`).

The caller's variables are read outside the function that tests each emitter, so that function
captures none of them, except a type named in `x::T` or a `where` bound, which Julia reads as
written. A `@filter` inside a comprehension or closure of the caller reads them
inside that closure, which captures them as any Julia closure does: a captured local that the
caller assigns again later is boxed, slowing the caller (`\$name` does not change this).

The result has a new emitter vector, but its emitters are the input's own mutable objects:
setting `bright.emitters[1].photons = 0` changes `smld` as well. `deepcopy` the result before
changing emitters in place. The same holds for [`filter_roi`](@ref), [`filter_frames`](@ref)
and [`cat_smld`](@ref).

# Example
```jldoctest
julia> cam = IdealCamera(64, 64, 0.1);

julia> smld = BasicSMLD([
           Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0; frame=1),
           Emitter2DFit{Float64}(3.0, 4.0, 1200.0, 12.0, 0.03, 0.03, 60.0, 2.0; frame=5),
       ], cam, 5, 1);

julia> length(@filter(smld, photons > 1100))
1

julia> length(@filter(smld, σ_x < 0.02 && frame in (1, 2)))
1

julia> length(@filter(smld, 0.5 <= x <= 5.0))
2

julia> threshold = 1100.0;

julia> length(@filter(smld, photons > threshold && abs(x - 3.0) ≤ 0.5))
1

julia> frame = 5;

julia> length(@filter(smld, frame == \$frame))
1
```
"""
macro filter(smld, condition)
    # `@filter(smld, dataset = 1)` is a slip for `==`; 0.1.0 wrote 1 into every emitter.
    _filter_check_value(condition, true)
    _filter_check_returns(condition, true)
    e = gensym(:emitter)
    # `$expr` is the caller's value: bound once, where @filter is called, outside every name the
    # condition binds; a nested @filter's own `$` stay its own.
    interpolated = Pair{Symbol,Any}[]
    cond = _filter_interpolations!(interpolated, condition, __module__)
    # Other macros expand first, so the names found are those of the code they become.
    cond = macroexpand(__module__, cond; recursive = true)
    _filter_check_value(cond, false)
    _filter_check_returns(cond, false)
    # An assignment into the emitter would change the input data.
    w = _filter_emitter_write(condition)
    w === nothing && (w = _filter_emitter_write(cond))
    w === nothing || throw(ArgumentError(string("@filter: the condition assigns to the emitter, `",
        w, "`, which would change the input (to compare, write `==`; to change a copy, give it ",
        "another name: `c = deepcopy(e)`)")))
    names, binders = Set{Symbol}(), Set{Symbol}()
    _filter_names!(names, binders, cond)
    # `e` is the emitter (so `e.name` reads it, as in 0.1.0), wherever the condition does not
    # bind `e` itself; the names `$expr` became are the caller's values.
    skip = push!(Set{Symbol}(first.(interpolated)), :e)
    used = sort!([n for n in union(names, binders) if !(n in skip) && _filter_is_variable(n)])
    # Each name's caller binding is read once, where @filter is called, so the emitter function
    # never captures a caller variable (a caller local captured and assigned later would be
    # boxed, slowing the caller's whole function).
    caller = Dict(n => gensym(n) for n in used)
    reads = [Expr(:(=), caller[n], :($(Expr(:isdefined, n)) ? $n :
                                     $(GlobalRef(@__MODULE__, :_FILTER_UNDEFINED)))) for n in used]
    # A name the condition never binds is the same name wherever it appears, so each read is
    # replaced in place by its lookup, run only when reached (as 0.1.0 read properties).
    free = Set{Symbol}(n for n in used if !(n in binders))
    :e in binders || (push!(free, :e); caller[:e] = e)
    cond = _filter_reads(cond, e, free, caller)
    # A name the condition binds somewhere is bound before it runs, and the condition then runs
    # as written inside, so Julia's own scope rules decide what it means where, and assignments
    # reach only these bindings, never the caller's variables.
    bound = Any[Expr(:(=), n, _filter_value(n, e, caller[n])) for n in used if n in binders]
    :e in binders && push!(bound, Expr(:(=), :e, e))
    body = isempty(bound) ? cond :
        Expr(:let, Expr(:block, bound...), Expr(:let, Expr(:block), cond))
    # The data set is evaluated first, once; then `$expr` and the caller's variables, so a data
    # set that changes them is seen as it leaves them.
    s = gensym(:smld)
    call = :($(GlobalRef(@__MODULE__, :_filter_smld))($s, $e -> $body))
    outer = vcat(Any[Expr(:(=), k, v) for (k, v) in interpolated], reads)
    isempty(outer) || (call = Expr(:let, Expr(:block, outer...), call))
    return esc(Expr(:let, Expr(:(=), s, smld), call))
end

# Throws when an expression whose value is taken as the condition's truth is an assignment: the
# condition itself, the last of a block, a `let` body, the last of a `try`
# or `catch` body (the value of each `return` is checked by `_filter_check_returns`), each operand of `&&`, `||`, `&`, `|`, `!` or `xor` and their broadcast forms
# (`(photons > 0) & (dataset = 1)`), the condition and branches of `if` and `?:`, and, before
# macros expand (`pre`), the argument of `@inbounds`, `@views` or `@fastmath`, whose expansion
# can hide it. An assignment that is an operand of a comparison, `(r = hypot(x, y)) > 2`, or a
# statement of a block is not one.
function _filter_check_value(ex, pre::Bool)
    ex isa Expr || return
    h, args = ex.head, ex.args
    check(a) = _filter_check_value(a, pre)
    if h === :(=)
        throw(ArgumentError(string("@filter: the condition's value `", ex,
            "` is an assignment; write `==` to compare")))
    elseif h === :block
        i = findlast(a -> !(a isa LineNumberNode), args)
        i === nothing || check(args[i])
    elseif h === :let
        check(args[2])
    elseif h === :try
        # with an `else` block, its last is the result when nothing is thrown, not the try body's
        has_else = length(args) >= 5 && args[5] isa Expr
        check(has_else ? args[5] : args[1])
        length(args) >= 3 && check(args[3])
    elseif h in (:&&, :||, :.&&, :.||, :if, :elseif)
        foreach(check, args)
    elseif h === :call && !isempty(args) && args[1] in (:&, :|, :!, :xor, :⊻, :.&, :.|, :.!, :.⊻)
        foreach(check, args[2:end])
    elseif pre && h === :macrocall && _macro_name(args[1]) in _FILTER_WRAPPERS
        check(args[end])
    end
    return
end
# Every `return` in the condition gives its answer, wherever it stands (`photons > 1000 &&
# return dataset = 1`), except inside a function the condition defines.
function _filter_check_returns(ex, pre::Bool)
    ex isa Expr || return
    h, args = ex.head, ex.args
    h in (:quote, :inert, :->, :function) && return
    h === :(=) && _filter_is_signature(args[1]) && return
    h === :return && !isempty(args) && _filter_check_value(args[1], pre)
    # the test of any `if` or `while` is taken as truth too (`if (good = true) ...`)
    h in (:if, :elseif, :while) && !isempty(args) && _filter_check_value(args[1], pre)
    foreach(a -> _filter_check_returns(a, pre), args)
    return
end
# Whether an assignment's left side is a function signature (`f(x) = ...`).
_filter_is_signature(t) = t isa Expr && (t.head === :call ||
    (t.head in (:where, :(::)) && _filter_is_signature(t.args[1])))
_macro_name(m::Symbol) = m
_macro_name(m::GlobalRef) = m.name
_macro_name(m::Expr) = m.head === :. && m.args[end] isa QuoteNode ? m.args[end].value : nothing
_macro_name(m) = nothing
# Base macros whose value is their last argument's.
const _FILTER_WRAPPERS = (Symbol("@inbounds"), Symbol("@views"), Symbol("@fastmath"))

# The first assignment in the condition written through the name `e`, else `nothing`: an
# assignment (plain, compound or broadcast) whose target is an expression that mentions `e`
# anywhere but inside an index (`e.dataset = 1`, `e.v[1] = 0`, `e.photons += 1`, `e.v .= 0`,
# `(e.dataset, t) = (1, 0)`, `(e::T).dataset = 1`, `view(e.v, :) .= 0`,
# `getfield(e, :v)[1] = 0`; not `x[e.i] = 0`, nor `e = c`, `(i, e) = t` or `e::Int = 3`, which
# bind the name), outside
# quoted code and function signatures. Which object `e` names there is not decided by syntax, so
# a name `e` the condition binds itself (a copy, a function's argument) is treated alike: a copy
# to be changed takes another name. It is run on the condition as written (inside macro calls
# too, since an expansion can hide the target: `@views e.v[1] += 1`) and after macros expand (a
# target a macro writes).
function _filter_emitter_write(ex)
    ex isa Expr || return nothing
    h, args = ex.head, ex.args
    h in (:quote, :inert) && return nothing
    if (h === :(=) || _is_op_assign(h)) && !(h === :(=) && _filter_is_signature(args[1])) &&
       _filter_written_through_e(args[1], startswith(String(h), "."))
        return ex
    end
    for a in args
        w = _filter_emitter_write(a)
        w === nothing || return w
    end
    return nothing
end
# Whether an assignment's target `t` writes through `e`. A bare name binds, alone, in a tuple, in
# `(; ...)`, typed (`e::Int`, the name and not its type) or splatted, so `(i, e) = t`,
# `for (i, e) in xs` and `local e::Int = 3` bind `e`; the name `e` itself under a broadcast
# assignment (`dot`) writes into what it names (`e .= 0`). Any other part (a property, an index,
# a call) writes through `e` when it mentions it.
function _filter_written_through_e(t, dot::Bool)
    t === :e && return dot
    t isa Expr || return false
    t.head in (:tuple, :parameters) && return any(a -> _filter_written_through_e(a, dot), t.args)
    t.head in (:(::), :...) && !isempty(t.args) && return _filter_written_through_e(t.args[1], dot)
    return _filter_mentions_e(t)
end
# Whether `x` mentions the name `e`, other than inside an index or quoted code.
function _filter_mentions_e(x)
    x === :e && return true
    x isa Expr || return false
    x.head in (:quote, :inert) && return false
    x.head === :ref && return _filter_mentions_e(x.args[1])
    # an indexing call, as `@view tally[e.dataset, :]` expands: only the indexed object counts
    x.head === :call && length(x.args) >= 2 && _filter_is_index_call(x.args[1]) &&
        return _filter_mentions_e(x.args[2])
    return any(_filter_mentions_e, x.args)
end
_filter_is_index_call(f) = (f isa Symbol ? f : f isa GlobalRef ? f.name : f isa Function ? nameof(f) :
    f isa Expr && f.head === :. && f.args[end] isa QuoteNode ? f.args[end].value : nothing) in
    (:view, :maybeview, :getindex, :dotview)
# Whether `ex` is the call a nested @filter expands to, `_filter_smld(smld, emitter -> condition)`.
_filter_is_smld_call(ex::Expr) = ex.head === :call && length(ex.args) == 3 &&
    ex.args[1] == GlobalRef(@__MODULE__, :_filter_smld)

# A caller name that is not defined where @filter is called.
struct _FilterUndefined end
const _FILTER_UNDEFINED = _FilterUndefined()

# A nested @filter's caller name, as the outer condition defines it: `f()` gives the outer
# emitter's property or the outer caller's value (or `_FILTER_UNDEFINED`), and `d()` whether it
# is defined there; each runs only when the inner emitter lacks that property, and `d` reads no
# property, so an outer property is never read when not needed.
struct _FilterDeferred{F,D}
    f::F
    d::D
end
# The value of a caller name `c` for a read of property `p` the emitter `e` does not list: the
# caller's value when defined, else `getproperty` (a property computed but not listed, or the
# error for a missing one).
@inline _filter_fallback(c, e, p::Symbol) = c === _FILTER_UNDEFINED ? getproperty(e, p) : c
@inline _filter_fallback(c::_FilterDeferred, e, p::Symbol) = _filter_fallback(c.f(), e, p)
# The value a bound name starts with when the emitter does not list it: the caller's, or `nothing`.
@inline _filter_start(c) = c === _FILTER_UNDEFINED ? nothing : c
@inline _filter_start(c::_FilterDeferred) = _filter_start(c.f())
# Whether a caller name is defined.
@inline _filter_defined(c) = c !== _FILTER_UNDEFINED
@inline _filter_defined(c::_FilterDeferred) = c.d()

# Expression heads whose contents are not names of the condition: quoted code and the markers
# that expanded macros leave.
const _FILTER_KEEP_HEADS = (:quote, :inert, :meta, :inbounds, :boundscheck, :loopinfo, :line,
                            :symbolicgoto, :symboliclabel, :islocal, :isglobal, :locals, :generated,
                            :gc_preserve_begin, :gc_preserve_end, :foreigncall, :new, :splatnew,
                            :static_parameter, :copyast, :cfunction)

# A name that can be a variable: not an operator (`+`, `in`, `isa` included), `end`, `begin`, or
# an all-underscore name.
_filter_is_variable(n::Symbol) = !(Base.isoperator(n) || n in (:in, :isa, :end, :begin) ||
                                   all(==('_'), String(n)))

# `x += 1`, `x .= y`: an assignment that also reads the target.
_is_op_assign(h::Symbol) = h !== :(=) && endswith(String(h), "=") &&
    !(h in (:(==), :(!=), :(<=), :(>=), :(===), :(!==)))

# Whether a macro call's name is this package's `@filter`, under any name it was imported as.
function _is_filter_macro(m, mod::Module)
    f = try
        m isa Symbol ? (isdefined(mod, m) ? getfield(mod, m) : nothing) :
        m isa GlobalRef ? getfield(m.mod, m.name) :
        m isa Expr && m.head === :. ? Core.eval(mod, m) : nothing
    catch
        nothing
    end
    return f === getfield(@__MODULE__, Symbol("@filter"))
end

# Each `$expr` outside quotes and nested @filter calls, replaced by a new name bound to it.
function _filter_interpolations!(acc, ex, mod::Module)
    ex isa Expr || return ex
    if ex.head === :$
        v = gensym(:interpolated)
        push!(acc, v => ex.args[1])
        return v
    end
    ex.head in (:quote, :inert) && return ex
    ex.head === :macrocall && _is_filter_macro(ex.args[1], mod) && return ex
    return Expr(ex.head, (_filter_interpolations!(acc, a, mod) for a in ex.args)...)
end

# The names an assignment target, argument list or loop specification binds: `x`, `(a, b)`,
# `(; a, b)`, `x::T` (not `T`), `x = 1`, `xs...`, `outer x`, an argument marked
# `@nospecialize`, a function's name and arguments.
_filter_targets(s::Symbol) = Symbol[s]
function _filter_targets(ex::Expr)
    if ex.head in (:tuple, :parameters, :block)
        return reduce(vcat, (_filter_targets(a) for a in ex.args); init = Symbol[])
    elseif ex.head in (:kw, :..., :(=), :outer, :where) || (ex.head === :(::) && length(ex.args) == 2)
        # (a `where`'s parameters are bound wherever it appears: `_filter_names!`)
        return _filter_targets(ex.args[1])
    elseif ex.head === :meta
        return reduce(vcat, (_filter_targets(a) for a in ex.args[2:end]); init = Symbol[])
    elseif ex.head === :call
        return reduce(vcat, (_filter_targets(a) for a in ex.args); init = Symbol[])
    end
    return Symbol[]
end
_filter_targets(_) = Symbol[]

# The parameters a `where` binds: `T` in `V{T} where T`, `f(x::T) where {T<:Real}` and
# `where {Int <: T <: Real}`.
_filter_where_params(ex::Expr) =
    Symbol[p for p in (_filter_where_param(t) for t in ex.args[2:end]) if p isa Symbol]
_filter_where_param(t) = t isa Expr && t.head in (:<:, :>:) ? t.args[1] :
    t isa Expr && t.head === :comparison && length(t.args) == 5 ? t.args[3] : t

# The names a construct binds for its body that no assignment shows: the arguments of
# `x -> ...`, the `catch` variable, a `let` variable given no value (`_filter_names!` finds the
# targets of `=`, which covers loop, generator and other `let` variables and function definitions).
function _filter_scope_names(ex::Expr)
    h, args = ex.head, ex.args
    h === :-> && return _filter_targets(args[1])
    h === :try && args[2] isa Symbol && return Symbol[args[2]]
    if h === :let
        specs = args[1] isa Expr && args[1].head === :block ? args[1].args : Any[args[1]]
        return Symbol[s for s in specs if s isa Symbol]
    end
    return Symbol[]
end

# Every symbol the condition uses as a name (`names`) and those it binds anywhere (`binders`);
# keyword names, named-tuple entry names, field names, types in `x::T` and `where`, and quoted
# code are not names.
function _filter_names!(names, binders, ex)
    if ex isa Symbol
        push!(names, ex)
        return
    end
    ex isa Expr || return
    h, args = ex.head, ex.args
    h in _FILTER_KEEP_HEADS && return
    if h === :isdefined
        args[1] isa Symbol && push!(names, args[1])
    elseif _filter_is_smld_call(ex)
        # a nested @filter's emitter function binds and reads its own names
        _filter_names!(names, binders, args[2])
    elseif h === :kw
        _filter_names!(names, binders, args[2])
    elseif h === :. && length(args) == 2 && args[2] isa QuoteNode
        _filter_names!(names, binders, args[1])
    elseif h === :(::) || h === :where
        # the type is not a name of the condition; a `where` binds its parameters
        h === :where && union!(binders, _filter_where_params(ex))
        (h === :where || length(args) == 2) && _filter_names!(names, binders, args[1])
    elseif h === :tuple
        for a in args
            # a named-tuple entry (`=`; a `kw` in a tuple is a broadcast call's keyword)
            entry = a isa Expr && a.head === :(=) && a.args[1] isa Symbol
            _filter_names!(names, binders, entry ? a.args[2] : a)
        end
    else
        if h === :(=) || _is_op_assign(h)
            union!(binders, _filter_targets(args[1]))
        elseif h === :local || h === :global
            foreach(a -> union!(binders, _filter_targets(a)), args)
        elseif h === :function
            union!(binders, _filter_targets(args[1]))
        else
            union!(binders, _filter_scope_names(ex))
        end
        foreach(a -> _filter_names!(names, binders, a), args)
    end
    return
end

# Each read of a name in `free` replaced by its lookup, run where it is reached, and
# `@isdefined(name)` by whether the lookup finds it; the positions that `_filter_names!` does
# not count as names are left alone.
function _filter_reads(ex, e::Symbol, free::Set{Symbol}, caller)
    ex isa Symbol && return ex in free ? _filter_lookup(ex, e, caller[ex]) : ex
    ex isa Expr || return ex
    h, args = ex.head, ex.args
    h in _FILTER_KEEP_HEADS && return ex
    rw(a) = _filter_reads(a, e, free, caller)
    if h === :isdefined
        n = args[1]
        return n isa Symbol && n in free ?
            :($(GlobalRef(Base, :hasproperty))($e, $(QuoteNode(n))) ||
              $(GlobalRef(@__MODULE__, :_filter_defined))($(caller[n]))) : ex
    elseif h === :if && _filter_is_caller_read(ex, free)
        # A nested @filter's read of its caller's name (`@isdefined(n) ? n : undefined`, which
        # it makes where it is called): deferred, so this emitter's property is read only when
        # the inner emitter lacks it.
        n, p = args[2], QuoteNode(args[2])
        get = :($(GlobalRef(Base, :getproperty))($e, $p))
        has = :($(GlobalRef(Base, :hasproperty))($e, $p))
        return :($(GlobalRef(@__MODULE__, :_FilterDeferred))(() -> $has ? $get : $(caller[n]),
            () -> $has || $(GlobalRef(@__MODULE__, :_filter_defined))($(caller[n]))))
    elseif _filter_is_smld_call(ex)
        # a nested @filter's emitter function is its own: only its data set is this condition's
        return Expr(:call, args[1], rw(args[2]), args[3])
    elseif h === :kw
        return Expr(:kw, args[1], rw(args[2]))
    elseif h === :. && length(args) == 2 && args[2] isa QuoteNode
        return Expr(:., rw(args[1]), args[2])
    elseif h === :(::)
        return length(args) == 2 ? Expr(:(::), rw(args[1]), args[2]) : ex
    elseif h === :where
        return Expr(:where, rw(args[1]), args[2:end]...)
    elseif h === :tuple
        # a named-tuple entry is `=`; a `kw` in a tuple is a broadcast call's keyword
        entry(a) = a isa Expr && a.head === :(=) && a.args[1] isa Symbol
        # in a named tuple, a bare name is the entry's name too: `(x, y = 1)` is `(x = x, y = 1)`
        named = any(entry, args)
        return Expr(:tuple, (entry(a) ? Expr(a.head, a.args[1], rw(a.args[2])) :
                             named && a isa Symbol && a in free ? Expr(:(=), a, rw(a)) : rw(a)
                             for a in args)...)
    elseif h === :parameters
        # `f(x; lo)` is `f(x; lo = lo)`: keep the keyword's name
        return Expr(:parameters, (a isa Symbol && a in free ? Expr(:kw, a, rw(a)) : rw(a)
                                  for a in args)...)
    else
        return Expr(h, (rw(a) for a in args)...)
    end
end

# A free read: the emitter's property when it has one, else the caller's variable or function
# (`c`, read once where @filter is called) when one is defined, else `getproperty` (a property
# computed but not listed in `propertynames`, or the error for a missing one), evaluated where
# the read is reached.
function _filter_lookup(n::Symbol, e::Symbol, c::Symbol)
    n === :e && return e
    p = QuoteNode(n)
    get = :($(GlobalRef(Base, :getproperty))($e, $p))
    return :($(GlobalRef(Base, :hasproperty))($e, $p) ? $get :
             $(GlobalRef(@__MODULE__, :_filter_fallback))($c, $e, $p))
end

# The value a name the condition binds is given before the condition runs: the emitter's
# property when it has one, else the caller's variable or function when one is defined, else
# `nothing` until the condition binds it.
function _filter_value(n::Symbol, e::Symbol, c::Symbol)
    p = QuoteNode(n)
    get = :($(GlobalRef(Base, :getproperty))($e, $p))
    return :($(GlobalRef(Base, :hasproperty))($e, $p) ? $get :
             $(GlobalRef(@__MODULE__, :_filter_start))($c))
end

# Whether `ex` is the read a nested @filter makes of its caller's name `n` in `free`:
# `@isdefined(n) ? n : _FILTER_UNDEFINED`.
function _filter_is_caller_read(ex::Expr, free)
    length(ex.args) == 3 || return false
    t, n, u = ex.args
    return t isa Expr && t.head === :isdefined && length(t.args) == 1 && t.args[1] isa Symbol &&
        n === t.args[1] && n in free && u == GlobalRef(@__MODULE__, :_FILTER_UNDEFINED)
end

# The `@filter` result: the emitters for which `keep` holds, with the input's camera, frame and
# data-set counts and a copy of its metadata. The mask converts each answer to `Bool`, so a
# condition that gives a number keeps by its truth (1 or 0), never selects by position.
function _filter_smld(smld, keep)
    emitters = smld.emitters
    return typeof(smld)(
        emitters[Bool[keep(x) for x in emitters]],
        smld.camera,
        smld.n_frames,
        smld.n_datasets,
        copy(smld.metadata)
    )
end

"""
    filter_frames(smld, frame::Integer)
    filter_frames(smld, frames::AbstractVector)

Return a new SMLD with the emitters of one frame, or of a set of frames given as a range or a
vector.

Needs emitters with a `frame` field (`Emitter2DFit`, `Emitter3DFit`). `Emitter2D` and
`Emitter3D` have none and throw an error that names the missing field (a `FieldError` from Julia
1.12, an `ErrorException` before). The result's emitters are the input's own objects, as for
[`@filter`](@ref).

# Example
```jldoctest
julia> cam = IdealCamera(64, 64, 0.1);

julia> emitters = [Emitter2DFit{Float64}(1.0, 1.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0; frame=f)
                   for f in 1:5];

julia> smld = BasicSMLD(emitters, cam, 5, 1);

julia> length(filter_frames(smld, 3)), length(filter_frames(smld, 2:4)), length(filter_frames(smld, [1, 5]))
(1, 3, 2)
```
"""
function filter_frames(smld::AbstractSMLD, frame::Integer)
    keep = [e.frame == frame for e in smld.emitters]
    return typeof(smld)(
        smld.emitters[keep],
        smld.camera,
        smld.n_frames,
        smld.n_datasets,
        copy(smld.metadata)
    )
end

function filter_frames(smld::AbstractSMLD, frames::Union{AbstractVector,AbstractRange})
    frame_set = Set(frames)  # Convert to Set for O(1) lookup
    keep = [e.frame ∈ frame_set for e in smld.emitters]
    return typeof(smld)(
        smld.emitters[keep],
        smld.camera,
        smld.n_frames,
        smld.n_datasets,
        copy(smld.metadata)
    )
end

# The (min, max) bounds of one side of a region: a tuple, a vector or a range.
_roi_bounds(b) = extrema(b)
# Whole numbers in steps of 1 (`0:2`, `0:1:2`, `2:-1:0`) always end at the number written. Any
# other range may have lost its stop (0.0:0.3:1.0 ends at 0.9), and the shortened range is the
# same value as one written to end there, so every such range warns.
function _roi_bounds(r::AbstractRange)
    lo, hi = extrema(r)
    r isa AbstractRange{<:Integer} && isone(abs(step(r))) && return lo, hi
    @warn "filter_roi takes the range $r as the bounds $lo to $hi: a range stops at its " *
          "last whole step, which can fall short of the number written. Pass the bounds as " *
          "a tuple (min, max)." maxlog = 1
    return lo, hi
end

"""
    filter_roi(smld, x_range, y_range)
    filter_roi(smld, x_range, y_range, z_range)

Return a new SMLD with the emitters inside a rectangle (2D) or a box (3D).

# Arguments
- `x_range`, `y_range`, `z_range`: the bounds in µm, inclusive, each a tuple `(min, max)` or a
  range. A range's smallest and largest elements are the bounds. A range stops at its last
  whole step, so `0.0:0.3:1.0` stops at 0.9, and the shortened range cannot be told from one
  written to stop there; any range other than whole numbers in steps of 1 (`0:2`, `0:1:2`)
  therefore logs a warning, once per logger (once per Julia session with the default logger).
  Pass a tuple.

# Notes
The emitters' dimension ([`emitter_ndims`](@ref)) picks the form: the 2D form needs dimension 2
and the 3D form dimension 3, for SMLMCore's emitter types and for emitter types from other
packages alike. Empty data whose dimension is `nothing` give an empty result from either form.
Otherwise an `ErrorException` is thrown: "2D ROI cannot be applied to 3D emitter type" (or its
3D counterpart) for data of the other dimension, and "2D ROI cannot be applied to mixed 2D/3D
emitters" (or its 3D counterpart) for mixed data. The result's emitters are the input's own
objects, as for [`@filter`](@ref).

# Example
```jldoctest
julia> cam = IdealCamera(64, 64, 0.1);

julia> smld = BasicSMLD([Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0)], cam, 1, 1);

julia> length(filter_roi(smld, (0.0, 2.0), (1.0, 3.0)))
1

julia> length(filter_roi(smld, (1.5, 2.0), (1.0, 3.0)))
0
```
"""
function filter_roi(smld::AbstractSMLD, x_range, y_range)
    x_min, x_max = _roi_bounds(x_range)
    y_min, y_max = _roi_bounds(y_range)

    d = emitter_ndims(smld.emitters)
    if d == 2 || (d === nothing && isempty(smld.emitters))
        keep = [x_min ≤ e.x ≤ x_max && y_min ≤ e.y ≤ y_max for e in smld.emitters]
        return typeof(smld)(
            smld.emitters[keep],
            smld.camera,
            smld.n_frames,
            smld.n_datasets,
            copy(smld.metadata)
        )
    elseif d === nothing
        error("2D ROI cannot be applied to mixed 2D/3D emitters")
    else
        error("2D ROI cannot be applied to 3D emitter type")
    end
end

function filter_roi(smld::AbstractSMLD, x_range, y_range, z_range)
    x_min, x_max = _roi_bounds(x_range)
    y_min, y_max = _roi_bounds(y_range)
    z_min, z_max = _roi_bounds(z_range)
    
    d = emitter_ndims(smld.emitters)
    if d == 3 || (d === nothing && isempty(smld.emitters))
        keep = [x_min ≤ e.x ≤ x_max && 
                y_min ≤ e.y ≤ y_max && 
                z_min ≤ e.z ≤ z_max for e in smld.emitters]
        return typeof(smld)(
            smld.emitters[keep],
            smld.camera,
            smld.n_frames,
            smld.n_datasets,
            copy(smld.metadata)
        )
    elseif d === nothing
        error("3D ROI cannot be applied to mixed 2D/3D emitters")
    else
        error("3D ROI cannot be applied to 2D emitter type")
    end
end