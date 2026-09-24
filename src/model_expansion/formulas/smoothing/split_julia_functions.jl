#=
Generates the files in `julia_functions/` from the original (machine-generated) files in
`archive/julia_functions_original/`. This script is NOT included by the package; run it with

	julia split_julia_functions.jl

whenever the files in `archive/julia_functions_original/` change.

Why: each original file is a single enormous expression (up to ~110,000 AST nodes), which
takes Julia up to ~25 seconds per function to compile on first use (~100 seconds total).
Compile time grows faster than linearly in function size, so we split each function into
many small helper functions, which compile much faster in total.

What changes (and what does not): a subexpression is moved, unchanged, into a helper
function `<name>_part<k>(t, t1, t2, eps)` and replaced by a call to that helper. Only
*values* are moved (terms of arithmetic operations and branch values of `if`s), never
conditions, so every floating-point operation, its order, and the branches taken are exactly
the same as in the original expression. Results are therefore bit-for-bit identical.

`test/test_smoothing_split.jl` checks this (1) symbolically, by re-inlining every helper and
checking that the result is identical to the original expression, and (2) numerically, by
checking that the new and original functions return identical values.
=#

const SMOOTHING_DIR = @__DIR__
const ORIGINAL_DIR = joinpath(SMOOTHING_DIR, "archive", "julia_functions_original")
const SPLIT_DIR = joinpath(SMOOTHING_DIR, "julia_functions")

# Maximum number of AST nodes per generated function
const MAX_NODES = 10000

# Arguments that every helper function takes
const HELPER_ARGS = (:t, :t1, :t2, :eps)


nodecount(ex) = ex isa Expr ? 1 + sum(nodecount, ex.args; init=0) : 1

"""
Replaces every `x ^ y` with `noinline_pow(x, y)` (defined in `smooth_sens_var.jl`), which
calls exactly the same `^(::Float64, ::Float64)` method but is not inlined. Base's `^` is
marked `@inline`, so otherwise each of the ~26,000 powers in these files would paste a
full copy of the power routine into the surrounding function, which dominates compile time.
"""
function noinline_powers(ex)
	ex isa Expr || return ex
	args = map(noinline_powers, ex.args)
	if ex.head == :call && args[1] === :^
		(args[3] isa Integer) && error("Integer literal exponents are lowered differently and should not be replaced")
		return Expr(:call, :noinline_pow, args[2:end]...)
	end
	return Expr(ex.head, args...)
end

"""
Indices of `ex.args` that are values (as opposed to conditions, function names, etc.) and
can therefore be moved into a helper function without changing the evaluation order.
"""
function value_arg_indices(ex::Expr)
	ex.head == :call && return 2:length(ex.args)		# args[1] is the function
	ex.head == :if && return 2:length(ex.args)			# args[1] is the condition
	ex.head == :block && return length(ex.args):length(ex.args)	# only the block's value
	return 1:0
end

symbols(ex, acc=Set{Symbol}()) = (ex isa Symbol ? push!(acc, ex) : ex isa Expr && foreach(a -> symbols(a, acc), ex.args); acc)

"""
Moves subexpressions of `ex` into helper functions (appended to `helpers` as
`name => expression` pairs) until no function has more than `MAX_NODES` nodes.
"""
function split_expr(ex, fname::Symbol, helpers::Vector{Pair{Symbol, Any}})
	ex isa Expr || return ex
	ex = Expr(ex.head, [split_expr(a, fname, helpers) for a in ex.args]...)

	while nodecount(ex) > MAX_NODES
		# `ismajor` is not a helper argument, so expressions using it stay where they are
		idxs = [i for i in value_arg_indices(ex) if ex.args[i] isa Expr && !(:ismajor in symbols(ex.args[i]))]
		isempty(idxs) && break
		i = idxs[argmax(nodecount(ex.args[i]) for i in idxs)]
		nodecount(ex.args[i]) < 10 && break

		# For `if` branches, move the branch's value rather than the `begin ... end` block around it
		parent, j = ex, i
		if ex.args[i].head == :block && length(ex.args[i].args) == 1
			parent, j = ex.args[i], 1
		end

		name = Symbol(fname, "_part", length(helpers) + 1)
		push!(helpers, name => parent.args[j])
		parent.args[j] = Expr(:call, name, HELPER_ARGS...)
	end
	return ex
end

"""
Kinds of expressions in these files, and which of their arguments are always evaluated
when the expression is evaluated (the others are evaluated conditionally: the branches of
an `if`, the right-hand side of `&&` / `||`, and the second comparison of `a < b < c`).
"""
function always_evaluated(ex::Expr)
	ex.head in (:call, :block, :return) && return eachindex(ex.args)
	ex.head in (:if, :&&, :||) && return 1:1
	ex.head == :comparison && return 1:3
	error("Unexpected expression kind `$(ex.head)`")
end

"""
Calls that are worth computing only once, and that can never throw an error, so they can
safely be computed earlier than in the original expression: powers of the constant e
(which are ~95% of all powers in these files) and hyperbolic functions.
"""
is_cse_candidate(ex) = ex isa Expr && ex.head == :call && (
	(ex.args[1] === :noinline_pow && ex.args[2] == :(exp(1))) ||
	ex.args[1] in (:sinh, :cosh, :tanh, :coth, :csch, :sech)
)

function count_cse_candidates!(counts::Dict{Any, Int}, ex, always_only::Bool)
	ex isa Expr || return counts
	is_cse_candidate(ex) && (counts[ex] = get(counts, ex, 0) + 1)
	for i in (always_only ? always_evaluated(ex) : eachindex(ex.args))
		count_cse_candidates!(counts, ex.args[i], always_only)
	end
	return counts
end

substitute(ex, subs::Dict) =
	haskey(subs, ex) ? subs[ex] : ex isa Expr ? Expr(ex.head, [substitute(a, subs) for a in ex.args]...) : ex

"""
Common subexpression elimination. Every candidate call (see `is_cse_candidate`) that is
always evaluated by `ex` and appears more than once in `ex` is computed once, up front, in
a `let` block (e.g. `let c1 = noinline_pow(exp(1), t2); ... end`), and every occurrence is
replaced by that variable. The same is then done within each conditionally evaluated part of
`ex`. This never computes anything that the original expression would not have computed, and
the same function applied to the same arguments gives bit-for-bit the same result.
"""
function cse(ex, counter::Ref{Int})
	ex isa Expr || return ex
	always = count_cse_candidates!(Dict{Any, Int}(), ex, true)
	anywhere = count_cse_candidates!(Dict{Any, Int}(), ex, false)
	hoisted = sort([c for c in keys(always) if anywhere[c] >= 2]; by=c -> (nodecount(c), string(c)))

	bindings = Expr[]
	subs = Dict{Any, Symbol}()
	for c in hoisted	# sorted smallest first, so inner calls are replaced in the outer ones
		v = Symbol("c", counter[] += 1)
		push!(bindings, Expr(:(=), v, substitute(c, subs)))
		subs[c] = v
	end
	ex = cse_conditional_parts(substitute(ex, subs), counter)
	return isempty(bindings) ? ex : Expr(:let, Expr(:block, bindings...), Expr(:block, ex))
end

function cse_conditional_parts(ex, counter::Ref{Int})
	ex isa Expr || return ex
	always = always_evaluated(ex)
	return Expr(ex.head, [i in always ? cse_conditional_parts(a, counter) : cse(a, counter) for (i, a) in enumerate(ex.args)]...)
end

"""
Reads the single function definition in `path`, with line numbers removed.
"""
function read_function(path::String)::Expr
	exs = filter(a -> a isa Expr, Meta.parseall(read(path, String)).args)
	length(exs) == 1 || error("Expected exactly 1 expression in $path, found $(length(exs)).")
	return Base.remove_linenums!(only(exs))
end

helper_definition(name::Symbol, body) =
	Expr(:function, Expr(:call, name, [:($a::Float64) for a in HELPER_ARGS]...), Expr(:block, Expr(:return, body)))

function split_file(original_path::String, split_path::String)
	fdef = read_function(original_path)
	fdef.head == :function || error("Expected a function definition in $original_path")
	fname = fdef.args[1].args[1]::Symbol

	helpers = Pair{Symbol, Any}[]
	newbody = split_expr(noinline_powers(fdef.args[2]), fname, helpers)

	open(split_path, "w") do io
		println(io, "# GENERATED FILE, DO NOT EDIT BY HAND.")
		println(io, "# Generated by `../split_julia_functions.jl` from `../archive/julia_functions_original/$(basename(original_path))`,")
		println(io, "# which is the original expression. See `../split_julia_functions.jl` for details.")
		println(io)
		println(io, Expr(:function, fdef.args[1], cse(newbody, Ref(0))))
		for (name, body) in helpers
			println(io)
			println(io, helper_definition(name, cse(body, Ref(0))))
		end
	end
	return length(helpers)
end

if abspath(PROGRAM_FILE) == @__FILE__
	for file in readdir(ORIGINAL_DIR)
		endswith(file, ".jl") || continue
		nhelpers = split_file(joinpath(ORIGINAL_DIR, file), joinpath(SPLIT_DIR, file))
		println("$file: split into 1 + $nhelpers functions")
	end
end
