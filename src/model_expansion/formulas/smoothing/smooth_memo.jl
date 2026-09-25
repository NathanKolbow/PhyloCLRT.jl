
@noinline noinline_pow(x::Float64, y::Float64) = x ^ y


"""
Stores the values of subexpressions of the smoothed densities in `julia_functions/` so that
they are only computed once for any given set of arguments. Values that depend on `t` are
reused while `t`, `t1`, `t2` and `eps` are unchanged, and values that only depend on `t1`,
`t2` and `eps` are reused while those are unchanged.
"""
mutable struct SmoothMemo
	values::Vector{Float64}
	stamps::Vector{UInt64}
	stamp::UInt64
	paramstamp::UInt64
	tstamp::UInt64
	t::Float64
	t1::Float64
	t2::Float64
	eps::Float64
end
SmoothMemo() = SmoothMemo(zeros(SMOOTH_MEMO_SLOTS), zeros(UInt64, SMOOTH_MEMO_SLOTS), 1, 1, 1, NaN, NaN, NaN, NaN)

const SMOOTH_MEMOS_PER_THREAD = 8
const SMOOTH_MEMOS = Vector{Vector{SmoothMemo}}()

function init_smooth_memos()
	empty!(SMOOTH_MEMOS)
	for _ = 1:Threads.maxthreadid()
		push!(SMOOTH_MEMOS, [SmoothMemo() for _ = 1:SMOOTH_MEMOS_PER_THREAD])
	end
end

function setinputs!(memo::SmoothMemo, t::Float64, t1::Float64, t2::Float64, eps::Float64)
	if !(t1 === memo.t1 && t2 === memo.t2 && eps === memo.eps)
		memo.stamp += 1
		memo.paramstamp = memo.stamp
		memo.tstamp = memo.stamp
		memo.t, memo.t1, memo.t2, memo.eps = t, t1, t2, eps
	elseif !(t === memo.t)
		memo.stamp += 1
		memo.tstamp = memo.stamp
		memo.t = t
	end
end

"""
Returns this thread's most recently used `SmoothMemo` for `t1`, `t2` and `eps`, or
otherwise its least recently used `SmoothMemo`, with its inputs set to `t`, `t1`, `t2` and `eps`.
"""
function getmemo(t::Float64, t1::Float64, t2::Float64, eps::Float64)::SmoothMemo
	if Threads.threadid() > length(SMOOTH_MEMOS)
		memo = SmoothMemo()
		setinputs!(memo, t, t1, t2, eps)
		return memo
	end

	memos = SMOOTH_MEMOS[Threads.threadid()]
	i = findfirst(m -> m.t1 === t1 && m.t2 === t2 && m.eps === eps, memos)
	i = isnothing(i) ? length(memos) : i
	memo = memos[i]
	for j = i:-1:2
		memos[j] = memos[j-1]
	end
	memos[1] = memo

	setinputs!(memo, t, t1, t2, eps)
	return memo
end

@inline currentstamp(memo::SmoothMemo, dependson::Symbol) = dependson === :t ? memo.tstamp : memo.paramstamp
@inline hasvalue(memo::SmoothMemo, i::Int, dependson::Symbol) = memo.stamps[i] == currentstamp(memo, dependson)
@inline function setvalue!(memo::SmoothMemo, i::Int, dependson::Symbol, value::Float64)
	memo.values[i] = value
	memo.stamps[i] = currentstamp(memo, dependson)
	return value
end
