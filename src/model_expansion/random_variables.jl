
rE(λ::Real) = rand(Exponential(1.0 / λ))
function rB(λ::Real, B::Real)::Float64	# Exponential(λ) bound to [0, B]
	B == 0.0 && return 0.0
	r = rand()
	return -1/λ * log(1-r*(1-exp(-λ*B)))
end


function rB31t(t2::Float64)
	c1, c2 = rB(3.0, t2), rB(1.0, t2)
	while c1 + c2 > t2
		c1, c2 = rB(3.0, t2), rB(1.0, t2)
	end
	return c2
end

