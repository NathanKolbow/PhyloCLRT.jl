
function fT(t::Float64, t1::Float64, t2::Float64)::Float64
	(t1 == 0.0 || t2 == 0.0) && return 0.0	# can't coalesce in time 0

	m = min(t1, t2)
	M = max(t1, t2)
	c = (1-exp(-m))*(1-exp(-M))
    if t > m + M
        return 2*exp(-m - M - t/2)*(-1 + exp(3m/2))*(-1 + exp(3M/2))/(9c)
	elseif t >= m && t <= M
        return exp(-m - M - t/2)*(2 - 2*exp(3m/2) + 3*exp(3t/2)*m)/(9c)
    elseif t >= M && t <= m + M
        return exp(-m - M - t/2)*(2 - 2*exp(3m/2) - 2*exp(3M/2) + 2*exp(3t/2) +
               3*exp(3t/2)*m + 3*exp(3t/2)*M - 3*exp(3t/2)*t)/(9c)
    elseif t >= 0 && t <= m
        return exp(-m - M - t/2)*(2 - 2*exp(3t/2) + 3*exp(3t/2)*t)/(9c)
    else
        return 0.0
    end
end

function fZ(z::Float64, t::Float64)::Float64
	return if z < 0 || t == 0.0
		0.0
	elseif z <= t
		3exp(-t)/(4*(1-exp(-t)))*(exp(z)-exp(-3z))
	else
		3exp(-t)/(4*(1-exp(-t)))*(exp(4t-3z)-exp(-3z))
	end
end

function fZ2E1(z::Float64, t::Float64)::Float64
	return if z < 0 || t == 0.0
		0.0
	elseif z <= t
		exp(-3z)*(3-8exp(5z/2)+5exp(4z)) / (20*(-1+exp(t)))
	else
		exp(-3z)*((8exp(5z/2)*(-1+exp(3t/2))/(exp(t)-1)) - 3*(1+exp(t))*((1+exp(2t)))) / 20
	end
end

function fE32E1(t::Float64)::Float64
	return if t < 0
		0.0
	else
		3/5 * exp(-3t) * (-1 + exp(5t/2))
	end
end

function fE3(t::Float64)::Float64
	return if t < 0
		0.0
	else
		3 * exp(-3t)
	end
end


function fT_3to1(t::Float64, t2::Float64)::Float64
	return if t < 0 || t > t2 || t2 == 0.0
		0.0
	else
		(exp(-t) - exp(2t-3t2)) / (1 + exp(-3t2)/2 - 3/2*exp(-t2))
	end
end


function fZplust2(z::Float64, t1::Float64, t2::Float64)::Float64
	return if t1 == 0.0
		0.0
	elseif t2 <= z <= t1 + t2
		3exp(-t1)*(-exp(-3*(z-t2))+exp(-t2+z))/(4*(1-exp(-t1)))
	elseif z > t1 + t2
		3exp(-t1)*(-exp(-3*(-t2+z))+exp(4t1-3*(z-t2)))/(4*(1-exp(-t1)))
	else
		0.0
	end
end


function fZ2E1plust2(z::Float64, t1::Float64, t2::Float64)::Float64
	return if t1 == 0.0
		0.0
	elseif t2 <= z <= t1 + t2
		exp(-3*(z-t2))*(3-8*exp(5/2*(z-t2))+5*exp(4*(z-t2))) / (20*(exp(t1)-1))
	elseif z > t1 + t2
		return exp(-3*(z-t2))*(8*exp(5/2*(z-t2))*(-1+exp(3t1/2))/(exp(t1)-1)-3*(1+exp(t1))*(1+exp(2t1)))/20
	else
		0.0
	end
end


function fZrooted(z::Float64, t2::Float64)::Float64
	return if z < 0 || t2 == 0.0
		0.0
	elseif z > t2
		3/5*exp(-3z)*(-1+exp(5t2))*(-1+coth(t2))
	else
		3/5*exp(-3z)*(-1+exp(5z))*(-1+coth(t2))
	end
end


function fZrooted2E1(z::Float64, t2::Float64)::Float64
	return if z < 0.0 || t2 == 0.0
		0.0
	elseif z <= t2
		3/25*exp(-3z)*(-1+exp(5z/2))^2 * (-1+coth(t2))
	else
		-3/25*exp(-3z)*(-1+exp(5t2/2))*(1+exp(5t2/2)-2exp(5z/2))*(-1+coth(t2))
	end
end


function fA(t::Float64, t1::Float64, t2::Float64)::Float64
	return if t <= 0 || t > t1+t2
		0.0
	elseif t <= t1 && t <= t2
		exp(t2)*sinh(t) / ((-1+exp(t1))*(-1+exp(t2)))
	elseif t <= t1 && t > t2
		-(exp(t) + exp(-t2+t)) / (2-2exp(t1))
	elseif t > t1 && t <= t2
		exp(t2-t)*(1+exp(t1))/(2*(-1+exp(t2)))
	else
		exp(t1)*sinh(t1+t2-t)/((-1+exp(t1))*(-1+exp(t2)))
	end
end

function fT_ab_cd(t::Float64, t1::Float64, t2::Float64)::Float64
	return (1-exp(-t1))*(1-exp(-t2)) * fT(t, t1, t2) +
		(1-exp(-t1))*exp(-t2)*2/3 * fZ(t, t1) +
		(1-exp(-t1))*exp(-t2)*1/3 * fZ2E1(t, t1) +
		exp(-t1)*(1-exp(-t2))*2/3 * fZ(t, t2) +
		exp(-t1)*(1-exp(-t2))*1/3 * fZ2E1(t, t2) +
		exp(-t1-t2)*2/3 * fE3(t) +
		exp(-t1-t2)*1/3 * fE32E1(t)
end

function fT_ab_c_d(t::Float64, t1::Float64, t2::Float64)::Float64
	return (1-exp(-t1))*(1-exp(-t2)) * fA(t, t1, t2) +
		(1-exp(-t1))*exp(-t2)*2/3 * fZplust2(t, t1, t2) +
		(1-exp(-t1))*exp(-t2)*1/3 * fZ2E1plust2(t, t1, t2) +
		exp(-t1)*exp(-3t2)*2/3 * fE3(t) +
		exp(-t1)*exp(-3t2)*1/3 * fE32E1(t) +
		exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*2/3 * fZrooted(t, t2) +
		exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*1/3 * fZrooted2E1(t, t2) +
		exp(-t1)*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * fT_3to1(t, t2)
end


"""
This is the joint density of f_{T,Q} where the dependence on Q is
simplified down to whether Q is the major quartet in the parental
tree or not (hence the argument being `ismajor`).
"""
function f_ab_cd(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	if ismajor
		num = (1-exp(-t1))*(1-exp(-t2)) * fT(t, t1, t2) +
			(1-exp(-t1))*exp(-t2)*2/3 * fZ(t, t1) +
			(1-exp(-t1))*exp(-t2)*1/3 * fZ2E1(t, t1) +
			exp(-t1)*(1-exp(-t2))*2/3 * fZ(t, t2) +
			exp(-t1)*(1-exp(-t2))*1/3 * fZ2E1(t, t2) +
			1/3 * exp(-t1-t2)*2/3 * fE3(t) +	# 1/3 added to these
			1/3 * exp(-t1-t2)*1/3 * fE32E1(t)	# 1/3 added to these
		return num
	else	# ac|bd and ad|bc are equivalent dist'ns
		return 1/3*exp(-t1-t2) * (2/3 * fE3(t) + 1/3 * fE32E1(t))
	end
end


"""
This is the joint density of f_{T,Q} where the dependence on Q is
simplified down to whether Q is the major quartet in the parental
tree or not (hence the argument being `ismajor`).
"""
function f_ab_c_d(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	if ismajor
		num = (1-exp(-t1))*(1-exp(-t2)) * fA(t, t1, t2) +
			(1-exp(-t1))*exp(-t2)*2/3 * fZplust2(t, t1, t2) +
			(1-exp(-t1))*exp(-t2)*1/3 * fZ2E1plust2(t, t1, t2) +
			1/3 * exp(-t1)*exp(-3t2)*2/3 * fE3(t) +								# 1/3 added to these
			1/3 * exp(-t1)*exp(-3t2)*1/3 * fE32E1(t) +							# 1/3 added to these
			1/3 * exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*2/3 * fZrooted(t, t2) +		# 1/3 added to these
			1/3 * exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*1/3 * fZrooted2E1(t, t2) +	# 1/3 added to these
			1/3 * exp(-t1)*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * fT_3to1(t, t2)		# 1/3 added to these
		return num
	else	# ac|bd and ad|bc are equivalent dist'ns
		num = 1/3 * exp(-t1)*exp(-3t2)*2/3 * fE3(t) +							# 1/3 added to these
			1/3 * exp(-t1)*exp(-3t2)*1/3 * fE32E1(t) +							# 1/3 added to these
			1/3 * exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*2/3 * fZrooted(t, t2) +		# 1/3 added to these
			1/3 * exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*1/3 * fZrooted2E1(t, t2) +	# 1/3 added to these
			1/3 * exp(-t1)*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * fT_3to1(t, t2)		# 1/3 added to these
		return num
	end
end


"""
This is the density of f_T|Q where the dependence on Q is
simplified down to whether Q is the major quartet in the parental
tree or not (hence the argument being `ismajor`).
"""
function fTQ_ab_cd(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	return f_ab_cd(ismajor, t, t1, t2) / (ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2))
end


"""
This is the density of f_T|Q
"""
function fTQ_ab_c_d(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	return f_ab_c_d(ismajor, t, t1, t2) / (ismajor ? 1-2/3*exp(-t1) : 1/3*exp(-t1))
end



