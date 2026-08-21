
function cdf_fT(t::Float64, m::Float64, M::Float64)::Float64
	return if 0 <= t <= m
		cdf_fT1(t, m, M)
	elseif t <= M
		cdf_fT1(m, m, M) + cdf_fT2(t, m, M)
	elseif t <= m + M
		cdf_fT1(m, m, M) + cdf_fT2(M, m, M) + cdf_fT3(t, m, M)
	elseif t > m + M
		cdf_fT1(m, m, M) + cdf_fT2(M, m, M) + cdf_fT3(m + M, m, M) + cdf_fT4(t, m, M)
	else
		0.0
	end
end
function cdf_fT1(x::Float64, m::Float64, M::Float64)::Float64
	E = exp(1.0)
	return (9 - 4E^(-x/2) + E^x * (-5 + 3x))/(9 * (-1 + E^m) * (-1 + E^M))
end
function cdf_fT2(x::Float64, m::Float64, M::Float64)::Float64
	E = exp(1.0)
	return (4E^(-m/2) + 4E^((3m)/2 - x/2) - 4E^(-x/2) + 3E^x * m -  E^m * (4 + 3m)) / (9 * (-1 + E^m) * (-1 + E^M))
end
function cdf_fT3(x::Float64, m::Float64, M::Float64)::Float64
	E = exp(1.0)
	return (4E^(-x/2) * (-1+E^(3m/2)+E^(3M/2))+E^(-M/2) * (4-4E^(3m/2)-3E^(3M/2) * (3+m))+E^x * (5+3m+3M-3x))/(9 * (-1+E^m) * (-1+E^M))
end
function cdf_fT4(x::Float64, m::Float64, M::Float64)::Float64
	E = exp(1.0)
	return -(2/9) * E^(-x/4) * (1 + 2cosh(m/2)) * (1 + 2cosh(M/2)) * sech(m/4) * sech(M/4) * sinh(1/4* (m + M - x))
end

function cdf_fZ(x::Float64, t::Float64)::Float64
	return if 0 <= x <= t
		return cdf_fZ1(x, t)
	elseif x > t
		cdf_fZ1(t, t) + cdf_fZ2(x, t)
	else
		0.0
	end
end
function cdf_fZ1(x::Float64, t::Float64)::Float64
	E = exp(1.0)
	return -((-4 + E^(-3x) + 3E^x)/(4 - 4E^t))
end
function cdf_fZ2(x::Float64, t::Float64)::Float64
	E = exp(1.0)
	return 1/4*(1 + E^t)*(1 + E^(2t))*(E^(-3t) - E^(-3x))
end

function cdf_fZ2E1(x::Float64, t::Float64)::Float64
	return if 0 <= x <= t
		cdf_fZ2E11(x, t)
	elseif x > t
		cdf_fZ2E11(t, t) + cdf_fZ2E12(x, t)
	else
		0.0
	end
end
function cdf_fZ2E11(x::Float64, t::Float64)::Float64
	E = exp(1.0)
	return (20+E^(-3x)-16E^(-x/2)-5E^x)/(20-20E^t)
end
function cdf_fZ2E12(x::Float64, t::Float64)::Float64
	E = exp(1.0)
	return 1/20*((8*(-1 + E^(3t/2))*(2E^(-t/2) - 2E^(-x/2)))/(-1 + E^t) + E^(-3*(t + x))*(1 + E^t)*(1 + E^(2t))*(E^(3t) - E^(3x)))
end

function cdf_fE32E1(x::Float64)::Float64
	E = exp(1.0)
	return 1/5*(5 + E^(-3x) - 6E^(-x/2))
end

function cdf_fE3(x::Float64)::Float64
	E = exp(1.0)
	return 1 - E^(-3x)
end

function cdf_fT_3to1(x::Float64, t2::Float64)::Float64
	E = exp(1.0)
	return if 0 <= x <= t2
		(2E^(3t2-x)*(-1+E^x)-2E^x * sinh(x))/((-1+E^t2)^2 * (1+2E^t2))
	elseif x > t2
		1.0
	else
		0.0
	end
end

function cdf_fZplust2(x::Float64, t1::Float64, t2::Float64)::Float64
	return if x < t2
		0.0
	elseif t2 <= x <= t1 + t2
		cdf_fZplust21(x, t1, t2)
	else
		cdf_fZplust21(t1+t2, t1, t2) + cdf_fZplust22(x, t1, t2)
	end
end
function cdf_fZplust21(x::Float64, t1::Float64, t2::Float64)::Float64
	E = exp(1.0)
	return -((-4+E^(3t2-3x)+3E^(-t2+x))/(4-4E^t1))
end
function cdf_fZplust22(x::Float64, t1::Float64, t2::Float64)::Float64
	E = exp(1.0)
	return 1/4*(1+E^t1)*(1+E^(2t1))*(E^(-3t1)-E^(3t2-3x))
end

function cdf_fZ2E1plust2(x::Float64, t1::Float64, t2::Float64)::Float64
	return if x <= t2
		0.0
	elseif t2 < x <= t1 + t2
		cdf_fZ2E1plust21(x, t1, t2)
	else
		return cdf_fZ2E1plust21(t1+t2, t1, t2) + cdf_fZ2E1plust22(x, t1, t2)
	end
end
function cdf_fZ2E1plust21(x::Float64, t1::Float64, t2::Float64)::Float64
	E = exp(1.0)
	return -((20+E^(3t2-3x)-16E^((t2-x)/2)-5E^(-t2+x))/(20*(-1+E^t1)))
end
function cdf_fZ2E1plust22(x::Float64, t1::Float64, t2::Float64)::Float64
	E = exp(1.0)
	return 1/5*(-4E^((t2-x)/4)*(1+2cosh(t1/2))*sech(t1/4)*sinh(1/4*(t1+t2-x))+2E^((3*(t2-x))/2)*cosh(t1/2)*cosh(t1)*sinh(3/2*(t1+t2-x)))
end

function cdf_fZrooted(x::Float64, t::Float64)::Float64
	return if x < t
		0.0
	elseif 0 <= x <= t
		cdf_fZrooted1(x, t)
	else
		cdf_fZrooted1(t, t) + cdf_fZrooted2(x, t)
	end
end
function cdf_fZrooted1(x::Float64, t2::Float64)::Float64
	E = exp(1.0)
	return 3/5*(-1 + coth(t2))*(1/3*(-1 + E^(-3x)) + E^x * sinh(x))
end
function cdf_fZrooted2(x::Float64, t2::Float64)::Float64
	E = exp(1.0)
	return 1/5*(-1 + E^(5t2))*(E^(-3t2) - E^(-3x))*(-1 + coth(t2))
end

function cdf_fZrooted2E1(x::Float64, t::Float64)::Float64
	return if 0 <= x <= t
		cdf_fZrooted2E11(x, t)
	elseif x > t
		cdf_fZrooted2E11(t, t) + cdf_fZrooted2E12(x, t)
	else
		return 0.0
	end
end
function cdf_fZrooted2E11(x::Float64, t2::Float64)::Float64
	E = exp(1.0)
	return 3/25*(-1 + coth(t2))*(-(11/3) - E^(-3x)/3 + 4E^(-x/2) + E^x * sinh(x))
end
function cdf_fZrooted2E12(x::Float64, t2::Float64)::Float64
	E = exp(1.0)
	return 1/25*E^(-3*(t2 + x))*(-1 + E^(5t2/2))*(E^(3t2) + E^(11t2/2) - 12E^(3t2 + (5x)/2) + E^(3x)*(-1 + 11E^(5t2/2)))*(-1 + coth(t2))
end

function cdf_fA(x::Float64, t1::Float64, t2::Float64)::Float64
	E = exp(1.0)
	return if t1 > 0 && t1 + t2 < x && t2 > 0
		1.0
	elseif t1 + t2 >= x && t1 <= 0 && x > 0
		(E^(t2 - x)*(1 + E^t1)*(-1 + E^x))/(2*(-1 + E^t2))
	elseif t2 <= 0 && x > 0 && x <= t1 + t2
		(E^-t2 * (1 + E^t2)*(-1 + E^x))/(2*(-1 + E^t1))
	elseif t1 < x && t1 > 0 && x <= t2
		-((E^(t2 - x)*(1 + E^t1 - 2E^x))/(2*(-1 + E^t2)))
	elseif t2 > 0 && x <= t1 && t2 < x
		-((-2 + E^x + E^(-t2 + x))/(2 - 2E^t1))
	elseif t1 == t2 && t2 < x && t1 + t2 >= x
		(1 - 2cosh(t2) + cosh(2t2 - x))/(2 - 2cosh(t2))
	elseif x > 0 && x <= t1 && x <= t2
		(E^t2 * (-1 + cosh(x)))/((-1 + E^t1)*(-1 + E^t2))
	elseif t1 + t2 >= x && t1 < x && t2 < x && t1 != t2
		-((-2 + E^(2t1 + t2 - x) + E^(-t2 + x) - 2E^t2 * (-1 + E^t1))/(2*(-1 + E^t1)*(-1 + E^t2)))
	elseif t2 <= 0 && t1 + t2 < x && t1 + t2 > 0
		cosh(t2/2)*csch(t1/2)*sinh((t1 + t2)/2)
	elseif t1 + t2 < x && t1 <= 0 && t1 + t2 > 0
		cosh(t1/2)*csch(t2/2)*sinh((t1 + t2)/2)
	else
		0.0
	end
end

function cdf_f_ab_cd(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	if ismajor
		num = (1-exp(-t1))*(1-exp(-t2)) * cdf_fT(t, t1, t2) +
			(1-exp(-t1))*exp(-t2)*2/3 * cdf_fZ(t, t1) +
			(1-exp(-t1))*exp(-t2)*1/3 * cdf_fZ2E1(t, t1) +
			exp(-t1)*(1-exp(-t2))*2/3 * cdf_fZ(t, t2) +
			exp(-t1)*(1-exp(-t2))*1/3 * cdf_fZ2E1(t, t2) +
			1/3 * exp(-t1-t2)*2/3 * cdf_fE3(t) +	# 1/3 added to these
			1/3 * exp(-t1-t2)*1/3 * cdf_fE32E1(t)	# 1/3 added to these
		return num
	else	# ac|bd and ad|bc are equivalent dist'ns
		return 1/3*exp(-t1-t2) * (2/3 * cdf_fE3(t) + 1/3 * cdf_fE32E1(t))
	end
end

function cdf_f_ab_c_d(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	if ismajor
		num = (1-exp(-t1))*(1-exp(-t2)) * cdf_fA(t, t1, t2) +
			(1-exp(-t1))*exp(-t2)*2/3 * cdf_fZplust2(t, t1, t2) +
			(1-exp(-t1))*exp(-t2)*1/3 * cdf_fZ2E1plust2(t, t1, t2) +
			1/3 * exp(-t1)*exp(-3t2)*2/3 * cdf_fE3(t) +								# 1/3 added to these
			1/3 * exp(-t1)*exp(-3t2)*1/3 * cdf_fE32E1(t) +							# 1/3 added to these
			1/3 * exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*2/3 * cdf_fZrooted(t, t2) +		# 1/3 added to these
			1/3 * exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*1/3 * cdf_fZrooted2E1(t, t2) +	# 1/3 added to these
			1/3 * exp(-t1)*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * cdf_fT_3to1(t, t2)		# 1/3 added to these
		return num
	else	# ac|bd and ad|bc are equivalent dist'ns
		num = 1/3 * exp(-t1)*exp(-3t2)*2/3 * cdf_fE3(t) +							# 1/3 added to these
			1/3 * exp(-t1)*exp(-3t2)*1/3 * cdf_fE32E1(t) +							# 1/3 added to these
			1/3 * exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*2/3 * cdf_fZrooted(t, t2) +		# 1/3 added to these
			1/3 * exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*1/3 * cdf_fZrooted2E1(t, t2) +	# 1/3 added to these
			1/3 * exp(-t1)*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * cdf_fT_3to1(t, t2)		# 1/3 added to these
		return num
	end
end

