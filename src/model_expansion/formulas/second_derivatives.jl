
function d2fT_dmdm(z::Float64, m::Float64, M::Float64)::Float64
	return if m + M < z
		(exp(m-z/2)*(4+3exp(m/2)+exp(m))*(1+exp(M/2)+exp(M))) /
			(18*(1+exp(m/2))^3*(1+exp(M/2)))
	elseif M >= z && m <= z
		(-exp(m-z/2)*(-1+exp(m/2))^3*(4+3exp(m/2)+exp(m))+6exp(m+z)*(2+exp(m)*(-2+m)+m)) /
			(18*(-1+exp(m))^3*(-1+exp(M)))
	elseif m + M >= z && M <= z
		exp(m-z/2)*(4-9exp(m/2)+4exp(m)+2exp(3m/2)-exp(5m/2)-4exp(3M/2)-4exp(m+3M/2)+2exp(3z/2)*(8+3m+3M+exp(m)*(-4+3m+3M-3z)-3z)) /
			(18*(-1+exp(m))^3*(-1+exp(M)))
	elseif m >= z && z >= 0
		exp(m-z/2)*(1+exp(m))*(2+exp(3z/2)*(-2+3z)) /
			(9*(-1+exp(m))^3*(-1+exp(M)))
	else
		0.0
	end
end
function d2fT_dMdM(z::Float64, m::Float64, M::Float64)::Float64
	return if m + M < z
		exp(M-z/2)*(1+exp(m/2)+exp(m))*(4+3exp(M/2)+exp(M)) /
			(18*(1+exp(m/2))*(1+exp(M/2))^3)
	elseif M >= z && m <= z
		exp(M-z/2)*(1+exp(M))*(2-2exp(3m/2)+3exp(3z/2)*m) /
			(9*(-1+exp(m))*(-1+exp(M))^3)
	elseif m + M >= z && M <= z
		exp(M-z/2)*(4-4exp(3m/2)-9exp(M/2)+4exp(M)+2exp(3M/2)-exp(5M/2)-4exp(3m/2+M)+2exp(3z/2)*(8+3m+3M+exp(M)*(-4+3m+3M-3z)-3z)) /
			(18*(-1+exp(m))*(-1+exp(M))^3)
	elseif m >= z && z >= 0
		exp(M-z/2)*(1+exp(M))*(2+exp(3z/2)*(-2+3z)) /
			(9*(-1+exp(m))*(-1+exp(M))^3)
	else
		0.0
	end
end
function d2fT_dmdM(z::Float64, m::Float64, M::Float64)::Float64
	return if m + M < z
		exp(m+M-z/2)*(2+exp(m/2))*(2+exp(M/2)) /
			(18*(1+exp(m/2))^2*(1+exp(M/2))^2)
	elseif M >= z && m <= z
		exp(M-z/2)*(2exp(m)-3exp(3m/2)+exp(5m/2)+3exp(3z/2)*(1+exp(m)*(-1+m))) /
			(9*(-1+exp(m))^2*(-1+exp(M))^2)
	elseif m + M >= z && M <= z
		exp(-z/2)*(exp(m+M)*(2-3exp(M/2)+exp(3M/2)+exp(m/2)*(-3+exp(m)))+exp(3z/2)*(3exp(m)+exp(M)*(3+exp(m)*(-4+3m+3M-3z)))) /
			(9*(-1+exp(m))^2*(-1+exp(M))^2)
	elseif m >= z && z >= 0
		(2exp(m+M-z/2)+exp(m+M+z)*(-2+3z)) /
			(9*(-1+exp(m))^2*(-1+exp(M))^2)
	else
		0.0
	end
end
d2fT_dMdm(z::Float64, m::Float64, M::Float64)::Float64 = d2fT_dmdM(z, m, M)

d2fT_dt1dt1(z::Float64, t1::Float64, t2::Float64)::Float64 = t1 > t2 ? d2fT_dMdM(z, t2, t1) : d2fT_dmdm(z, t1, t2)
d2fT_dt2dt2(z::Float64, t1::Float64, t2::Float64)::Float64 = t2 > t1 ? d2fT_dMdM(z, t1, t2) : d2fT_dmdm(z, t2, t1)
d2fT_dt1dt2(z::Float64, t1::Float64, t2::Float64)::Float64 = t1 < t2 ? d2fT_dmdM(z, t1, t2) : d2fT_dmdM(z, t2, t1)
d2fT_dt2dt1(z::Float64, t1::Float64, t2::Float64)::Float64 = d2fT_dt1dt2(z, t1, t2)

function d2fZ_dtdt(z::Float64, t::Float64)::Float64
	return if t >= z && z >= 0
		3/8*exp(-z)*cosh(z)*csch(t/2)^4*sinh(t)*sinh(z)
	elseif t < z
		3/4*exp(t-3z)*(1+exp(t)*(4+9exp(t)))
	else
		0.0
	end
end

function d2fZ2E1_dtdt(z::Float64, t::Float64)::Float64
	return if z >= 0 && t >= z
		exp(t-3z)*(1+exp(t))*(3-8exp(5z/2)+5exp(4z)) /
			(20*(-1+exp(t))^3)
	elseif t < z
		exp(t-3z)*((-3+(2exp(5z/2)*(4+3exp(t/2)+exp(t)))/((1+exp(t/2))^3))-3exp(t)*(4+9exp(t)))/20
	else
		0.0
	end
end

function d2fT3to1_dtdt(z::Float64, t::Float64)::Float64
	return if z >= 0 && t >= z
		6exp(2t-z)*(-2exp(3z)*(2+exp(t)+6exp(2t))+exp(t)*(3+exp(t)*(2+exp(t))*(3+2exp(t)))) /
			((-1+exp(t))^4*(1+2exp(t))^3)
	else
		0.0
	end
end

function d2fZplust2_dt1dt1(z::Float64, t1::Float64, t2::Float64)::Float64
	return if t1 + t2 >= z && t2 <= z
		-3/16*exp(t2-z)*csch(t1/2)^4*sinh(t1)*sinh(2t2-2z)
	elseif t1 + t2 < z
		3/4*exp(t1+3t2-3z)*(1+exp(t1)*(4+9exp(t1)))
	else
		0.0
	end
end
function d2fZplust2_dt2dt2(z::Float64, t1::Float64, t2::Float64)::Float64
	return if t1 + t2 >= z && t2 <= z
		(27exp(3t2-3z)-3exp(-t2+z))/(4-4exp(t1))
	elseif t1 + t2 < z
		27/4*exp(3t2-3z)*(1+exp(t1))*(1+exp(2t1))
	else
		0.0
	end
end
function d2fZplust2_dt1dt2(z::Float64, t1::Float64, t2::Float64)::Float64
	return if t1 + t2 >= z && t2 <= z
		(3exp(t1-t2-3z)*(3exp(4t2)+exp(4z))) /
			(4*(-1+exp(t1))^2)
	elseif t1 + t2 < z
		9/4*exp(t1+3t2-3z)*(1+exp(t1)*(2+3exp(t1)))
	else
		0.0
	end
end
d2fZplust2_dt2dt1(z::Float64, t1::Float64, t2::Float64)::Float64 = d2fZplust2_dt1dt2(z, t1, t2)

function d2fZ2E1plust2_dt1dt1(z::Float64, t1::Float64, t2::Float64)::Float64
	return if t2 <= z && t1 + t2 >= z
		exp(t1-t2-3z)*(1+exp(t1))*(3exp(4t2)+5exp(4z)-8exp(3t2/2+5z/2)) /
			(20*(-1+exp(t1))^3)
	elseif t1 + t2 < z
		exp(t1+t2/2-z/2)*(4+3exp(t1/2)+exp(t1))/(10*(1+exp(t1/2))^3) -
		3exp(t1+3t2-3z)*(1+exp(t1)*(4+9exp(t1)))/20
	else
		0.0
	end
end
function d2fZ2E1plust2_dt2dt2(z::Float64, t1::Float64, t2::Float64)::Float64
	return if t2 <= z && t1 + t2 >= z
		-(27exp(3t2-3z)-2exp(t2/2-z/2)+5exp(-t2+z)) /
			(20-20exp(t1))
	elseif t1 + t2 < z
		exp((t2-z)/2)*(-1+exp(3t1/2)) / (10*(-1+exp(t1))) - 27/20*exp(3t2-3z)*(1+exp(t1))*(1+exp(2t1))
	else
		0.0
	end
end
function d2fZ2E1plust2_dt1dt2(z::Float64, t1::Float64, t2::Float64)::Float64
	return if t2 <= z && t1 + t2 >= z
		exp(t1-t2-3z)*(-9exp(4t2)+5exp(4z)+4exp(3t2/2+5z/2)) /
			(20*(-1+exp(t1))^2)
	elseif t1 + t2 < z
		exp(t1+t2/2-z/2)*(2+exp(t1/2))/(10*(1+exp(t1/2))^2) -
		9/20*exp(t1+3t2-3z)*(1+exp(t1)*(2+3exp(t1)))
	else
		0.0
	end
end
d2fZ2E1plust2_dt2dt1(z::Float64, t1::Float64, t2::Float64)::Float64 = d2fZ2E1plust2_dt1dt2(z, t1, t2)

function d2fZrooted_dtdt(z::Float64, t::Float64)::Float64
	return if z >= 0 && t >= z
		6/5 * exp(-3z)*(-1+exp(5z))*coth(t)*csch(t)^2
	elseif t < z
		6*exp(2t-3z)*(4+exp(t)*(12+exp(t)*(28+9exp(t)*(3+exp(t))))) /
			(5*(1+exp(t))^3)
	else
		0.0
	end
end

function d2fZrooted2E1_dtdt(z::Float64, t::Float64)::Float64
	return if z >= 0 && t >= z
		6/25*exp(-3z)*(-1+exp(5z/2))^2*coth(t)*csch(t)^2
	elseif t < z
		1/50*exp(-3z)*(-12*(-1+2exp(5z/2))*coth(t)*csch(t)^2-6exp(5t)*(25*(-1+coth(t))+2*(-5+coth(t))*csch(t)^2) + 3exp(5*(t+z)/2)*(25*(-1+coth(t))+4*(-5+2coth(t))*csch(t)^2))
	else
		0.0
	end
end

function d2fA_dt1dt1(z::Float64, t1::Float64, t2::Float64)::Float64
	return if z >= 0 && t1 >= z && t2 >= z
		exp(t1+t2)*(1+exp(t1))*sinh(z) /
			((-1+exp(t1))^3 * (-1+exp(t2)))
	elseif z >= 0 && t1 >= z && t1 + t2 >= z && t2 < z
		exp(t1-t2+z)*(1+exp(t1))*(1+exp(t2)) /
			(2*(-1+exp(t1))^3)
	elseif t1 + t2 >= z && t1 < z && z >= 0 && t2 >= z
		exp(t1+t2-z) / (2*(-1+exp(t2)))
	elseif t1 + t2 >= z && t1 < z && t2 < z
		(exp(t1)*(-2*(-1+exp(t1))*cosh(t1+t2-z)+(2+exp(t1)*(-1+exp(t1)))*sinh(t1+t2-z))) /
			((-1+exp(t1))^3*(-1+exp(t2)))
	else
		0.0
	end
end
function d2fA_dt2dt2(z::Float64, t1::Float64, t2::Float64)::Float64
	return if z >= 0 && t1 >= z && t2 >= z
		exp(t2)*(1+exp(t2))*sinh(z) /
			((-1+exp(t1))*(-1+exp(t2))^3)
	elseif z >= 0 && t1 >= z && t1 + t2 >= z && t2 < z
		exp(-t2+z) / (2*(-1+exp(t1)))
	elseif t1 + t2 >= z && t1 < z && z >= 0 && t2 >= z
		exp(t2-z)*(1+exp(t1))*(1+exp(t2)) /
			(2*(-1+exp(t2))^3)
	elseif t1 + t2 >= z && t1 < z && t2 < z
		(1/2*exp(2t1+t2-z)*(1+exp(t2))-1/2*exp(z)*(-3+5cosh(t2)+3sinh(t2))) /
			((-1+exp(t1))*(-1+exp(t2))^3)
	else
		0.0
	end
end
function d2fA_dt1dt2(z::Float64, t1::Float64, t2::Float64)::Float64
	return if z >= 0 && t1 >= z && t2 >= z
		csch(t1/2)^2*csch(t2/2)^2*sinh(z)/16
	elseif z >= 0 && t1 >= z && t1 + t2 >= z && t2 < z
		exp(t1-t2+z) / (2*(-1+exp(t1))^2)
	elseif t1 + t2 >= z && t1 < z && z >= 0 && t2 >= z
		-exp(t1+t2-z) / (2*(-1+exp(t2))^2)
	elseif t1 + t2 >= z && t1 < z && t2 < z
		(-exp(2t1+t2-z)*(-2+exp(t1))+exp(t1+z)*(-2+exp(-t2))) /
			(2*(-1+exp(t1))^2*(-1+exp(t2))^2)
	else
		0.0
	end
end
d2fA_dt2dt1(z::Float64, t1::Float64, t2::Float64)::Float64 = d2fA_dt1dt2(z, t1, t2)

function d2f_ab_cd_dt1dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	return if ismajor
		exp(-t1)*(1-exp(-t2))*dfT_dt1(t, t1, t2) +
		-exp(-t1)*(1-exp(-t2))*fT(t, t1, t2) +
		(1-exp(-t1))*(1-exp(-t2))*d2fT_dt1dt1(t, t1, t2) +
		exp(-t1)*(1-exp(-t2))*dfT_dt1(t, t1, t2) +

		exp(-t1)*exp(-t2)*2/3 * dfZ_dt(t, t1) +
		-exp(-t1)*exp(-t2)*2/3 * fZ(t, t1) +
		(1-exp(-t1))*exp(-t2)*2/3 * d2fZ_dtdt(t, t1) +
		exp(-t1)*exp(-t2)*2/3 * dfZ_dt(t, t1) +

		exp(-t1)*exp(-t2)*1/3 * dfZ2E1_dt(t, t1) +
		-exp(-t1)*exp(-t2)*1/3 * fZ2E1(t, t1) +
		(1-exp(-t1))*exp(-t2)*1/3 * d2fZ2E1_dtdt(t, t1) +
		exp(-t1)*exp(-t2)*1/3 * dfZ2E1_dt(t, t1) +

		exp(-t1)*(1-exp(-t2))*2/3 * fZ(t, t2) +

		exp(-t1)*(1-exp(-t2))*1/3 * fZ2E1(t, t2) +

		1/3 * exp(-t1-t2)*2/3 * fE3(t) +

		1/3 * exp(-t1-t2)*1/3 * fE32E1(t)
	else
		1/3*exp(-t1-t2) * (2/3 * fE3(t) + 1/3 * fE32E1(t))
	end
end
function d2f_ab_cd_dt2dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	return if ismajor
		(1-exp(-t1))*exp(-t2) * dfT_dt2(t, t1, t2) +
		(1-exp(-t1))*(-exp(-t2)) * fT(t, t1, t2) +
		(1-exp(-t1))*(1-exp(-t2)) * d2fT_dt2dt2(t, t1, t2) +
		(1-exp(-t1))*exp(-t2) * dfT_dt2(t, t1, t2) +

		(1-exp(-t1))*exp(-t2)*2/3 * fZ(t, t1) +

		(1-exp(-t1))*exp(-t2)*1/3 * fZ2E1(t, t1) +

		exp(-t1)*exp(-t2)*2/3 * dfZ_dt(t, t2) +
		exp(-t1)*(-exp(-t2))*2/3 * fZ(t, t2) +
		exp(-t1)*exp(-t2)*2/3 * dfZ_dt(t, t2) +
		exp(-t1)*(1-exp(-t2))*2/3 * d2fZ_dtdt(t, t2) +

		exp(-t1)*exp(-t2)*1/3 * dfZ2E1_dt(t, t2) +
		exp(-t1)*(-exp(-t2))*1/3 * fZ2E1(t, t2) +
		exp(-t1)*(1-exp(-t2))*1/3 * d2fZ2E1_dtdt(t, t2) +
		exp(-t1)*exp(-t2)*1/3 * dfZ2E1_dt(t, t2) +

		1/3*exp(-t1-t2)*2/3 * fE3(t) +

		1/3*exp(-t1-t2)*1/3 * fE32E1(t)
	else
		return 1/3*exp(-t1-t2) * (2/3 * fE3(t) + 1/3 * fE32E1(t))
	end
end
function d2f_ab_cd_dt1dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	# Derived by looking at the `df_ab_cd_dt1` function and taking each line's derivative
	# w.r.t. dt2 -- each sub-function (fT, fZ, ...) has second-derivative which is exhangeable
	# with respect to the order of dt1dt2 vs. dt2dt1, so this should be a fine approach
	return if ismajor
		exp(-t1)*(1-exp(-t2)) * dfT_dt2(t, t1, t2) +
		exp(-t1)*exp(-t2) * fT(t, t1, t2) +
		(1-exp(-t1))*(1-exp(-t2)) * d2fT_dt1dt2(t, t1, t2) +
		(1-exp(-t1))*exp(-t2) * dfT_dt1(t, t1, t2) +

		-exp(-t1-t2)*2/3 * fZ(t, t1) +
		(1-exp(-t1))*(-exp(-t2))*2/3 * dfZ_dt(t, t1) +

		-exp(-t1-t2)*1/3 * fZ2E1(t, t1) +
		(1-exp(-t1))*(-exp(-t2))*1/3 * dfZ2E1_dt(t, t1) +

		-exp(-t1)*(1-exp(-t2))*2/3 * dfZ_dt(t, t2) +
		-exp(-t1)*exp(-t2)*2/3 * fZ(t, t2) +

		-exp(-t1)*(1-exp(-t2))*1/3 * dfZ2E1_dt(t, t2) +
		-exp(-t1)*exp(-t2)*1/3 * fZ2E1(t, t2) +

		1/3 * exp(-t1-t2) * 2/3 * fE3(t) +

		1/3 * exp(-t1-t2) * 1/3 * fE32E1(t)
	else
		1/3*exp(-t1-t2) * (2/3 * fE3(t) + 1/3 * fE32E1(t))
	end
end
d2f_ab_cd_dt2dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64 = d2f_ab_cd_dt1dt2(ismajor, t, t1, t2)

function d2f_ab_c_d_dt1dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	return if ismajor
		(1-exp(-t1))*(1-exp(-t2)) * d2fA_dt1dt1(t, t1, t2) +
		exp(-t1)*(1-exp(-t2)) * dfA_dt1(t, t1, t2) +
		exp(-t1)*(1-exp(-t2)) * dfA_dt1(t, t1, t2) +
		-exp(-t1)*(1-exp(-t2)) * fA(t, t1, t2) +

		(1-exp(-t1))*exp(-t2)*2/3 * d2fZplust2_dt1dt1(t, t1, t2) +
		exp(-t1-t2)*2/3 * dfZplust2_dt1(t, t1, t2) +
		exp(-t1-t2)*2/3 * dfZplust2_dt1(t, t1, t2) +
		-exp(-t1-t2)*2/3 * fZplust2(t, t1, t2) +

		(1-exp(-t1))*exp(-t2)*1/3 * d2fZ2E1plust2_dt1dt1(t, t1, t2) +
		exp(-t1-t2)*1/3 * dfZ2E1plust2_dt1(t, t1, t2) +
		exp(-t1-t2)*1/3 * dfZ2E1plust2_dt1(t, t1, t2) +
		-exp(-t1-t2)*1/3 * fZ2E1plust2(t, t1, t2) +

		1/3*exp(-t1-3t2)*2/3 * fE3(t) +

		1/3*exp(-t1-3t2)*1/3 * fE32E1(t) +

		1/3 * exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*2/3 * fZrooted(t, t2) +

		1/3 * exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*1/3 * fZrooted2E1(t, t2) +

		1/3 * exp(-t1)*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * fT_3to1(t, t2)
	else
		1/3*exp(-t1-3t2)*2/3 * fE3(t) +

		1/3*exp(-t1-3t2)*1/3 * fE32E1(t) +

		1/3*exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*2/3 * fZrooted(t, t2) +

		1/3*exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*1/3 * fZrooted2E1(t, t2) +

		1/3*exp(-t1)*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * fT_3to1(t, t2)
	end
end
function d2f_ab_c_d_dt2dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	return if ismajor
		(1-exp(-t1))*(1-exp(-t2)) * d2fA_dt2dt2(t, t1, t2) +
		(1-exp(-t1))*exp(-t2) * dfA_dt2(t, t1, t2) +
		(1-exp(-t1))*exp(-t2) * dfA_dt2(t, t1, t2) +
		(1-exp(-t1))*(-exp(-t2)) * fA(t, t1, t2) +

		(1-exp(-t1))*exp(-t2)*2/3 * d2fZplust2_dt2dt2(t, t1, t2) +
		(1-exp(-t1))*(-exp(-t2))*2/3 * dfZplust2_dt2(t, t1, t2) +
		(1-exp(-t1))*(-exp(-t2))*2/3 * dfZplust2_dt2(t, t1, t2) +
		(1-exp(-t1))*exp(-t2)*2/3 * fZplust2(t, t1, t2) +

		(1-exp(-t1))*exp(-t2)*1/3 * d2fZ2E1plust2_dt2dt2(t, t1, t2) +
		(1-exp(-t1))*(-exp(-t2))*1/3 * dfZ2E1plust2_dt2(t, t1, t2) +
		(1-exp(-t1))*(-exp(-t2))*1/3 * dfZ2E1plust2_dt2(t, t1, t2) +
		(1-exp(-t1))*exp(-t2)*1/3 * fZ2E1plust2(t, t1, t2) +

		1/3*exp(-t1) * 9exp(-3t2)*2/3 * fE3(t) +

		1/3*exp(-t1) * 9exp(-3t2)*1/3 * fE32E1(t) +

		1/3*exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*2/3 * dfZrooted_dt2(t, t2) +
		1/3*exp(-t1)*3/2*(exp(-t2)-9exp(-3t2))*2/3 * fZrooted(t, t2) +
		1/3*exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*2/3 * d2fZrooted_dtdt(t, t2) +
		1/3*exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*2/3 * dfZrooted_dt2(t, t2) +

		1/3*exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*1/3 * dfZrooted2E1_dt2(t, t2) +
		1/3*exp(-t1)*3/2*(exp(-t2)-9exp(-3t2))*1/3 * fZrooted2E1(t, t2) +
		1/3*exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*1/3 * d2fZrooted2E1_dtdt(t, t2) +
		1/3*exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*1/3 * dfZrooted2E1_dt2(t, t2) +

		1/3*exp(-t1)*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * d2fT3to1_dtdt(t, t2) +
		1/3*exp(-t1)*(3/2*exp(-t2)-3/2*exp(-3t2)) * dfT_3to1_dt2(t, t2) +
		1/3*exp(-t1)*(3/2*exp(-t2)-3/2*exp(-3t2)) * dfT_3to1_dt2(t, t2) +
		1/3*exp(-t1)*(9/2*exp(-3t2)-3/2*exp(-t2)) * fT_3to1(t, t2)
	else
		1/3*exp(-t1)*9exp(-3t2)*2/3 * fE3(t) +

		1/3*exp(-t1)*9exp(-3t2)*1/3 * fE32E1(t) +

		1/3*exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*2/3 * dfZrooted_dt2(t, t2) +
		1/3*exp(-t1)*3/2*(exp(-t2)-9exp(-3t2))*2/3 * fZrooted(t, t2) +
		1/3*exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*2/3 * d2fZrooted_dtdt(t, t2) +
		1/3*exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*2/3 * dfZrooted_dt2(t, t2) +

		1/3*exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*1/3 * dfZrooted2E1_dt2(t, t2) +
		1/3*exp(-t1)*3/2*(exp(-t2)-9exp(-3t2))*1/3 * fZrooted2E1(t, t2) +
		1/3*exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*1/3 * d2fZrooted2E1_dtdt(t, t2) +
		1/3*exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*1/3 * dfZrooted2E1_dt2(t, t2) +

		1/3*exp(-t1)*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * d2fT3to1_dtdt(t, t2) +
		1/3*exp(-t1)*(3/2*exp(-t2)-3/2*exp(-3t2)) * dfT_3to1_dt2(t, t2) +
		1/3*exp(-t1)*(3/2*exp(-t2)-3/2*exp(-3t2)) * dfT_3to1_dt2(t, t2) +
		1/3*exp(-t1)*(9/2*exp(-3t2)-3/2*exp(-t2)) * fT_3to1(t, t2)
	end
end
function d2f_ab_c_d_dt1dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	return if ismajor
		(1-exp(-t1))*(1-exp(-t2)) * d2fA_dt1dt2(t, t1, t2) +
		(1-exp(-t1))*exp(-t2) * dfA_dt1(t, t1, t2) +
		exp(-t1)*(1-exp(-t2)) * dfA_dt2(t, t1, t2) +
		exp(-t1-t2) * fA(t, t1, t2) +

		(1-exp(-t1))*exp(-t2)*2/3 * d2fZplust2_dt1dt2(t, t1, t2) +
		(1-exp(-t1))*(-exp(-t2))*2/3 * dfZplust2_dt1(t, t1, t2) +
		exp(-t1)*exp(-t2)*2/3 * dfZplust2_dt2(t, t1, t2) +
		-exp(-t1-t2)*2/3 * fZplust2(t, t1, t2) +

		(1-exp(-t1))*exp(-t2)*1/3 * d2fZ2E1plust2_dt1dt2(t, t1, t2) +
		(1-exp(-t1))*(-exp(-t2))*1/3 * dfZ2E1plust2_dt1(t, t1, t2) +
		exp(-t1)*exp(-t2)*1/3 * dfZ2E1plust2_dt2(t, t1, t2) +
		-exp(-t1-t2)*1/3 * fZ2E1plust2(t, t1, t2) +

		exp(-t1-3t2)*2/3 * fE3(t) +

		exp(-t1-3t2)*1/3 * fE32E1(t) +

		1/3*(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*2/3 * dfZrooted_dt2(t, t2) +
		1/3*(-exp(-t1))*3/2*(3exp(-3t2)-exp(-t2))*2/3 * fZrooted(t, t2) +

		1/3*(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*1/3 * dfZrooted2E1_dt2(t, t2) +
		1/3*(-exp(-t1))*3/2*(3exp(-3t2)-exp(-t2))*1/3 * fZrooted2E1(t, t2) +

		1/3*(-exp(-t1))*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * dfT_3to1_dt2(t, t2) +
		1/3*(-exp(-t1))*(3/2*exp(-t2)-3/2*exp(-3t2)) * fT_3to1(t, t2)
	else
		exp(-t1-3t2)*2/3 * fE3(t) +

		exp(-t1-3t2)*1/3 * fE32E1(t) +

		1/3*(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*2/3 * dfZrooted_dt2(t, t2) +
		1/3*(-exp(-t1))*3/2*(3exp(-3t2)-exp(-t2))*2/3 * fZrooted(t, t2) +

		1/3*(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*1/3 * dfZrooted2E1_dt2(t, t2) +
		1/3*(-exp(-t1))*3/2*(3exp(-3t2)-exp(-t2))*1/3 * fZrooted2E1(t, t2) +

		1/3*(-exp(-t1))*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * dfT_3to1_dt2(t, t2) +
		1/3*(-exp(-t1))*(3/2*exp(-t2)-3/2*exp(-3t2)) * fT_3to1(t, t2)
	end
end
d2f_ab_c_d_dt2dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64 = d2f_ab_c_d_dt1dt2(ismajor, t, t1, t2)

function d2fTQ_ab_cd_dt1dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	# Always 0 in Wolfram
	num = (ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2)) * df_ab_cd_dt1(ismajor, t, t1, t2) -
		f_ab_cd(ismajor, t, t1, t2) * (ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2))
	denom = (ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2))^2
	dnum = (
		(ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2)) * d2f_ab_cd_dt1dt1(ismajor, t, t1, t2) +
		(ismajor ? -2/3*exp(-t1-t2) : 1/3*exp(-t1-t2)) * df_ab_cd_dt1(ismajor, t, t1, t2)
	) - (
		df_ab_cd_dt1(ismajor, t, t1, t2) * (ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2)) +
		f_ab_cd(ismajor, t, t1, t2) * (ismajor ? -2/3*exp(-t1-t2) : 1/3*exp(-t1-t2))
	)
	ddenom = 2*(ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2))*(ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2))

	return (denom*dnum - num*ddenom) / denom^2
end
function d2fTQ_ab_cd_dt2dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	# Always 0 in Wolfram
	num = (ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2)) * df_ab_cd_dt2(ismajor, t, t1, t2) - f_ab_cd(ismajor, t, t1, t2) * (ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2))
	denom = (ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2))^2
	dnum = (
		(ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2)) * d2f_ab_cd_dt2dt2(ismajor, t, t1, t2) +
		(ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2)) * df_ab_cd_dt2(ismajor, t, t1, t2)
	) -
	(
		f_ab_cd(ismajor, t, t1, t2) * (ismajor ? -2/3*exp(-t1-t2) : 1/3*exp(-t1-t2)) +
		df_ab_cd_dt2(ismajor, t, t1, t2) * (ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2))
	)
	ddenom = 2*(ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2))*(ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2))

	return (denom*dnum - num*ddenom) / denom^2
end
function d2fTQ_ab_cd_dt1dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	# Always 0 in Wolfram
	num = (ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2)) * df_ab_cd_dt1(ismajor, t, t1, t2) -
		f_ab_cd(ismajor, t, t1, t2) * (ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2))
	denom = (ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2))^2
	dnum = (
		(ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2)) * d2f_ab_cd_dt1dt2(ismajor, t, t1, t2) +
		(ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2)) * df_ab_cd_dt1(ismajor, t, t1, t2)
	) -
	(
		f_ab_cd(ismajor, t, t1, t2) * (ismajor ? -2/3*exp(-t1-t2) : 1/3*exp(-t1-t2)) +
		df_ab_cd_dt2(ismajor, t, t1, t2) * (ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2))
	)
	ddenom = 2*(ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2))*(ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2))

	return (denom*dnum - num*ddenom) / denom^2
end
function d2fTQ_ab_cd_dt2dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	# Always 0 in Wolfram
	num = (ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2)) * df_ab_cd_dt2(ismajor, t, t1, t2) -
		f_ab_cd(ismajor, t, t1, t2) * (ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2))
	denom = (ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2))^2
	dnum = (
		(ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2)) * d2f_ab_cd_dt2dt1(ismajor, t, t1, t2) +
		(ismajor ? 2/3exp(-t1-t2) : -1/3exp(-t1-t2)) * df_ab_cd_dt2(ismajor, t, t1, t2)
	) -
	(
		f_ab_cd(ismajor, t, t1, t2) * (ismajor ? -2/3exp(-t1-t2) : 1/3exp(-t1-t2)) +
		df_ab_cd_dt1(ismajor, t, t1, t2) * (ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2))
	)
	ddenom = 2*(ismajor ? 2/3exp(-t1-t2) : -1/3exp(-t1-t2))*(ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2))

	return (denom*dnum - num*ddenom) / denom^2
end

function d2fTQ_ab_c_d_dt1dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	num = (ismajor ? 1-2/3*exp(-t1) : 1/3*exp(-t1)) * df_ab_c_d_dt1(ismajor, t, t1, t2) -
		f_ab_c_d(ismajor, t, t1, t2) * (ismajor ? 2/3*exp(-t1) : -1/3*exp(-t1))
	denom = (ismajor ? 1-2/3*exp(-t1) : 1/3*exp(-t1))^2
	dnum = (
		(ismajor ? 1-2/3*exp(-t1) : 1/3*exp(-t1)) * d2f_ab_c_d_dt1dt1(ismajor, t, t1, t2) +
		(ismajor ? 2/3exp(-t1) : -1/3exp(-t1)) * df_ab_c_d_dt1(ismajor, t, t1, t2)
	) - (
		f_ab_c_d(ismajor, t, t1, t2) * (ismajor ? -2/3exp(-t1) : 1/3exp(-t1)) +
		df_ab_c_d_dt1(ismajor, t, t1, t2) * (ismajor ? 2/3*exp(-t1) : -1/3*exp(-t1))
	)
	ddenom = 2*(ismajor ? 2/3*exp(-t1) : -1/3*exp(-t1))*(ismajor ? 1-2/3*exp(-t1) : 1/3*exp(-t1))

	return (denom*dnum - num*ddenom) / denom^2
end
function d2fTQ_ab_c_d_dt2dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	return d2f_ab_c_d_dt2dt2(ismajor, t, t1, t2) / (ismajor ? 1-2/3*exp(-t1) : 1/3*exp(-t1))
end
function d2fTQ_ab_c_d_dt1dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	# denom does not have t2 in it so this function looks different
	denom = (ismajor ? 1-2/3*exp(-t1) : 1/3*exp(-t1))^2
	dnum = (ismajor ? 1-2/3*exp(-t1) : 1/3*exp(-t1)) * d2f_ab_c_d_dt1dt2(ismajor, t, t1, t2) -
		df_ab_c_d_dt2(ismajor, t, t1, t2) * (ismajor ? 2/3*exp(-t1) : -1/3*exp(-t1))

	return dnum / denom
end
function d2fTQ_ab_c_d_dt2dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	num = df_ab_c_d_dt2(ismajor, t, t1, t2)
	denom = ismajor ? 1-2/3*exp(-t1) : 1/3*exp(-t1)
	dnum = d2f_ab_c_d_dt2dt1(ismajor, t, t1, t2)
	ddenom = ismajor ? 2/3exp(-t1) : -1/3exp(-t1)

	return (denom*dnum - num*ddenom) / denom^2
end
