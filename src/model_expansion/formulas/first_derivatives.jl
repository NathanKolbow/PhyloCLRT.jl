
function dfT_dt1(t::Float64, t1::Float64, t2::Float64)::Float64
	return if t1 <= t2
		dfT_dm(t, t1, t2)
	else
		dfT_dM(t, t2, t1)
	end
end
function dfT_dt2(t::Float64, t1::Float64, t2::Float64)::Float64
	return if t1 <= t2
		dfT_dM(t, t1, t2)
	else
		dfT_dm(t, t2, t1)
	end
end

function dfT_dm(t::Float64, m::Float64, M::Float64)::Float64
	return if m + M <= t
		exp(m-t/2) * (2+exp(m/2)) * (1+exp(M/2)+exp(M)) / (9*(1+exp(m/2))^2*(1+exp(M/2)))
	elseif M >= t && m <= t
		exp(-t/2) * (-2exp(m) + 3exp(3m/2)-exp(5m/2)-3exp(3t/2)*(1+exp(m)*(m-1))) /
			(9*(exp(m)-1)^2*(exp(M)-1))
	elseif m + M >= t && M <= t
		exp(-t/2)*(-exp(m)*(2-2exp(3M/2)+exp(m/2)*(-3+exp(m)))+exp(3t/2)*(-3+exp(m)*(1-3m-3M+3t))) / (9*(-1+exp(m))^2*(-1+exp(M)))
	elseif m >= t && t >= 0
		(-2*exp(m-t/2)+exp(m+t)*(2-3t)) / (9*(-1+exp(m))^2*(-1+exp(M)))
	else
		0.0
	end
end
function dfT_dM(t::Float64, m::Float64, M::Float64)::Float64
	return if m + M <= t
		exp(M-t/2)*(1+exp(m/2)+exp(m))*(2+exp(M/2)) /
			(9*(1+exp(m/2))*(1+exp(M/2))^2)
	elseif M >= t && m <= t
		-exp(M-t/2)*(2-2exp(3m/2)+3exp(3t/2)*m) /
			(9*(-1+exp(m))*(-1+exp(M))^2)
	elseif m + M >= t && M <= t
		exp(-t/2)*(-exp(M)*(2-2exp(3m/2)-3exp(M/2)+exp(3M/2))+exp(3t/2)*(-3+exp(M)*(1-3m-3M+3t))) /
			(9*(-1+exp(m))*(-1+exp(M))^2)
	elseif m >= t && t >= 0
		(-2*exp(M-t/2)+exp(M+t)*(2-3t)) / (9*(-1+exp(m))*(-1+exp(M))^2)
	else
		0.0
	end
end

function dfZ_dt(z::Float64, t::Float64)::Float64
	return if t >= z && z >= 0
		3/8*csch(t/2)^2*(-cosh(z)+sinh(z))*sinh(2z)
	elseif t < z
		3/4*exp(t-3z)*(1+exp(t)*(2+3exp(t)))
	else
		0.0
	end
end

function dfZ2E1_dt(z::Float64, t::Float64)::Float64
	return if z >= 0 && t >= z
		-exp(t-3z)*(3-8exp(5z/2)+5exp(4z)) / (20*(-1+exp(t))^2)
	elseif t < z
		exp(t-3z)/20.0*(-3+4exp(5z/2)*(2+exp(t/2))/((1+exp(t/2))^2)-3exp(t)*(2+3exp(t)))
	else
		0.0
	end
end

function dfT_3to1_dt2(t::Float64, t2::Float64)::Float64
	return if t >= 0 && t <= t2
		-6exp(-t+2t2)*(-2exp(3t)+exp(t2)+exp(2t2)) /
			((-1+exp(t2))^3*(1+2exp(t2))^2)
	else
		0.0
	end
end

function dfZplust2_dt1(z::Float64, t1::Float64, t2::Float64)::Float64
	return if t1 + t2 >= z && t2 <= z
		(3exp(t1+3t2-3z)-3exp(t1-t2+z)) /
			(4(-1+exp(t1))^2)
	elseif t1 + t2 < z
		3exp(t1+3t2-3z)/4*(1+exp(t1)*(2+3exp(t1)))
	else
		0.0
	end
end

function dfZplust2_dt2(z::Float64, t1::Float64, t2::Float64)::Float64
	return if t1 + t2 >= z && t2 <= z
		(9exp(3t2-3z)+3exp(-t2+z)) /
			(4-4exp(t1))
	elseif t1 + t2 < z
		9exp(3t2-3z)/4*(1+exp(t1))*(1+exp(2t1))
	else
		0.0
	end
end

function dfZ2E1plust2_dt1(z::Float64, t1::Float64, t2::Float64)::Float64
	return if t2 <= z && t1 + t2 >= z
		-exp(t1+3t2-3z) * (3-8exp(5/2*(-t2+z))+5exp(-4t2+4z)) /
			(20*(-1+exp(t1))^2)
	elseif t1 + t2 < z
		exp(t1+t2/2-z/2)*(2+exp(t1/2))/(5*(1+exp(t1/2))^2) -
		3exp(t1+3t2-3z)/20*(1+exp(t1)*(2+3exp(t1)))
	else
		0.0
	end
end

function dfZ2E1plust2_dt2(z::Float64, t1::Float64, t2::Float64)::Float64
	return if t2 <= z && t1 + t2 >= z
		-(9exp(3t2-3z)-4exp(t2/2-z/2)-5exp(-t2+z)) /
			(20 - 20exp(t1))
	elseif t1 + t2 < z
		exp((t2-z)/2)*(-1+exp(3t1/2)) / (5*(-1+exp(t1))) -
		9exp(3t2-3z)/20 * (1+exp(t1))*(1+exp(2t1))
	else
		0.0
	end
end

function dfZrooted_dt2(z::Float64, t2::Float64)::Float64
	return if z >= 0 && t2 >= z
		-3/5*exp(-3z)*(-1+exp(5z))*csch(t2)^2
	elseif t2 < z
		1/5*exp(-3z)*(3csch(t2)^2-3exp(5t2)*(5-5coth(t2)+csch(t2)^2))
	else
		0.0
	end
end

function dfZrooted2E1_dt2(z::Float64, t2::Float64)::Float64
	return if z >= 0 && t2 >= z
		-3/25*exp(-3z)*(-1+exp(5z/2))^2*csch(t2)^2
	elseif t2 < z
		3/25*exp(-3z)*(5exp(5t2)-5exp(5t2)coth(t2)-csch(t2)^2+exp(5t2)csch(t2)^2+exp(5z/2)*(2csch(t2)^2+exp(5t2/2)*(-5+5coth(t2)-2csch(t2)^2)))
	else
		0.0
	end
end

function dfA_dt1(z::Float64, t1::Float64, t2::Float64)::Float64
	return if z >= 0 && t1 >= z && t2 >= z
		-exp(t1+t2)*sinh(z) /
			((-1+exp(t1))^2*(-1+exp(t2)))
	elseif z >= 0 && t1 >= z && t1 + t2 >= z && t2 < z
		-exp(t1-t2+z)*(1+exp(t2)) /
			(2*(-1+exp(t1))^2)
	elseif t1 + t2 >= z && t1 < z && z >= 0 && t2 >= z
		exp(t1+t2-z) / (2*(-1+exp(t2)))
	elseif t1 + t2 >= z && t1 < z && t2 < z
		-exp(2t1)*(cosh(t2-z)-cosh(t1+t2-z)+sinh(t2-z)) /
			((-1+exp(t1))^2*(-1+exp(t2)))
	else
		0.0
	end
end

function dfA_dt2(z::Float64, t1::Float64, t2::Float64)::Float64
	return if z >= 0 && t1 >= z && t2 >= z
		-exp(t2)*sinh(z) /
			((-1+exp(t1))*(-1+exp(t2))^2)
	elseif z >= 0 && t1 >= z && t1 + t2 >= z && t2 < z
		exp(-t2+z) / (2-2exp(t1))
	elseif t1 + t2 >= z && t1 < z && z >= 0 && t2 >= z
		-exp(t2-z)*(1+exp(t1)) /
			(2*(-1+exp(t2))^2)
	elseif t1 + t2 >= z && t1 < z && t2 < z
		exp(t1)*(cosh(t1-z)-cosh(t1+t2-z)-sinh(t1-z)) /
			((-1+exp(t1))*(-1+exp(t2))^2)
	else
		0.0
	end
end

function dfT_ab_cd_dt1(t::Float64, t1::Float64, t2::Float64)::Float64
	return exp(-t1)*(1-exp(-t2))*fT(t, t1, t2) +
		(1-exp(-t1))*(1-exp(-t2))*dfT_dt1(t, t1, t2) +

		exp(-t1)*exp(-t2)*2/3 * fZ(t, t1) +
		(1-exp(-t1))*exp(-t2)*2/3 * dfZ_dt(t, t1) +

		exp(-t1)*exp(-t2)*2/3 * fZ2E1(t, t1) +
		(1-exp(-t1))*exp(-t2)*2/3 * dfZ2E1_dt(t, t1) +

		(-exp(-t1))*(1-exp(-t2))*2/3 * fZ(t, t2) +
		
		(-exp(-t1))*(1-exp(-t2))*1/3 * fZ2E1(t, t2) +

		(-exp(-t1-t2))*2/3 * fE3(t) +

		(-exp(-t1-t2))*1/3 * fE32E1(t)
end
function dfT_ab_cd_dt2(t::Float64, t1::Float64, t2::Float64)::Float64
	return (1-exp(-t1))*exp(-t2) * fT(t, t1, t2) +
	(1-exp(-t1))*(1-exp(-t2)) * dfT_dt2(t, t1, t2) +

	(1-exp(-t1))*(-exp(-t2))*2/3 * fZ(t, t1) +

	(1-exp(-t1))*(-exp(-t2))*1/3 * fZ2E1(t, t1) +

	(1-exp(-t1))*(-exp(-t2))*2/3 * fZ(t, t2) +
	(1-exp(-t1))*exp(-t2)*2/3 * dfZ_dt(t, t2) +

	(1-exp(-t1))*(-exp(-t2))*1/3 * fZ2E1(t, t2) +
	(1-exp(-t1))*exp(-t2)*1/3 * dfZ2E1_dt(t, t2) +

	(-exp(-t1-t2))*2/3 * fE3(t) +
	
	(-exp(-t1-t2))*1/3 * fE32E1(t)
end

function dfT_ab_c_d_dt1(t::Float64, t1::Float64, t2::Float64)::Float64
	return (1-exp(-t1))*(1-exp(-t2)) * dfA_dt1(t, t1, t2) +
		exp(-t1)*(1-exp(-t2)) * fA(t, t1, t2) +

		(1-exp(-t1))*exp(-t2)*2/3 * dfZplust2_dt1(t, t1, t2) +
		exp(-t1)*exp(-t2)*2/3 * fZplust2(t, t1, t2) +

		(1-exp(-t1))*exp(-t2)*1/3 * dfZ2E1plust2_dt1(t, t1, t2) +
		exp(-t1)*exp(-t2)*1/3 * fZ2E1plust2(t, t1, t2) +

		(-exp(-t1))*exp(-3t2)*2/3 * fE3(t) +

		(-exp(-t1))*exp(-3t2)*1/3 * fE32E1(t) +

		(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*2/3 * fZrooted(t, t2) +

		(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*1/3 * fZrooted2E1(t, t2) +

		(-exp(-t1))*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * fT_3to1(t, t2)
end
function dfT_ab_c_d_dt2(t::Float64, t1::Float64, t2::Float64)::Float64
	return (1-exp(-t1))*(1-exp(-t2)) * dfA_dt2(t, t1, t2) +
		(1-exp(-t1))*exp(-t2) * fA(t, t1, t2) +

		(1-exp(-t1))*exp(-t2)*2/3 * dfZplust2_dt2(t, t1, t2) +
		(1-exp(-t1))*(-exp(-t2))*2/3 * fZplust2(t, t1, t2) +

		(1-exp(-t1))*exp(-t2)*1/3 * dfZ2E1plust2_dt2(t, t1, t2) +
		(1-exp(-t1))*(-exp(-t2))*1/3 * fZ2E1plust2(t, t1, t2) +

		exp(-t1) * (-3exp(-3t2))*2/3 * fE3(t) +

		exp(-t1) * (-3exp(-3t2))*1/3 * fE32E1(t) +

		exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*2/3 * fZrooted(t, t2) +
		exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*2/3 * dfZrooted_dt2(t, t2) +

		exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*1/3 * fZrooted2E1(t, t2) +
		exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*1/3 * dfZrooted2E1_dt2(t, t2) +

		exp(-t1)*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * fT_3to1(t, t2) +
		exp(-t1)*(3/2*exp(-t2)-3/2*exp(-3t2)) * dfT_3to1_dt2(t, t2)
end

function df_ab_cd_dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	if ismajor
		return exp(-t1)*(1-exp(-t2))*fT(t, t1, t2) +
		(1-exp(-t1))*(1-exp(-t2))*dfT_dt1(t, t1, t2) +

		exp(-t1)*exp(-t2)*2/3 * fZ(t, t1) +
		(1-exp(-t1))*exp(-t2)*2/3 * dfZ_dt(t, t1) +

		exp(-t1)*exp(-t2)*1/3 * fZ2E1(t, t1) +
		(1-exp(-t1))*exp(-t2)*1/3 * dfZ2E1_dt(t, t1) +

		(-exp(-t1))*(1-exp(-t2))*2/3 * fZ(t, t2) +
		
		(-exp(-t1))*(1-exp(-t2))*1/3 * fZ2E1(t, t2) +

		1/3 * (-exp(-t1-t2))*2/3 * fE3(t) +

		1/3 * (-exp(-t1-t2))*1/3 * fE32E1(t)
	else
		return -1/3*exp(-t1-t2) * (2/3 * fE3(t) + 1/3 * fE32E1(t))
	end
end
function df_ab_cd_dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	if ismajor
		return (1-exp(-t1))*exp(-t2) * fT(t, t1, t2) +
		(1-exp(-t1))*(1-exp(-t2)) * dfT_dt2(t, t1, t2) +

		(1-exp(-t1))*(-exp(-t2))*2/3 * fZ(t, t1) +

		(1-exp(-t1))*(-exp(-t2))*1/3 * fZ2E1(t, t1) +

		exp(-t1)*exp(-t2)*2/3 * fZ(t, t2) +
		exp(-t1)*(1-exp(-t2))*2/3 * dfZ_dt(t, t2) +

		exp(-t1)*exp(-t2)*1/3 * fZ2E1(t, t2) +
		exp(-t1)*(1-exp(-t2))*1/3 * dfZ2E1_dt(t, t2) +

		1/3*(-exp(-t1-t2))*2/3 * fE3(t) +
		
		1/3*(-exp(-t1-t2))*1/3 * fE32E1(t)
	else
		-1/3*exp(-t1-t2) * (2/3 * fE3(t) + 1/3 * fE32E1(t))
	end
end

function df_ab_c_d_dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	if ismajor
		return (1-exp(-t1))*(1-exp(-t2)) * dfA_dt1(t, t1, t2) +
			exp(-t1)*(1-exp(-t2)) * fA(t, t1, t2) +

			(1-exp(-t1))*exp(-t2)*2/3 * dfZplust2_dt1(t, t1, t2) +
			exp(-t1)*exp(-t2)*2/3 * fZplust2(t, t1, t2) +

			(1-exp(-t1))*exp(-t2)*1/3 * dfZ2E1plust2_dt1(t, t1, t2) +
			exp(-t1)*exp(-t2)*1/3 * fZ2E1plust2(t, t1, t2) +

			1/3*(-exp(-t1))*exp(-3t2)*2/3 * fE3(t) +

			1/3*(-exp(-t1))*exp(-3t2)*1/3 * fE32E1(t) +

			1/3*(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*2/3 * fZrooted(t, t2) +

			1/3*(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*1/3 * fZrooted2E1(t, t2) +

			1/3*(-exp(-t1))*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * fT_3to1(t, t2)
	else
		return 1/3*(-exp(-t1))*exp(-3t2)*2/3 * fE3(t) +

			1/3*(-exp(-t1))*exp(-3t2)*1/3 * fE32E1(t) +

			1/3*(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*2/3 * fZrooted(t, t2) +

			1/3*(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*1/3 * fZrooted2E1(t, t2) +

			1/3*(-exp(-t1))*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * fT_3to1(t, t2)
	end
end
function df_ab_c_d_dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	if ismajor
		return (1-exp(-t1))*(1-exp(-t2)) * dfA_dt2(t, t1, t2) +
			(1-exp(-t1))*exp(-t2) * fA(t, t1, t2) +

			(1-exp(-t1))*exp(-t2)*2/3 * dfZplust2_dt2(t, t1, t2) +
			(1-exp(-t1))*(-exp(-t2))*2/3 * fZplust2(t, t1, t2) +

			(1-exp(-t1))*exp(-t2)*1/3 * dfZ2E1plust2_dt2(t, t1, t2) +
			(1-exp(-t1))*(-exp(-t2))*1/3 * fZ2E1plust2(t, t1, t2) +

			1/3*exp(-t1) * (-3exp(-3t2))*2/3 * fE3(t) +

			1/3*exp(-t1) * (-3exp(-3t2))*1/3 * fE32E1(t) +

			1/3*exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*2/3 * fZrooted(t, t2) +
			1/3*exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*2/3 * dfZrooted_dt2(t, t2) +

			1/3*exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*1/3 * fZrooted2E1(t, t2) +
			1/3*exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*1/3 * dfZrooted2E1_dt2(t, t2) +

			1/3*exp(-t1)*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * dfT_3to1_dt2(t, t2) +
			1/3*exp(-t1)*(3/2*exp(-t2)-3/2*exp(-3t2)) * fT_3to1(t, t2)
	else
		return 1/3*exp(-t1) * (-3exp(-3t2))*2/3 * fE3(t) +

			1/3*exp(-t1) * (-3exp(-3t2))*1/3 * fE32E1(t) +

			1/3*exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*2/3 * fZrooted(t, t2) +
			1/3*exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*2/3 * dfZrooted_dt2(t, t2) +

			1/3*exp(-t1)*3/2*(3exp(-3t2)-exp(-t2))*1/3 * fZrooted2E1(t, t2) +
			1/3*exp(-t1)*3/2*(exp(-t2)-exp(-3t2))*1/3 * dfZrooted2E1_dt2(t, t2) +

			1/3*exp(-t1)*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * dfT_3to1_dt2(t, t2) +
			1/3*exp(-t1)*(3/2*exp(-t2)-3/2*exp(-3t2)) * fT_3to1(t, t2)
	end
end

function dfTQ_ab_cd_dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	num::Float64 = f_ab_cd(ismajor, t, t1, t2)
	denom::Float64 = ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2)
	dnum::Float64 = df_ab_cd_dt1(ismajor, t, t1, t2)
	ddenom::Float64 = ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2)

	return (denom*dnum - num*ddenom) / denom^2
end
function dfTQ_ab_cd_dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	num::Float64 = f_ab_cd(ismajor, t, t1, t2)
	denom::Float64 = ismajor ? 1-2/3*exp(-t1-t2) : 1/3*exp(-t1-t2)
	dnum::Float64 = df_ab_cd_dt2(ismajor, t, t1, t2)
	ddenom::Float64 = ismajor ? 2/3*exp(-t1-t2) : -1/3*exp(-t1-t2)

	return (denom*dnum - num*ddenom) / denom^2
end

function dfTQ_ab_c_d_dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	num::Float64 = f_ab_c_d(ismajor, t, t1, t2)
	denom::Float64 = ismajor ? 1-2/3*exp(-t1) : 1/3*exp(-t1)
	dnum::Float64 = df_ab_c_d_dt1(ismajor, t, t1, t2)
	ddenom::Float64 = ismajor ? 2/3*exp(-t1) : -1/3*exp(-t1)

	return (denom*dnum - num*ddenom) / denom^2
end
function dfTQ_ab_c_d_dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64)::Float64
	return df_ab_c_d_dt2(ismajor, t, t1, t2) / (ismajor ? 1-2/3*exp(-t1) : 1/3*exp(-t1))
end