
fxndir = joinpath(@__DIR__, "mathematica_betteravg_functions/")
for file in readdir(fxndir; join=true)
	fname = split(basename(file), ".txt")[1]
	codefname = joinpath(@__DIR__, "julia_functions/", "$(fname).jl")
	generate_function_code(
		file,
		codefname;
		func_name=Symbol(fname),
		arg_names=[:ismajor, :t, :t1, :t2, :eps],
		arg_types=[Bool, Float64, Float64, Float64, Float64]
	)
	include(codefname)
end



using Plots, StatsPlots
plotlyjs();

ismajor = true;
t = 1.5;
t1 = 0.5;
t2 = 1.0;
xx = 0.0:0.01:5.0;

plot(xx, [f_ab_cd(ismajor, t, x, t2) for x in xx])
plot!(xx, [smooth_f_ab_cd(ismajor, t, x, t2, 0.1) for x in xx])
scatter(xx, [df_ab_cd_dt1(ismajor, t, x, t2) for x in xx])
scatter!(xx, [dsmooth_f_ab_cd_dt1(ismajor, t, x, t2, 0.1) for x in xx])
scatter(xx, [d2f_ab_cd_dt1dt1(ismajor, t, x, t2) for x in xx])
scatter!(xx, [d2smooth_f_ab_cd_dt1dt1(ismajor, t, x, t2, 0.1) for x in xx])


plot(xx, [f_ab_c_d(ismajor, t, x, t2) for x in xx])
plot!(xx, [smooth_f_ab_c_d(ismajor, t, x, t2, 0.25) for x in xx])
scatter(xx, [df_ab_c_d_dt1(ismajor, t, x, t2) for x in xx])
scatter!(xx, [dsmooth_f_ab_c_d_dt1(ismajor, t, x, t2, 0.25) for x in xx])
scatter(xx, [d2f_ab_c_d_dt1dt1(ismajor, t, x, t2) for x in xx])
scatter!(xx, [d2smooth_f_ab_c_d_dt1dt1(ismajor, t, x, t2, 0.25) for x in xx])
