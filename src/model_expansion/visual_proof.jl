# Deprecated: functions may or may not work anymore

t1 = 1.2; t2 = 0.2;

##### Full combination for ab_cd
binwidth = 0.25;
sim = [simt_ab_cd(t1, t2)[1] for _ = 1:100_000];
sim = sim[sim .<= quantile(sim, 0.99)];
histogram(sim, bins=0:binwidth:maximum(sim), fillcolor=:transparent, linewidth=0.25)
tt = (binwidth/2.0):binwidth:maximum(sim);
dens = [fT_ab_cd(t, t1, t2) for t in tt];
plot!(tt, dens * sum(sim .<= binwidth) / dens[1], alpha=0.5)

##### Full combination for ab_c_d
binwidth = 0.25;
sim = [simt_ab_c_d(t1, t2)[1] for _ = 1:100_000];
sim = sim[sim .<= quantile(sim, 0.99)];
histogram(sim, bins=0:binwidth:maximum(sim), fillcolor=:transparent, linewidth=0.25)
tt = (binwidth/2.0):binwidth:maximum(sim);
dens = [fT_ab_c_d(t, t1, t2) for t in tt];
plot!(tt, dens * sum(sim .<= binwidth) / dens[1], alpha=0.5)






sim = [(t1 - rB(1, t1)) + t2 + rE(3) for _ = 1:100_000];
density(sim)
xx = minimum(sim):0.01:maximum(sim);
plot!(xx, [fZplust2(x, t1, t2) for x in xx])


sim = [(t1 - rB(1, t1)) + t2 + rE(3) + 2rE(1) for _ = 1:100_000];
density(sim)
xx = minimum(sim):0.01:maximum(sim);
plot!(xx, [fZ2E1plust2(x, t1, t2) for x in xx])


sim = [rB31t(t2) for _ = 1:100_000];
density(sim)
xx = minimum(sim):0.01:maximum(sim);
plot!(xx, (x->(exp(-x)-exp(2x-3t2))/(1+1/2*exp(-3t2)-3/2*exp(-t2))).(xx))


sim = [t1 - rB(1.0, t1) + rB(1.0, t2) for _ = 1:100_000];
density(sim)
xx = minimum(sim):0.01:maximum(sim);
plot!(xx, [fT_t1minusBplust2(x, t1, t2) for x in xx])


sim = [(t2 - rB(2, t2)) + rE(3) for _ = 1:100_000];
density(sim)
xx = minimum(sim):0.01:maximum(sim);
plot!(xx, [fZrooted(x, t2) for x in xx])


t1,t2=0.25,0.5;
sim = [(t2 - rB(2, t2)) + rE(3) + 2*rE(1) for _ = 1:100_000];
density(sim)
xx = minimum(sim):0.01:maximum(sim);
plot!(xx, [fZrooted2E1(x, t2) for x in xx])



# Sum of bounded exponentials
sim = [rB(1.0, t1) + rB(1.0, t2) for _ = 1:100_000];
density(sim)
xx = minimum(sim):0.01:maximum(sim);
plot!(xx, [fW(w, t1, t2) for w in xx])

# Sum of bounded exponentials minus the sum of their bounds
sim = [t1+t2 - rB(1.0, t1) - rB(1.0, t2) for _ = 1:100_000];
density(sim)
xx = minimum(sim):0.01:maximum(sim);
plot!(xx, [fwprime(w, t1, t2) for w in xx])

# t - EB(t) + E(3)
sim = [t1 - rB(1.0, t1) + rE(3) for _ = 1:100_000];
density(sim)
zz = minimum(sim):0.01:maximum(sim);
plot!(zz, [fZ(z, t1) for z in zz])

# t - EB(t) + E(3) + 2E(1)
sim = [t1 - rB(1.0, t1) + rE(3) + 2*rE(1) for _ = 1:100_000];
density(sim)
zz = minimum(sim):0.01:maximum(sim);
plot!(zz, [fZ2E1(z, t1) for z in zz])

# Single bounded exponential minus its upper bound with varying rate parameter
λ = 2.0;
sim = [t1 - rB(λ, t1) for _ = 1:100_000];
density(sim)
xx = minimum(sim):0.01:maximum(sim);
plot!(xx, [λ*exp(-λ*(t1-x))/(1-exp(-λ*t1)) for x in xx])

# D1
# -- doesn't look correct at first, but as you increase the size of `sim` the difference at 0 shrinks.
sim = [t1-rB(1.0, t1) + t2-rB(1.0, t2) + 2*rE(1.0) for _ = 1:100_000];
density(sim[sim .<= 12])
plot!(eps():0.01:12, [fT(x,t1,t2) for x in eps():0.01:12])

