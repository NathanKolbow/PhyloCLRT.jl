# Vuong 1989
# https://doi.org/10.2307/1912557


"""
Vuong (1989) overlapping-model test adapted for composite likelihoods. Returns a named
tuple `(rejectequivmodels, rejectH0, rejectH0pvalue, rejectsamepvalue)` where
`rejectequivmodels` is a Boolean test for whether the models differ in fit (variance test)
and `rejectH0pvalue` is the p-value for whether H1 fits strictly better than H0.
Both tests use Monte Carlo critical values from the eigenvalue distribution of the W matrix.

Reference: Vuong, Q.H. (1989). Likelihood ratio tests for model selection and
non-nested hypotheses. *Econometrica*, 57(2), 307–333.
"""
function Vuongoverlapping(dat::TestData; α::Float64=0.01)
    gts = [readnewick(gtnewick) for gtnewick in dat.gtnewicks]
    # Model f: H1
    # Model g: H0

    Afθ = dat.H1.H # Hessian of model `f`
    Bfθ = dat.H1.J # variance matrix J of model `f`
    Agγ = dat.H0.H # Hessian of model `g`
    Bgγ = dat.H0.J # variance matrix J of model `g`

    paramsH0 = SNaQ.gatherparams(dat.H0.topology);
    paramsH1 = SNaQ.gatherparams(dat.H1.topology);
    Bfgθγ = zeros(length(paramsH1), length(paramsH0)); # pxq matrix analogue of the variance matrix J
    Bgfγθ = zeros(length(paramsH0), length(paramsH1)); # qxp matrix analogue of the variance matrix J

    eqnsH1 = SNaQ.findquartetequations(dat.H1.topology)[1];
    eqnsH0 = SNaQ.findquartetequations(dat.H0.topology)[1];
    
    # Bfgθγ
    H1gradientstorage = zeros(length(paramsH1));
    H0gradientstorage = zeros(length(paramsH0));
    for gt in gts
        gtcf = gts2CFs([gt])
        # for j in eachindex(eqnsH0)
        #     H1gradientstorage .= 0.0
        #     H0gradientstorage .= 0.0
        #     SNaQ.computelossandgradient!(Vector{QuartetData}([eqnsH1[j]]), paramsH1, H1gradientstorage, gtcf[[j],:])
        #     SNaQ.computelossandgradient!(Vector{QuartetData}([eqnsH0[j]]), paramsH0, H0gradientstorage, gtcf[[j],:])

        #     Bfgθγ .+= H1gradientstorage * H0gradientstorage'
        #     Bgfγθ .+= H0gradientstorage * H1gradientstorage'
        # end
        H1gradientstorage .= 0.0
        H0gradientstorage .= 0.0
        SNaQ.computelossandgradient!(Vector{QuartetData}(eqnsH1), paramsH1, H1gradientstorage, gtcf)
        SNaQ.computelossandgradient!(Vector{QuartetData}(eqnsH0), paramsH0, H0gradientstorage, gtcf)

        Bfgθγ .+= H1gradientstorage * H0gradientstorage'
        Bgfγθ .+= H0gradientstorage * H1gradientstorage'
    end
    Bfgθγ ./= (length(gts) - 1.0)
    Bgfγθ ./= (length(gts) - 1.0)


    # Remove full 0 rows/cols from rank defficiencies
    H0F = qr(dat.H0.H, ColumnNorm())
    H0r = rank(dat.H0.H)
    H0keep = sort(H0F.p[1:H0r])
    H1F = qr(dat.H1.H, ColumnNorm())
    H1r = rank(dat.H1.H)
    H1keep = sort(H1F.p[1:H1r])

    Afθ = Afθ[H1keep, H1keep]
    Bfθ = Bfθ[H1keep, H1keep]
    Agγ = Agγ[H0keep, H0keep]
    Bgγ = Bgγ[H0keep, H0keep]
    Bfgθγ = Bfgθγ[H1keep, H0keep]
    Bgfγθ = Bgfγθ[H0keep, H1keep]

    W = zeros(length(H0keep) + length(H1keep), length(H0keep) + length(H1keep))
    W[1:length(H1keep), 1:length(H1keep)] .= -Bfθ * inv(Afθ)
    W[(length(H1keep)+1):size(W, 1), 1:length(H1keep)] .= Bgfγθ * inv(Afθ)
    W[1:length(H1keep), (length(H1keep)+1):size(W, 1)] .= -Bfgθγ * inv(Agγ)
    W[(length(H1keep)+1):size(W, 1), (length(H1keep)+1):size(W, 1)] .= Bgγ * inv(Agγ)

    H0_losses = zeros(length(gts))
    H1_losses = zeros(length(gts))
    for (igt, gt) in enumerate(gts)
        H0_losses[igt] = SNaQ.computeloss(eqnsH0, paramsH0, gts2CFs([gt]))
        H1_losses[igt] = SNaQ.computeloss(eqnsH1, paramsH1, gts2CFs([gt]))
    end

    n = length(gts)
    ωn = 1/n*sum((H1_losses .- H0_losses).^2) - (1/n*sum((H1_losses .- H0_losses)))^2 + (1/n * (dat.H1.loss - dat.H0.loss))^2

    # Remove the complex parts from the eigenvalues
    eigenvalues = real.(eigen(W).values)
    # eigenvalues = sign.(real.(eigenvalues)) .* abs.(eigenvalues)
    # @show eigenvalues

    # Test for whether the models are different
    vartest = ωn > getcriticalvalueMdist(eigenvalues .^ 2, α)
    #@info "vartest $(ωn) > $(getcriticalvalueMdist(eigenvalues .^ 2, α))"

    # Test for whether `H1` is better than `H0`
    difftest = 2 * (dat.H1.loss - dat.H0.loss) > getcriticalvalueMdist(eigenvalues, α)
    #@info "H0test $(2 * (dat.H1.loss - dat.H0.loss)) > $(getcriticalvalueMdist(eigenvalues, α))"
    p = getpvalueMdist(eigenvalues, 2 * (dat.H1.loss - dat.H0.loss))

    return (rejectequivmodels = vartest, rejectH0 = difftest, rejectH0pvalue = p, rejectsamepvalue = getpvalueMdist(eigenvalues .^2, ωn))
end

"""
Non-nested test: normal approximation to the scaled composite likelihood ratio (cf. Vuong 1989).
Returns a one-sided p-value for H1 > H0. The theoretical justification for this specific
composite-likelihood adaptation is uncertain.
"""
function Vuongnonnested(dat::TestData)
    n = dat.ngt
    ωn = 1/n*sum((dat.H1.eqnlosses .- dat.H0.eqnlosses).^2) - (1/n*sum(dat.H1.eqnlosses .- dat.H0.eqnlosses))^2
    tstat = (1/sqrt(n)) * (2 * (dat.H1.loss - dat.H0.loss) / ωn)
    pvalue = 1 - cdf(Normal(0, 1), tstat)
    return pvalue
end

"""
Monte Carlo (1 - α) quantile of the weighted chi-squared distribution Σ λ_i Z_i²
(Z_i i.i.d. standard normal). Corresponds to Vuong's A_f(θ) = H and B_f(θ) = J notation.
"""
function getcriticalvalueMdist(λ::Vector{Float64}, α::Float64; nsim::Int=100_000)::Float64
    z = Vector{Float64}(undef, length(λ))
    simvalues = Vector{Float64}(undef, nsim)
    for i = 1:nsim
        randn!(z)
        simvalues[i] = dot(z .^ 2, λ)
    end
    return quantile(simvalues, 1 - α)
end

function getpvalueMdist(λ::Vector{Float64}, q::Float64; nsim::Int=100_000)::Float64
    z = Vector{Float64}(undef, length(λ))
    count = 0
    for _ = 1:nsim
        randn!(z)
        count += dot(z .^ 2, λ) > q
    end
    return count / nsim
end
