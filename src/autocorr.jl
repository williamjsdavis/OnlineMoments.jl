# Online autocorrelation

## Offline method

"Offline autocorrelation"
function offline_autocorr(X, lags::Int)
    N = length(X)
    X_mean = sum(X)/N
    X_demean = X .- X_mean

    acf = zeros(lags+1)
    for i in 1:N
        for j in 1:(lags+1)
            k = i + j - 1
            k > N && break
            acf[j] += X_demean[k]*X_demean[i]
        end
    end
    for j in 1:(lags+1)
        acf[j] /= N - j + 1
    end
    return acf
end

## Online method — O(max_lag) memory, O(max_lag) per update
#
# Tracks sum_cross, sum_right, sum_left per lag so that the global-mean
# correction applied at query time exactly reproduces the offline formula,
# even for short series where end effects are significant.

mutable struct OnlineACF
    max_lag::Int
    n::Int
    buffer::Vector{Float64}     # circular buffer, length max_lag + 1
    buf_idx::Int                # index of most-recently written slot (1-based)
    sum_x::Float64              # global sum (for mean)
    sum_cross::Vector{Float64}  # sum_cross[k+1]  = Σ x_t * x_{t-k}
    sum_right::Vector{Float64}  # sum_right[k+1]  = Σ x_t     (right element of each pair)
    sum_left::Vector{Float64}   # sum_left[k+1]   = Σ x_{t-k} (left element)
    n_pairs::Vector{Int}        # n_pairs[k+1]    = number of (x_t, x_{t-k}) pairs seen
end

function OnlineACF(max_lag::Int)
    OnlineACF(max_lag, 0, zeros(max_lag + 1), 1, 0.0,
              zeros(max_lag + 1), zeros(max_lag + 1), zeros(max_lag + 1),
              zeros(Int, max_lag + 1))
end

function add_data!(acf::OnlineACF, x::Real)
    acf.n += 1
    acf.sum_x += x
    acf.buffer[acf.buf_idx] = x
    buf_size = acf.max_lag + 1
    for k in 0:acf.max_lag
        if acf.n > k
            lag_idx = mod1(acf.buf_idx - k, buf_size)
            x_lag = acf.buffer[lag_idx]
            acf.sum_cross[k+1] += x * x_lag
            acf.sum_right[k+1] += x
            acf.sum_left[k+1]  += x_lag
            acf.n_pairs[k+1]   += 1
        end
    end
    acf.buf_idx = mod1(acf.buf_idx + 1, buf_size)
end

# Exact equivalent of offline_autocorr: applies global-mean correction using
# per-lag partial sums, eliminating end-effect bias at any series length.
function online_autocorr(acf::OnlineACF)
    xbar = acf.sum_x / acf.n
    result = zeros(acf.max_lag + 1)
    for k in 0:acf.max_lag
        result[k+1] = (acf.sum_cross[k+1] / acf.n_pairs[k+1]
                       - xbar * (acf.sum_right[k+1] + acf.sum_left[k+1]) / acf.n_pairs[k+1]
                       + xbar^2)
    end
    return result
end
