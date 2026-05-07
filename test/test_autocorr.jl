# Testing autocorrelation

@testset "Autocorrelation" begin
    X_stream = stream_data(X_small)

    acf = OnlineACF(maximum(tau_i_range))

    @testset "Structs" begin
        @test size(acf.sum_cross) == (N_lag,)
    end

    for _ in 1:N_data
        add_data!(acf, X_stream())
    end

    acf_online = online_autocorr(acf)

    @testset "ACF values" begin
        # Online result must match offline to machine precision
        @test all(isapprox.(acf_offline, acf_online; rtol=1e-10))
    end

    @testset "O(1) memory: buffer size fixed regardless of N" begin
        # The circular buffer must stay at max_lag+1 regardless of how much
        # data has been streamed — this is the core invariant of OnlineACF.
        acf2 = OnlineACF(maximum(tau_i_range))
        buf_size_before = length(acf2.buffer)
        for x in X_small
            add_data!(acf2, x)
        end
        @test length(acf2.buffer) == buf_size_before
        @test length(acf2.buffer) == maximum(tau_i_range) + 1
    end

    @testset "Lag-0 equals variance" begin
        # The lag-0 autocovariance must equal the biased sample variance
        X_var = sum((X_small .- sum(X_small)/N_data).^2) / N_data
        @test isapprox(acf_online[1], X_var; rtol=1e-10)
    end

    @testset "Decreasing autocovariance" begin
        # For typical smooth data the autocovariance should decrease with lag
        @test all(acf_online[1:end-1] .>= acf_online[2:end])
    end

    @testset "Pair counts correct" begin
        # n_pairs[k+1] should equal N_data - k for each lag k
        for k in 0:maximum(tau_i_range)
            @test acf.n_pairs[k+1] == N_data - k
        end
    end
end
