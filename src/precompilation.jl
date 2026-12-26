using SparseArrays: sparse

@setup_workload begin
    @compile_workload begin
        rates = [1.0]
        substoich = reshape([1], 1, 1)
        prodstoich = reshape([0], 1, 1)

        matrix_network = MatrixNetwork(rates, substoich, prodstoich)
        loadrxnetwork(matrix_network; name = :precompile_matrix)

        sparse_network = MatrixNetwork(
            rates, sparse(substoich), sparse(prodstoich)
        )
        loadrxnetwork(sparse_network; name = :precompile_sparse_matrix)

        complex_network = ComplexMatrixNetwork(
            rates, [1 0], reshape([-1, 1], 2, 1)
        )
        loadrxnetwork(complex_network; name = :precompile_complex_matrix)

        # Documented BioNetGen `.net` import. Matrix workloads do not compile
        # this parser, which otherwise costs several seconds on first use.
        datadir = normpath(joinpath(@__DIR__, "..", "data"))
        loadrxnetwork(
            BNGNetwork(), joinpath(datadir, "nullrxs", "birth-death.net");
            verbose = false, name = :precompile_bng
        )
        loadrxnetwork(
            BNGNetwork(), joinpath(datadir, "repressilator", "Repressilator.net");
            verbose = false, name = :precompile_repressilator
        )
    end
end
