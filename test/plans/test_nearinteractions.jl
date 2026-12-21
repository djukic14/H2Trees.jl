module TestPlanNearInteractions

using Test, H2Trees, StaticArrays, ParallelKMeans, Random, LinearAlgebra

@testset "Near values from stored plan interactions" begin
    points = [SVector(cos(i), sin(i), 0.01i) for i in 1:97]
    builders = (
        TwoNTreeBuilder(; minvalues=5, root=7),
        KMeansTreeBuilder(;
            minvalues=5,
            numberofclusters=4,
            updateradii=H2Trees.unsafemaxradiusboundingsphere,
            splitterkwargs=(; n_threads=1, rng=MersenneTwister(1234)),
        ),
    )
    for builder in builders
        test = buildtree(points; builder)
        trial = buildtree(points[1:61]; builder)
        memberships = [copy(H2Trees.values(test, node)) for node in H2Trees.leaves(test)]
        for input in (test, BlockTree(test, trial)),
            mode in (AggregateMode(), AggregateTranslateMode())

            calls = Ref(0)
            criterion = tree -> begin
                calls[] += 1
                return H2Trees.isnear()(tree)
            end
            plans = buildplans(
                input; builder=PlanBuilder(; isnear=criterion, aggregationmode=mode)
            )
            single = input === test
            ntest, ntrial = length(points), single ? length(points) : 61
            groups = H2Trees.nearinteractions(plans)
            expected = zeros(Int, ntest, ntrial)
            for (a, b) in plans.blockinteractions.near
                expected[
                    H2Trees.values(test, a), H2Trees.values(single ? test : trial, b)
                ] .+= 1
            end
            counts = zeros(Int, ntest, ntrial)
            for (rows, cols) in zip(groups...), row in rows, column in cols
                counts[row, column] += 1
            end
            @test counts == expected
            @test maximum(expected) == 1
            if single
                selfs, rows, cols = H2Trees.nearinteractions(plans; extractselfvalues=true)
                counts = zeros(Int, ntest, ntrial)
                for (testvalues, trialvalues) in zip(rows, cols),
                    row in testvalues,
                    column in trialvalues

                    counts[row, column] += 1
                end
                @test all(iszero, diag(counts))
                for selfvalues in selfs, row in selfvalues, column in selfvalues
                    counts[row, column] += 1
                end
                @test counts == expected
            else
                @test_throws ArgumentError H2Trees.nearinteractions(
                    plans; extractselfvalues=true
                )
            end
            if builder isa TwoNTreeBuilder
                counts = zeros(Int, ntest, ntrial)
                for (rows, cols) in zip(H2Trees.nearinteractions(input)...),
                    row in rows,
                    column in cols

                    counts[row, column] += 1
                end
                @test counts == expected
            end
            emptyinteractions = BlockInteractions(NTuple{2,Int}[], NTuple{2,Int}[], false)
            partitions = if single
                (blockinteractions(test; galerkinsymmetric=true), emptyinteractions)
            else
                (emptyinteractions,)
            end
            for interactions in partitions
                prepared = PlanSet(;
                    trialaggregationplan=plans.trialaggregationplan,
                    testdisaggregationplan=plans.testdisaggregationplan,
                    testaggregationplan=plans.testaggregationplan,
                    trialdisaggregationplan=plans.trialdisaggregationplan,
                    relevantlevels=plans.relevantlevels,
                    tree=input,
                    mintranslationlevel=plans.mintranslationlevel,
                    family=plans.family,
                    blockinteractions=interactions,
                )
                groups = H2Trees.nearinteractions(prepared)
                counts = zeros(Int, ntest, ntrial)
                for (rows, cols) in zip(groups...), row in rows, column in cols
                    counts[row, column] += 1
                end
                if isempty(interactions)
                    @test all(isempty, groups)
                else
                    @test counts == expected
                end
            end
            @test calls[] == 1
        end
        @test memberships == [H2Trees.values(test, node) for node in H2Trees.leaves(test)]
    end
end

end
