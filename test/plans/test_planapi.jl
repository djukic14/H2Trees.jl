using Test
using BEAST, CompScienceMeshes
using StaticArrays
using LinearAlgebra
using H2Trees
using ParallelKMeans, Random

@testset "Plan level validation" begin
    @test H2Trees._validatedaggregationlevels([4, 3, 2]) == 4:-1:2
    @test H2Trees._validateddisaggregationlevels([2, 3, 4]) == 2:4
    @test_throws(
        ArgumentError(
            "aggregation plan levels must be contiguous and descending, got [4, 2]"
        ),
        H2Trees._validatedaggregationlevels([4, 2])
    )
    @test_throws(
        ArgumentError(
            "disaggregation plan levels must be contiguous and ascending, got [2, 4]"
        ),
        H2Trees._validateddisaggregationlevels([2, 4])
    )
end

@testset "Translate plan construction: negative cases" begin
    # `AggregateTranslatePlan`/`DisaggregateTranslatePlan` share one internal builder
    # (`_buildtranslateplan`); these pin the invariants that builder must preserve.
    testpts = [SVector(0.0 + 0.1i, 0.0, 0.0) for i in 0:29]
    trialpts = [SVector(5.0 + 0.1i, 0.0, 0.0) for i in 0:29]
    block = H2Trees.buildtree(
        testpts,
        trialpts;
        builder=BlockTreeBuilder(;
            test=TwoNTreeBuilder(; minhalfsize=0.0, minvalues=3),
            trial=TwoNTreeBuilder(; minhalfsize=0.0, minvalues=3),
        ),
    )
    interactions = H2Trees.blockinteractions(block)

    # A BlockTree must be rejected by the single-tree constructor -- the caller must specify
    # which side via the two-tree form instead.
    @test_throws ArgumentError H2Trees.AggregateTranslatePlan(block, interactions)
    @test_throws ArgumentError H2Trees.DisaggregateTranslatePlan(block, interactions)

    # A tree small/coarse enough that everything is near (no possible translating pair) must
    # still refuse to build an `AggregateTranslatePlan` rather than silently returning an empty
    # one.
    tinytree = buildtree(
        [SVector(0.0, 0.0, 0.0), SVector(0.5, 0.0, 0.0), SVector(0.0, 0.5, 0.0)];
        builder=TwoNTreeBuilder(; minhalfsize=0.0, minvalues=10),
    )
    @test_throws(
        ArgumentError("Empty AggregatePlan not supported."),
        H2Trees.AggregateTranslatePlan(tinytree, H2Trees.blockinteractions(tinytree))
    )
end

# Compare plan sets with standalone constructors consuming the same prepared partition,
# including custom aggregation-node selection.
@testset "Galerkin Plan" begin
    λ = 1.0
    m = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "sphere6.in")
    )
    X = raviartthomas(m)
    tree = buildtree(X; builder=TwoNTreeBuilder(; minhalfsize=λ / 10, minvalues=0))

    interactions = H2Trees.blockinteractions(tree; isnear=H2Trees.isnear())
    aggregatenode = interactions

    trialaggregateplan = H2Trees.AggregatePlan(tree, aggregatenode)
    testdisaggregatetranslateplan = H2Trees.DisaggregateTranslatePlan(tree, interactions)
    testaggregatetranslateplan = H2Trees.AggregateTranslatePlan(tree, interactions)
    trialdisaggregateplan = H2Trees.DisaggregatePlan(tree, aggregatenode)

    aggregateallplans = H2Trees.buildplans(
        tree;
        builder=H2Trees.PlanBuilder(
            aggregatenode=H2Trees.aggregateallnodes(),
            aggregationmode=H2Trees.AggregateMode(),
        ),
    )
    @test sum(aggregateallplans.trialaggregationplan.storenode) == length(tree.nodes)

    aggregaterootplans = H2Trees.buildplans(
        tree;
        builder=H2Trees.PlanBuilder(
            aggregatenode=H2Trees.aggregaterootonly(),
            aggregationmode=H2Trees.AggregateMode(),
        ),
    )
    @test H2Trees.aggregaterootonly() isa H2Trees.AggregateRootOnlyFunctor
    @test H2Trees.AggregateRootFunctor === H2Trees.AggregateRootOnlyFunctor
    @test H2Trees.aggregaterootonly()(tree)(H2Trees.root(tree))
    @test sum(aggregaterootplans.trialaggregationplan.storenode) == 1
    @test aggregaterootplans.trialaggregationplan.storenode[H2Trees.root(tree)] == 1
    plans = H2Trees.buildplans(
        tree;
        builder=H2Trees.PlanBuilder(
            aggregatenode=nothing, aggregationmode=H2Trees.AggregateMode()
        ),
    )

    @test plans isa H2Trees.PlanSet
    @test H2Trees.isgalerkin(plans)
    @test !H2Trees.ispetrov(plans)
    @test H2Trees.tree(plans) === tree
    @test H2Trees.trialaggregationplan(plans) === plans.trialaggregationplan
    @test H2Trees.testdisaggregationplan(plans) === plans.testdisaggregationplan
    @test H2Trees.testaggregationplan(plans) === plans.testaggregationplan
    @test H2Trees.trialdisaggregationplan(plans) === plans.trialdisaggregationplan
    @test H2Trees.relevantlevels(plans) == plans.relevantlevels
    @test hasproperty(plans, :tree)
    @test hasproperty(plans, :family)
    @test H2Trees.planfamily(plans) isa H2Trees.GalerkinPlanFamily
    @test keys(plans) == keys((
        trialaggregationplan=plans.trialaggregationplan,
        testdisaggregationplan=plans.testdisaggregationplan,
        testaggregationplan=plans.testaggregationplan,
        trialdisaggregationplan=plans.trialdisaggregationplan,
        relevantlevels=plans.relevantlevels,
    ))
    @test plans[:trialaggregationplan] === plans.trialaggregationplan
    @test collect(values(plans))[begin] === plans.trialaggregationplan
    @test NamedTuple(plans) == (
        trialaggregationplan=plans.trialaggregationplan,
        testdisaggregationplan=plans.testdisaggregationplan,
        testaggregationplan=plans.testaggregationplan,
        trialdisaggregationplan=plans.trialdisaggregationplan,
        relevantlevels=plans.relevantlevels,
    )
    @test (; plans...) == NamedTuple(plans)
    @test merge((before=:before,), plans) == merge((before=:before,), NamedTuple(plans))
    @test merge(plans, (after=:after,)) == merge(NamedTuple(plans), (after=:after,))
    @test H2Trees.ownedtree(plans.testdisaggregationplan) === tree
    @test H2Trees.receivingtree(plans, plans.testdisaggregationplan) === tree
    @test H2Trees.translatingtree(plans, plans.testdisaggregationplan) === tree
    @test H2Trees.receivingtree(tree, plans.testaggregationplan) === tree
    @test H2Trees.translatingtree(tree, plans.testaggregationplan) === tree

    builtplans = H2Trees.buildplans(
        tree;
        builder=H2Trees.PlanBuilder(;
            aggregationmode=H2Trees.AggregateMode(), isnear=H2Trees.isnear()
        ),
    )
    @test builtplans isa H2Trees.PlanSet
    @test H2Trees.relevantlevels(builtplans) == H2Trees.relevantlevels(plans)

    ptrialaggregateplan = plans.trialaggregationplan
    ptestdisaggregatetranslateplan = plans.testdisaggregationplan
    ptestaggregatetranslateplan = plans.testaggregationplan
    ptrialdisaggregateplan = plans.trialdisaggregationplan

    @test ptrialaggregateplan.levels == trialaggregateplan.levels
    @test ptrialaggregateplan.storenode == trialaggregateplan.storenode
    @test ptrialaggregateplan.tree == trialaggregateplan.tree
    @test ptrialaggregateplan.rootoffset == trialaggregateplan.rootoffset
    for level in trialaggregateplan.levels
        @test sort(H2Trees.aggregationnodes(ptrialaggregateplan, level)) ==
            sort(H2Trees.aggregationnodes(trialaggregateplan, level))
    end

    @test ptestdisaggregatetranslateplan.levels == testdisaggregatetranslateplan.levels
    @test ptestdisaggregatetranslateplan.isdisaggregationnode ==
        testdisaggregatetranslateplan.isdisaggregationnode
    @test ptestdisaggregatetranslateplan.tree == testdisaggregatetranslateplan.tree
    @test ptestdisaggregatetranslateplan.rootoffset ==
        testdisaggregatetranslateplan.rootoffset
    for level in testdisaggregatetranslateplan.levels
        @test sort(H2Trees.disaggregationnodes(ptestdisaggregatetranslateplan, level)) ==
            sort(H2Trees.disaggregationnodes(testdisaggregatetranslateplan, level))
    end
    @test sort(collect(keys(testdisaggregatetranslateplan.translatingnodes))) ==
        sort(collect(keys(ptestdisaggregatetranslateplan.translatingnodes)))
    for i in eachindex(testdisaggregatetranslateplan.translatingnodes)
        for key in keys(testdisaggregatetranslateplan.translatingnodes[i])
            @test sort(testdisaggregatetranslateplan.translatingnodes[i][key]) ==
                sort(ptestdisaggregatetranslateplan.translatingnodes[i][key])
        end
    end

    @test ptestaggregatetranslateplan.levels == testaggregatetranslateplan.levels
    @test ptestaggregatetranslateplan.rootoffset == testaggregatetranslateplan.rootoffset
    @test ptestaggregatetranslateplan.tree == testaggregatetranslateplan.tree
    for level in testaggregatetranslateplan.levels
        @test sort(H2Trees.aggregationnodes(ptestaggregatetranslateplan, level)) ==
            sort(H2Trees.aggregationnodes(testaggregatetranslateplan, level))
    end
    for i in eachindex(testaggregatetranslateplan.receivingnodes)
        for key in keys(testaggregatetranslateplan.receivingnodes[i])
            @test sort(testaggregatetranslateplan.receivingnodes[i][key]) ==
                sort(ptestaggregatetranslateplan.receivingnodes[i][key])
        end
    end

    @test ptrialdisaggregateplan.levels == trialdisaggregateplan.levels
    @test ptrialdisaggregateplan.storenode == trialdisaggregateplan.storenode
    @test ptrialdisaggregateplan.tree == trialdisaggregateplan.tree
    @test ptrialdisaggregateplan.rootoffset == trialdisaggregateplan.rootoffset
    for level in trialdisaggregateplan.levels
        @test sort(H2Trees.disaggregationnodes(ptrialdisaggregateplan, level)) ==
            sort(H2Trees.disaggregationnodes(trialdisaggregateplan, level))
    end

    trialaggregatetranslateplan = H2Trees.AggregateTranslatePlan(tree, interactions)
    testdisaggregateplan = H2Trees.DisaggregatePlan(tree, aggregatenode)
    testaggregateplan = H2Trees.AggregatePlan(tree, aggregatenode)
    trialdisaggregatetranslateplan = H2Trees.DisaggregateTranslatePlan(tree, interactions)
    plans = H2Trees.buildplans(
        tree;
        builder=H2Trees.PlanBuilder(
            aggregatenode=nothing, aggregationmode=H2Trees.AggregateTranslateMode()
        ),
    )

    ptrialaggregatetranslateplan = plans.trialaggregationplan
    ptestdisaggregateplan = plans.testdisaggregationplan
    ptestaggregateplan = plans.testaggregationplan
    ptrialdisaggregatetranslateplan = plans.trialdisaggregationplan

    @test ptrialaggregatetranslateplan.levels == trialaggregatetranslateplan.levels
    @test ptrialaggregatetranslateplan.rootoffset == trialaggregatetranslateplan.rootoffset
    @test ptrialaggregatetranslateplan.tree == trialaggregatetranslateplan.tree
    for level in trialaggregatetranslateplan.levels
        @test sort(H2Trees.aggregationnodes(ptrialaggregatetranslateplan, level)) ==
            sort(H2Trees.aggregationnodes(trialaggregatetranslateplan, level))
    end
    for i in eachindex(trialaggregatetranslateplan.receivingnodes)
        for key in keys(trialaggregatetranslateplan.receivingnodes[i])
            @test sort(trialaggregatetranslateplan.receivingnodes[i][key]) ==
                sort(ptrialaggregatetranslateplan.receivingnodes[i][key])
        end
    end

    @test ptestdisaggregateplan.levels == testdisaggregateplan.levels
    @test ptestdisaggregateplan.storenode == testdisaggregateplan.storenode
    @test ptestdisaggregateplan.tree == testdisaggregateplan.tree
    @test ptestdisaggregateplan.rootoffset == testdisaggregateplan.rootoffset
    for level in testdisaggregateplan.levels
        @test sort(H2Trees.disaggregationnodes(ptestdisaggregateplan, level)) ==
            sort(H2Trees.disaggregationnodes(testdisaggregateplan, level))
    end

    @test ptestaggregateplan.levels == testaggregateplan.levels
    @test ptestaggregateplan.storenode == testaggregateplan.storenode
    @test ptestaggregateplan.tree == testaggregateplan.tree
    @test ptestaggregateplan.rootoffset == testaggregateplan.rootoffset
    for level in testaggregateplan.levels
        @test sort(H2Trees.aggregationnodes(ptestaggregateplan, level)) ==
            sort(H2Trees.aggregationnodes(testaggregateplan, level))
    end

    @test ptrialdisaggregatetranslateplan.levels == trialdisaggregatetranslateplan.levels
    @test ptrialdisaggregatetranslateplan.isdisaggregationnode ==
        trialdisaggregatetranslateplan.isdisaggregationnode
    @test ptrialdisaggregatetranslateplan.tree == trialdisaggregatetranslateplan.tree
    @test ptrialdisaggregatetranslateplan.rootoffset ==
        trialdisaggregatetranslateplan.rootoffset
    for level in trialdisaggregatetranslateplan.levels
        @test sort(H2Trees.disaggregationnodes(ptrialdisaggregatetranslateplan, level)) ==
            sort(H2Trees.disaggregationnodes(trialdisaggregatetranslateplan, level))
    end
    @test sort(collect(keys(trialdisaggregatetranslateplan.translatingnodes))) ==
        sort(collect(keys(ptrialdisaggregatetranslateplan.translatingnodes)))
    for i in eachindex(trialdisaggregatetranslateplan.translatingnodes)
        for key in keys(trialdisaggregatetranslateplan.translatingnodes[i])
            @test sort(trialdisaggregatetranslateplan.translatingnodes[i][key]) ==
                sort(ptrialdisaggregatetranslateplan.translatingnodes[i][key])
        end
    end
end

@testset "Petrov Plan" begin
    λ = 1.0

    m = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "sphere6.in")
    )
    m1 = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "spherewithcenter14.in")
    )
    m2 = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "spherewithcenter15.in")
    )
    m3 = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "spherewithcenter16.in")
    )

    for mx in [m, m2, m3]
        X = raviartthomas(mx)
        for my in [m, m2, m3]
            Y = raviartthomas(my)
            tree = buildtree(
                X,
                Y;
                builder=BlockTreeBuilder(;
                    test=TwoNTreeBuilder(; minhalfsize=λ / 10, minvalues=0),
                    trial=TwoNTreeBuilder(; minhalfsize=λ / 10, minvalues=0),
                ),
            )
            testtree = H2Trees.testtree(tree)
            trialtree = H2Trees.trialtree(tree)

            trialaggregateplan = H2Trees.AggregatePlan(
                trialtree, H2Trees.blockinteractions(H2Trees.BlockTree(testtree, trialtree))
            )
            testdisaggregatetranslateplan = H2Trees.DisaggregateTranslatePlan(
                testtree,
                trialtree,
                H2Trees.blockinteractions(H2Trees.BlockTree(testtree, trialtree)),
            )
            testaggregatetranslateplan = H2Trees.AggregateTranslatePlan(
                testtree,
                trialtree,
                H2Trees.blockinteractions(H2Trees.BlockTree(trialtree, testtree)),
            )
            trialdisaggregateplan = H2Trees.DisaggregatePlan(
                trialtree, H2Trees.blockinteractions(H2Trees.BlockTree(trialtree, testtree))
            )

            aggregateallplans = H2Trees.buildplans(
                tree;
                builder=H2Trees.PlanBuilder(
                    aggregatenode=H2Trees.aggregateallnodes(),
                    aggregationmode=H2Trees.AggregateMode(),
                ),
            )
            @test sum(aggregateallplans.trialaggregationplan.storenode) ==
                length(trialtree.nodes)

            aggregaterootplans = H2Trees.buildplans(
                tree;
                builder=H2Trees.PlanBuilder(
                    aggregatenode=H2Trees.aggregaterootonly(),
                    aggregationmode=H2Trees.AggregateMode(),
                ),
            )
            @test H2Trees.aggregaterootonly()(tree)(
                testtree, trialtree, H2Trees.root(trialtree)
            )
            @test sum(aggregaterootplans.trialaggregationplan.storenode) == 1
            aggregaterootplans.trialaggregationplan.storenode[H2Trees.root(trialtree)] == 1
            plans = H2Trees.buildplans(
                tree;
                builder=H2Trees.PlanBuilder(
                    aggregatenode=nothing, aggregationmode=H2Trees.AggregateMode()
                ),
            )

            @test plans isa H2Trees.PlanSet
            @test H2Trees.ispetrov(plans)
            @test !H2Trees.isgalerkin(plans)
            @test H2Trees.tree(plans) === tree
            @test H2Trees.testtree(plans) === testtree
            @test H2Trees.trialtree(plans) === trialtree
            @test H2Trees.mintranslationlevel(plans) == plans.mintranslationlevel
            @test hasproperty(plans, :tree)
            @test hasproperty(plans, :family)
            @test H2Trees.planfamily(plans) isa H2Trees.PetrovPlanFamily
            @test :mintranslationlevel in keys(plans)
            @test plans[:mintranslationlevel] == plans.mintranslationlevel
            @test NamedTuple(plans) == (
                testaggregationplan=plans.testaggregationplan,
                trialaggregationplan=plans.trialaggregationplan,
                testdisaggregationplan=plans.testdisaggregationplan,
                trialdisaggregationplan=plans.trialdisaggregationplan,
                relevantlevels=plans.relevantlevels,
                mintranslationlevel=plans.mintranslationlevel,
            )
            @test (; plans...) == NamedTuple(plans)
            @test merge((before=:before,), plans) ==
                merge((before=:before,), NamedTuple(plans))
            @test merge(plans, (after=:after,)) == merge(NamedTuple(plans), (after=:after,))
            @test H2Trees.ownedtree(plans.testdisaggregationplan) === testtree
            @test H2Trees.receivingtree(plans, plans.testdisaggregationplan) === testtree
            @test H2Trees.translatingtree(plans, plans.testdisaggregationplan) === trialtree
            @test H2Trees.receivingtree(tree, plans.testaggregationplan) === trialtree
            @test H2Trees.translatingtree(tree, plans.testaggregationplan) === testtree

            builtplans = H2Trees.buildplans(
                tree;
                builder=H2Trees.PlanBuilder(;
                    aggregationmode=H2Trees.AggregateMode(), isnear=H2Trees.isnear()
                ),
            )
            @test builtplans isa H2Trees.PlanSet
            @test H2Trees.ispetrov(builtplans)
            @test H2Trees.relevantlevels(builtplans) == H2Trees.relevantlevels(plans)

            ptrialaggregateplan = plans.trialaggregationplan
            ptestdisaggregatetranslateplan = plans.testdisaggregationplan
            ptestaggregatetranslateplan = plans.testaggregationplan
            ptrialdisaggregateplan = plans.trialdisaggregationplan

            @test ptrialaggregateplan.levels == trialaggregateplan.levels
            @test ptrialaggregateplan.storenode == trialaggregateplan.storenode
            @test ptrialaggregateplan.tree == trialaggregateplan.tree
            @test ptrialaggregateplan.rootoffset == trialaggregateplan.rootoffset
            for level in trialaggregateplan.levels
                @test sort(H2Trees.aggregationnodes(ptrialaggregateplan, level)) ==
                    sort(H2Trees.aggregationnodes(trialaggregateplan, level))
            end

            @test ptestdisaggregatetranslateplan.levels ==
                testdisaggregatetranslateplan.levels
            @test ptestdisaggregatetranslateplan.isdisaggregationnode ==
                testdisaggregatetranslateplan.isdisaggregationnode
            @test ptestdisaggregatetranslateplan.tree == testdisaggregatetranslateplan.tree
            @test ptestdisaggregatetranslateplan.rootoffset ==
                testdisaggregatetranslateplan.rootoffset
            for level in testdisaggregatetranslateplan.levels
                @test sort(
                    H2Trees.disaggregationnodes(ptestdisaggregatetranslateplan, level)
                ) == sort(
                    H2Trees.disaggregationnodes(testdisaggregatetranslateplan, level)
                )
            end
            @test sort(collect(keys(testdisaggregatetranslateplan.translatingnodes))) ==
                sort(collect(keys(ptestdisaggregatetranslateplan.translatingnodes)))
            for i in eachindex(testdisaggregatetranslateplan.translatingnodes)
                for key in keys(testdisaggregatetranslateplan.translatingnodes[i])
                    @test sort(testdisaggregatetranslateplan.translatingnodes[i][key]) ==
                        sort(ptestdisaggregatetranslateplan.translatingnodes[i][key])
                end
            end

            @test ptestaggregatetranslateplan.levels == testaggregatetranslateplan.levels
            @test ptestaggregatetranslateplan.rootoffset ==
                testaggregatetranslateplan.rootoffset
            @test ptestaggregatetranslateplan.tree == testaggregatetranslateplan.tree
            for level in testaggregatetranslateplan.levels
                @test sort(H2Trees.aggregationnodes(ptestaggregatetranslateplan, level)) ==
                    sort(H2Trees.aggregationnodes(testaggregatetranslateplan, level))
            end
            for i in eachindex(testaggregatetranslateplan.receivingnodes)
                for key in keys(testaggregatetranslateplan.receivingnodes[i])
                    @test sort(testaggregatetranslateplan.receivingnodes[i][key]) ==
                        sort(ptestaggregatetranslateplan.receivingnodes[i][key])
                end
            end

            @test ptrialdisaggregateplan.levels == trialdisaggregateplan.levels
            @test ptrialdisaggregateplan.storenode == trialdisaggregateplan.storenode
            @test ptrialdisaggregateplan.tree == trialdisaggregateplan.tree
            @test ptrialdisaggregateplan.rootoffset == trialdisaggregateplan.rootoffset
            for level in trialdisaggregateplan.levels
                @test sort(H2Trees.disaggregationnodes(ptrialdisaggregateplan, level)) ==
                    sort(H2Trees.disaggregationnodes(trialdisaggregateplan, level))
            end

            trialaggregatetranslateplan = H2Trees.AggregateTranslatePlan(
                trialtree,
                testtree,
                H2Trees.blockinteractions(H2Trees.BlockTree(testtree, trialtree)),
            )
            testdisaggregateplan = H2Trees.DisaggregatePlan(
                testtree, H2Trees.blockinteractions(H2Trees.BlockTree(testtree, trialtree))
            )
            testaggregateplan = H2Trees.AggregatePlan(
                testtree, H2Trees.blockinteractions(H2Trees.BlockTree(trialtree, testtree))
            )
            trialdisaggregatetranslateplan = H2Trees.DisaggregateTranslatePlan(
                trialtree,
                testtree,
                H2Trees.blockinteractions(H2Trees.BlockTree(trialtree, testtree)),
            )

            plans = H2Trees.buildplans(
                tree;
                builder=H2Trees.PlanBuilder(
                    aggregatenode=nothing, aggregationmode=H2Trees.AggregateTranslateMode()
                ),
            )
            ptrialaggregatetranslateplan = plans.trialaggregationplan
            ptestdisaggregateplan = plans.testdisaggregationplan
            ptestaggregateplan = plans.testaggregationplan
            ptrialdisaggregatetranslateplan = plans.trialdisaggregationplan

            @test H2Trees.receivingtree(plans, plans.trialaggregationplan) === testtree
            @test H2Trees.translatingtree(plans, plans.trialaggregationplan) === trialtree
            @test H2Trees.receivingtree(tree, plans.trialdisaggregationplan) === trialtree
            @test H2Trees.translatingtree(tree, plans.trialdisaggregationplan) === testtree

            @test ptrialaggregatetranslateplan.levels == trialaggregatetranslateplan.levels
            @test ptrialaggregatetranslateplan.rootoffset ==
                trialaggregatetranslateplan.rootoffset
            @test ptrialaggregatetranslateplan.tree == trialaggregatetranslateplan.tree
            for level in trialaggregatetranslateplan.levels
                @test sort(H2Trees.aggregationnodes(ptrialaggregatetranslateplan, level)) ==
                    sort(H2Trees.aggregationnodes(trialaggregatetranslateplan, level))
            end
            for i in eachindex(trialaggregatetranslateplan.receivingnodes)
                for key in keys(trialaggregatetranslateplan.receivingnodes[i])
                    @test sort(trialaggregatetranslateplan.receivingnodes[i][key]) ==
                        sort(ptrialaggregatetranslateplan.receivingnodes[i][key])
                end
            end

            @test ptestdisaggregateplan.levels == testdisaggregateplan.levels
            @test ptestdisaggregateplan.storenode == testdisaggregateplan.storenode
            @test ptestdisaggregateplan.tree == testdisaggregateplan.tree
            @test ptestdisaggregateplan.rootoffset == testdisaggregateplan.rootoffset
            for level in testdisaggregateplan.levels
                @test sort(H2Trees.disaggregationnodes(ptestdisaggregateplan, level)) ==
                    sort(H2Trees.disaggregationnodes(testdisaggregateplan, level))
            end

            @test ptestaggregateplan.levels == testaggregateplan.levels
            @test ptestaggregateplan.storenode == testaggregateplan.storenode
            @test ptestaggregateplan.tree == testaggregateplan.tree
            @test ptestaggregateplan.rootoffset == testaggregateplan.rootoffset
            for level in testaggregateplan.levels
                @test sort(H2Trees.aggregationnodes(ptestaggregateplan, level)) ==
                    sort(H2Trees.aggregationnodes(testaggregateplan, level))
            end

            @test ptrialdisaggregatetranslateplan.levels ==
                trialdisaggregatetranslateplan.levels
            @test ptrialdisaggregatetranslateplan.isdisaggregationnode ==
                trialdisaggregatetranslateplan.isdisaggregationnode
            @test ptrialdisaggregatetranslateplan.tree ==
                trialdisaggregatetranslateplan.tree
            @test ptrialdisaggregatetranslateplan.rootoffset ==
                trialdisaggregatetranslateplan.rootoffset
            for level in trialdisaggregatetranslateplan.levels
                @test sort(
                    H2Trees.disaggregationnodes(ptrialdisaggregatetranslateplan, level)
                ) == sort(
                    H2Trees.disaggregationnodes(trialdisaggregatetranslateplan, level)
                )
            end
            @test sort(collect(keys(trialdisaggregatetranslateplan.translatingnodes))) ==
                sort(collect(keys(ptrialdisaggregatetranslateplan.translatingnodes)))
            for i in eachindex(trialdisaggregatetranslateplan.translatingnodes)
                for key in keys(trialdisaggregatetranslateplan.translatingnodes[i])
                    @test sort(trialdisaggregatetranslateplan.translatingnodes[i][key]) ==
                        sort(ptrialdisaggregatetranslateplan.translatingnodes[i][key])
                end
            end
        end
    end
end

@testset "PlanBuilder(checkadmissibility=true)" begin
    # The builder's own validation hook. It is documented, defaults to `false`, and had never
    # run: nothing in the suite constructed a `PlanBuilder` with it enabled, so neither the
    # success path nor the `error` on a bad report was ever taken.
    points = [SVector(0.3 * i, 0.3 * j, 0.3 * k) for i in 0:5 for j in 0:5 for k in 0:5]
    tree = H2Trees.buildtree(points; builder=H2Trees.TwoNTreeBuilder(; minvalues=4))

    checked = H2Trees.buildplans(
        tree; builder=H2Trees.PlanBuilder(; checkadmissibility=true)
    )
    plain = H2Trees.buildplans(tree)
    # Enabling the check must not change what is built, only whether it is validated.
    @test H2Trees.relevantlevels(checked) == H2Trees.relevantlevels(plain)
    @test checked.trialaggregationplan.storenode == plain.trialaggregationplan.storenode

    # And it must actually be able to fail. A near predicate far wider than the one the plans
    # were built with reclassifies scheduled far pairs as near, which is exactly the
    # "translating a touching pair" defect `checkadmissibility` exists to catch. Building with
    # the wide predicate throughout would just produce different (still consistent) plans, so
    # the check is handed the wide predicate while the plans keep the default one.
    calls = Ref(0)
    changingnear =
        tree -> begin
            calls[] += 1
            return H2Trees.isnear(; additionalbufferboxes=calls[] == 1 ? 0 : 4)(tree)
        end
    widened = H2Trees.PlanBuilder(; isnear=changingnear, checkadmissibility=true)
    @test_throws ErrorException H2Trees.buildplans(tree; builder=widened)
end

@testset "PlanSet uses the stored interactions" begin
    @test PlanBuilder().aggregatenode === nothing
    points = [SVector(cos(i), sin(i), 0.01i) for i in 1:97]
    for builder in (
        TwoNTreeBuilder(; minvalues=5, root=7),
        KMeansTreeBuilder(;
            minvalues=5,
            numberofclusters=4,
            updateradii=H2Trees.unsafemaxradiusboundingsphere,
            splitterkwargs=(; n_threads=1, rng=MersenneTwister(1234)),
        ),
    )
        test = buildtree(points; builder)
        trial = buildtree(points[1:61]; builder)
        for input in (test, BlockTree(test, trial)),
            mode in (AggregateMode(), AggregateTranslateMode())

            bindings, evaluations = Ref(0), Ref(0)
            criterion = context -> begin
                bindings[] += 1
                predicate = H2Trees.isnear()(context)
                return (args...) -> begin
                    evaluations[] += 1
                    return predicate(args...)
                end
            end
            interactions = blockinteractions(input; isnear=criterion)
            expectedcalls = evaluations[]
            bindings[] = 0
            evaluations[] = 0
            plans = @inferred buildplans(
                input; builder=PlanBuilder(; isnear=criterion, aggregationmode=mode)
            )
            @test bindings[] == 1
            @test evaluations[] == expectedcalls
            @test blockinteractions(plans) === plans.blockinteractions
            @test hasproperty(plans, :blockinteractions)
            @test !haskey(NamedTuple(plans), :blockinteractions)
            @test sort(collect(plans.blockinteractions)) == sort(collect(interactions))

            # Both MVP directions use exactly the precomputed well-separated pairs.
            for (aggregation, disaggregation, expectedpairs) in (
                (
                    plans.trialaggregationplan,
                    plans.testdisaggregationplan,
                    interactions.wellseparated,
                ),
                (
                    plans.testaggregationplan,
                    plans.trialdisaggregationplan,
                    [(b, a) for (a, b) in interactions.wellseparated],
                ),
            )
                plan = H2Trees.translatingplan(aggregation, disaggregation)
                pairs = [
                    (receiving, translating) for level in H2Trees.levels(plan) for
                    receiving in H2Trees.receivingnodes(plan, level) for
                    translating in H2Trees.translatingnodes(plan, receiving, level)
                ]
                @test sort(pairs) == sort(expectedpairs)
            end
            if mode isa AggregateMode
                owner = H2Trees.tree(plans.trialaggregationplan)
                flags = zeros(Bool, H2Trees.numberofnodes(owner))
                for (_, translatingnode) in interactions.wellseparated
                    flags[translatingnode - H2Trees.root(owner) + 1] = true
                end
                @test plans.trialdisaggregationplan.storenode == flags
            end
        end
    end
end

@testset "Galerkin-symmetric interactions give the same plans" begin
    points = [SVector(cos(i), sin(i), 0.01i) for i in 1:97]
    for builder in (
            TwoNTreeBuilder(; minvalues=5, root=7),
            KMeansTreeBuilder(;
                minvalues=5,
                numberofclusters=4,
                splitterkwargs=(; n_threads=1, rng=MersenneTwister(1234)),
            ),
        ),
        mode in (AggregateMode(), AggregateTranslateMode()),
        aggregatenode in (nothing, H2Trees.aggregateallnodes())

        tree = buildtree(points; builder)
        for input in (tree, BlockTree(tree, tree))
            full = blockinteractions(input)
            half = blockinteractions(input; galerkinsymmetric=true)
            @test length(half.wellseparated) < length(full.wellseparated)
            expected = H2Trees._blockplans(input, full, aggregatenode, mode)
            actual = H2Trees._blockplans(input, half, aggregatenode, mode)
            expected = (expected..., H2Trees.adjointplans(expected...)...)
            actual = (actual..., H2Trees.adjointplans(actual...)...)
            for (actualplan, expectedplan) in zip(actual, expected)
                @test typeof(actualplan) === typeof(expectedplan)
                @test actualplan.levels == expectedplan.levels
                @test sort.(actualplan.nodes) == sort.(expectedplan.nodes)
                flag = if actualplan isa AggregateTranslatePlan
                    :istranslatingnode
                elseif actualplan isa DisaggregateTranslatePlan
                    :isdisaggregationnode
                else
                    :storenode
                end
                @test getproperty(actualplan, flag) == getproperty(expectedplan, flag)
                if H2Trees.istranslatingplan(actualplan)
                    pairs = [
                        sort([
                            (level, receiving, translating) for
                            level in H2Trees.levels(plan) for
                            receiving in H2Trees.receivingnodes(plan, level) for
                            translating in H2Trees.translatingnodes(plan, receiving, level)
                        ]) for plan in (actualplan, expectedplan)
                    ]
                    @test pairs[1] == pairs[2]
                end
            end
        end
        full = blockinteractions(tree)
        half = blockinteractions(tree; galerkinsymmetric=true)
        for constructor in (AggregatePlan, DisaggregatePlan)
            actualplan, expectedplan = constructor(tree, half), constructor(tree, full)
            @test actualplan.levels == expectedplan.levels
            @test sort.(actualplan.nodes) == sort.(expectedplan.nodes)
            @test actualplan.storenode == expectedplan.storenode
        end
    end

    # A symmetric partition mirrors pairs within one tree, so two different trees are rejected.
    test = buildtree(points; builder=TwoNTreeBuilder(; minvalues=5))
    trial = buildtree(points[1:61]; builder=TwoNTreeBuilder(; minvalues=5))
    interactions = blockinteractions(BlockTree(test, trial))
    symmetric = BlockInteractions(interactions.near, interactions.wellseparated, true)
    @test_throws ArgumentError DisaggregateTranslatePlan(test, trial, symmetric)
    @test_throws ArgumentError AggregateTranslatePlan(trial, test, symmetric)
end
