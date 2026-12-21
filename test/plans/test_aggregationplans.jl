using Test
using BEAST, CompScienceMeshes
using StaticArrays
using LinearAlgebra
using H2Trees

@testset "Aggregation Plan" begin
    λ = 1.0
    m = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "sphere6.in")
    )
    X = raviartthomas(m)
    root = 2
    tree = buildtree(
        X; builder=TwoNTreeBuilder(; minhalfsize=λ / 10, minvalues=0, root=root)
    )

    aggregationplan = H2Trees.AggregatePlan(tree, H2Trees.AggregateAllNodesFunctor())
    storenodefunctor = H2Trees.StoreNodeFunctor(aggregationplan)
    storenonodefunctor = H2Trees.StoreNoNodeFunctor(aggregationplan)
    for node in H2Trees.DepthFirstIterator(tree)
        @test H2Trees.storenode(aggregationplan, node)
        @test storenodefunctor(node) == H2Trees.storenode(aggregationplan, node)
        @test !storenonodefunctor(node)
    end

    @test aggregationplan.levels == reverse(H2Trees.levels(tree))
    aggregationnodes = reverse(H2Trees.nodesatlevel(tree))
    for (i, nodes) in enumerate(aggregationnodes)
        @test sort(aggregationplan.nodes[i]) == sort(nodes)
    end

    aggregationplan = H2Trees.AggregatePlan(tree, H2Trees.AggregateOnlyRootFunctor(tree))
    @test aggregationplan.levels == reverse(H2Trees.levels(tree))
    for (i, nodes) in enumerate(aggregationnodes)
        @test sort(aggregationplan.nodes[i]) == sort(nodes)
    end

    storenodefunctor = H2Trees.StoreNodeFunctor(aggregationplan)
    storenonodefunctor = H2Trees.StoreNoNodeFunctor(aggregationplan)
    for node in H2Trees.DepthFirstIterator(tree)
        @test storenodefunctor(node) == H2Trees.storenode(aggregationplan, node)
        @test !storenonodefunctor(node)
        if node == root
            @test H2Trees.storenode(aggregationplan, node)

        else
            @test !H2Trees.storenode(aggregationplan, node)
        end
    end

    for level in H2Trees.aggregationlevels(aggregationplan)
        @test unique(H2Trees.aggregationnodes(aggregationplan, level)) ==
            H2Trees.aggregationnodes(aggregationplan, level)
        for node in H2Trees.aggregationnodes(aggregationplan, level)
            @test H2Trees.level(tree, node) == level

            aggregationnode = false

            if H2Trees.root(tree) == node
                @test H2Trees.storenode(aggregationplan, node)
                aggregationnode = true
            else
                for parent in H2Trees.ParentUpwardsIterator(tree, node)
                    if H2Trees.root(tree) == parent
                        aggregationnode = true
                        break
                    end
                end
            end

            @test aggregationnode
        end
    end

    interactions = H2Trees.blockinteractions(tree; isnear=H2Trees.isnear())

    aggregationplan = H2Trees.AggregatePlan(tree, interactions)
    translating = Set(
        translatingnode for (_, translatingnode) in interactions.wellseparated
    )

    for node in H2Trees.DepthFirstIterator(tree, root)
        if node in translating
            @test H2Trees.storenode(aggregationplan, node)
        else
            @test !H2Trees.storenode(aggregationplan, node)
        end
    end

    for level in H2Trees.aggregationlevels(aggregationplan)
        @test unique(H2Trees.aggregationnodes(aggregationplan, level)) ==
            H2Trees.aggregationnodes(aggregationplan, level)
        for node in H2Trees.aggregationnodes(aggregationplan, level)
            @test H2Trees.level(tree, node) == level

            aggregationnode = false

            if node in translating
                @test H2Trees.storenode(aggregationplan, node)
                aggregationnode = true
            else
                for parent in H2Trees.ParentUpwardsIterator(tree, node)
                    if parent in translating
                        aggregationnode = true
                        break
                    end
                end
            end

            @test aggregationnode
        end
    end

    @test H2Trees.rootoffset(aggregationplan) == 1

    @test H2Trees.mintranslationlevel(H2Trees.buildplans(tree)) ==
        H2Trees.minaggregationlevel(aggregationplan) ==
        3

    m1 = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "spherewithcenter8.in")
    )
    m2 = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "spherewithcenter9.in")
    )
    m3 = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "spherewithcenter10.in")
    )

    for mx in [m, m1, m2, m3]
        X = raviartthomas(mx)
        for my in [m, m1, m2, m3]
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

            @test_throws ArgumentError H2Trees.AggregatePlan(
                tree, H2Trees.AggregateAllNodesFunctor()
            )

            interactions = H2Trees.blockinteractions(H2Trees.BlockTree(testtree, trialtree))

            trialaggregationplan = H2Trees.AggregatePlan(trialtree, interactions)
            translating = Set(
                translatingnode for (_, translatingnode) in interactions.wellseparated
            )

            for trialnode in H2Trees.DepthFirstIterator(trialtree, H2Trees.root(trialtree))
                if trialnode in translating
                    @test H2Trees.storenode(trialaggregationplan, trialnode)
                else
                    @test !H2Trees.storenode(trialaggregationplan, trialnode)
                end
            end

            for level in H2Trees.aggregationlevels(trialaggregationplan)
                @test unique(H2Trees.aggregationnodes(trialaggregationplan, level)) ==
                    H2Trees.aggregationnodes(trialaggregationplan, level)

                for trialnode in H2Trees.aggregationnodes(trialaggregationplan, level)
                    @test H2Trees.level(trialtree, trialnode) == level

                    aggregationnode = false
                    if trialnode in translating
                        @test H2Trees.storenode(trialaggregationplan, trialnode)
                        aggregationnode = true
                    else
                        for parent in H2Trees.ParentUpwardsIterator(trialtree, trialnode)
                            if parent in translating
                                aggregationnode = true
                                break
                            end
                        end
                    end

                    @test aggregationnode
                end
            end

            @test H2Trees.rootoffset(trialaggregationplan) == H2Trees.root(trialtree) - 1

            interactions = H2Trees.blockinteractions(H2Trees.BlockTree(trialtree, testtree))

            testaggregationplan = H2Trees.AggregatePlan(testtree, interactions)
            translating = Set(
                translatingnode for (_, translatingnode) in interactions.wellseparated
            )

            for testnode in H2Trees.DepthFirstIterator(testtree, H2Trees.root(testtree))
                if testnode in translating
                    @test H2Trees.storenode(testaggregationplan, testnode)
                else
                    @test !H2Trees.storenode(testaggregationplan, testnode)
                end
            end

            for level in H2Trees.aggregationlevels(testaggregationplan)
                @test unique(H2Trees.aggregationnodes(testaggregationplan, level)) ==
                    H2Trees.aggregationnodes(testaggregationplan, level)

                for testnode in H2Trees.aggregationnodes(testaggregationplan, level)
                    @test H2Trees.level(testtree, testnode) == level

                    aggregationnode = false
                    if testnode in translating
                        @test H2Trees.storenode(testaggregationplan, testnode)
                        aggregationnode = true
                    else
                        for parent in H2Trees.ParentUpwardsIterator(testtree, testnode)
                            if parent in translating
                                aggregationnode = true
                                break
                            end
                        end
                    end

                    @test aggregationnode
                end
            end

            @test H2Trees.rootoffset(testaggregationplan) == H2Trees.root(testtree) - 1
        end
    end
end

@testset "Aggregate Translate Plan" begin
    λ = 1.0
    m = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "sphere6.in")
    )
    X = raviartthomas(m)
    tree = buildtree(
        X;
        builder=TwoNTreeBuilder(;
            minhalfsize=λ / 10, minvalues=0, protrusion=NoProtrusionCheck()
        ),
    )

    interactions = H2Trees.blockinteractions(tree; isnear=H2Trees.isnear())
    aggregatetranslateplan = H2Trees.AggregateTranslatePlan(tree, interactions)

    for level in H2Trees.aggregationlevels(aggregatetranslateplan)
        for node in H2Trees.aggregationnodes(aggregatetranslateplan, level)
            @test H2Trees.istranslatingnode(aggregatetranslateplan, node)
        end
    end

    compatibleplan = H2Trees.AggregateTranslatePlan(
        H2Trees.receivingnodes(aggregatetranslateplan),
        H2Trees.nodes(aggregatetranslateplan),
        H2Trees.levels(aggregatetranslateplan),
        aggregatetranslateplan.istranslatingnode,
        H2Trees.rootoffset(aggregatetranslateplan),
        H2Trees.tree(aggregatetranslateplan),
    )
    @test compatibleplan.receivingnodes_by_level ==
        aggregatetranslateplan.receivingnodes_by_level
    refreshlevel = first(H2Trees.aggregationlevels(compatibleplan))
    refreshlevelid = H2Trees.leveltolevelid(compatibleplan, refreshlevel)
    refreshdict = H2Trees.receivingnodes(compatibleplan)[refreshlevelid]
    refreshnode = maximum(collect(keys(refreshdict))) + 1
    refreshdict[refreshnode] = Int[]
    @test refreshnode ∉ H2Trees.receivingnodes(compatibleplan, refreshlevel)
    @test H2Trees.refreshreceivingnodes!(compatibleplan) === compatibleplan
    @test refreshnode in H2Trees.receivingnodes(compatibleplan, refreshlevel)
    delete!(refreshdict, refreshnode)
    H2Trees.refreshreceivingnodes!(compatibleplan)
    @test refreshnode ∉ H2Trees.receivingnodes(compatibleplan, refreshlevel)

    disaggregationplan = H2Trees.DisaggregateTranslatePlan(tree, interactions)

    interactions = H2Trees.blockinteractions(tree; isnear=H2Trees.isnear())

    aggregateplan = H2Trees.AggregatePlan(tree, interactions)

    @test H2Trees.aggregationlevels(aggregatetranslateplan) ==
        H2Trees.aggregationlevels(aggregateplan)

    @test H2Trees.rootoffset(aggregatetranslateplan) == H2Trees.rootoffset(aggregateplan)
    @test H2Trees.minaggregationlevel(aggregatetranslateplan) ==
        H2Trees.minaggregationlevel(aggregateplan)
    @test H2Trees.mintranslationlevel(aggregatetranslateplan) ==
        H2Trees.mintranslationlevel(disaggregationplan)

    for level in H2Trees.aggregationlevels(aggregatetranslateplan)
        @test sort(H2Trees.aggregationnodes(aggregatetranslateplan, level)) ==
            sort(H2Trees.aggregationnodes(aggregateplan, level))
        @test sort(H2Trees.receivingnodes(aggregatetranslateplan, level)) == sort(
            collect(
                keys(
                    H2Trees.receivingnodes(aggregatetranslateplan)[H2Trees.leveltolevelid(
                        aggregatetranslateplan, level
                    )],
                ),
            ),
        )
    end

    N = length(H2Trees.aggregationlevels(aggregatetranslateplan))
    for i in eachindex(disaggregationplan.nodes)
        tfd = H2Trees.translatingnodes(disaggregationplan)[i]
        tfa = H2Trees.receivingnodes(aggregatetranslateplan)[N - i + 1]

        for k in keys(tfd)
            @test sort(tfd[k]) == sort(tfa[k])
        end
    end

    for level in H2Trees.aggregationlevels(aggregatetranslateplan)
        @test sort(H2Trees.aggregationnodes(aggregatetranslateplan, level)) ==
            sort(H2Trees.disaggregationnodes(disaggregationplan, level))
    end

    N = length(H2Trees.aggregationlevels(aggregatetranslateplan))
    for i in eachindex(disaggregationplan.nodes)
        tfd = H2Trees.translatingnodes(disaggregationplan)[i]
        tfa = H2Trees.receivingnodes(aggregatetranslateplan)[N - i + 1]

        for k in keys(tfd)
            @test sort(tfd[k]) == sort(tfa[k])
        end
    end

    m1 = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "spherewithcenter8.in")
    )
    m2 = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "spherewithcenter9.in")
    )
    m3 = CompScienceMeshes.readmesh(
        joinpath(pkgdir(H2Trees), "test", "assets", "in", "spherewithcenter10.in")
    )
    for mx in [m, m1, m2, m3]
        X = raviartthomas(mx)
        for my in [m, m1, m2, m3]
            Y = raviartthomas(my)
            tree = buildtree(
                X,
                Y;
                builder=BlockTreeBuilder(;
                    test=TwoNTreeBuilder(;
                        minhalfsize=λ / 10, minvalues=0, protrusion=NoProtrusionCheck()
                    ),
                    trial=TwoNTreeBuilder(;
                        minhalfsize=λ / 10, minvalues=0, protrusion=NoProtrusionCheck()
                    ),
                ),
            )
            testtree = H2Trees.testtree(tree)
            trialtree = H2Trees.trialtree(tree)

            @test_throws ArgumentError H2Trees.AggregateTranslatePlan(
                tree, H2Trees.blockinteractions(tree)
            )

            interactions = H2Trees.blockinteractions(H2Trees.BlockTree(testtree, trialtree))
            trialaggregatetranslateplan = H2Trees.AggregateTranslatePlan(
                trialtree, testtree, interactions
            )
            translating = Set(
                translatingnode for (_, translatingnode) in interactions.wellseparated
            )

            for level in H2Trees.aggregationlevels(trialaggregatetranslateplan)
                for node in H2Trees.aggregationnodes(trialaggregatetranslateplan, level)
                    if H2Trees.istranslatingnode(trialaggregatetranslateplan, node)
                        @test node in translating
                    else
                        @test node ∉ translating
                    end
                end
            end

            testaggregatetranslateplan = H2Trees.AggregateTranslatePlan(
                testtree,
                trialtree,
                H2Trees.blockinteractions(H2Trees.BlockTree(trialtree, testtree)),
            )

            trialaggregateplan = H2Trees.AggregatePlan(
                trialtree, H2Trees.blockinteractions(H2Trees.BlockTree(testtree, trialtree))
            )

            testaggregateplan = H2Trees.AggregatePlan(
                testtree, H2Trees.blockinteractions(H2Trees.BlockTree(trialtree, testtree))
            )

            trialdisaggregationplan = H2Trees.DisaggregateTranslatePlan(
                trialtree,
                testtree,
                H2Trees.blockinteractions(H2Trees.BlockTree(trialtree, testtree)),
            )
            testdisaggregationplan = H2Trees.DisaggregateTranslatePlan(
                testtree,
                trialtree,
                H2Trees.blockinteractions(H2Trees.BlockTree(testtree, trialtree)),
            )

            @test_throws ArgumentError H2Trees.DisaggregateTranslatePlan(
                tree, H2Trees.blockinteractions(tree)
            )

            @test H2Trees.aggregationlevels(trialaggregatetranslateplan) ==
                H2Trees.aggregationlevels(trialaggregateplan)
            @test H2Trees.aggregationlevels(testaggregatetranslateplan) ==
                H2Trees.aggregationlevels(testaggregateplan)

            @test H2Trees.rootoffset(trialaggregatetranslateplan) ==
                H2Trees.rootoffset(trialaggregateplan)
            @test H2Trees.rootoffset(testaggregatetranslateplan) ==
                H2Trees.rootoffset(testaggregateplan)

            @test H2Trees.minaggregationlevel(trialaggregatetranslateplan) ==
                H2Trees.minaggregationlevel(trialaggregateplan)

            @test H2Trees.minaggregationlevel(testaggregatetranslateplan) ==
                H2Trees.minaggregationlevel(testaggregateplan)

            @test H2Trees.mintranslationlevel(trialaggregatetranslateplan) ==
                H2Trees.mintranslationlevel(trialdisaggregationplan)
            @test H2Trees.mintranslationlevel(testaggregatetranslateplan) ==
                H2Trees.mintranslationlevel(testdisaggregationplan)

            for level in H2Trees.aggregationlevels(trialaggregatetranslateplan)
                @test sort(H2Trees.aggregationnodes(trialaggregatetranslateplan, level)) ==
                    sort(H2Trees.aggregationnodes(trialaggregateplan, level))
            end

            for level in H2Trees.aggregationlevels(testaggregatetranslateplan)
                @test sort(H2Trees.aggregationnodes(testaggregatetranslateplan, level)) ==
                    sort(H2Trees.aggregationnodes(testaggregateplan, level))
            end

            N = length(H2Trees.aggregationlevels(trialaggregatetranslateplan))
            for i in eachindex(testdisaggregationplan.nodes)
                tfd = H2Trees.translatingnodes(testdisaggregationplan)[i]
                tfa = H2Trees.receivingnodes(trialaggregatetranslateplan)[N - i + 1]

                for k in keys(tfd)
                    @test sort(tfd[k]) == sort(tfa[k])
                end
            end

            N = length(H2Trees.aggregationlevels(testaggregatetranslateplan))
            for i in eachindex(trialdisaggregationplan.nodes)
                tfd = H2Trees.translatingnodes(trialdisaggregationplan)[i]
                tfa = H2Trees.receivingnodes(testaggregatetranslateplan)[N - i + 1]

                for k in keys(tfd)
                    @test sort(tfd[k]) == sort(tfa[k])
                end
            end
        end
    end
end
