module TestBlockInteractions

using Test, H2Trees, StaticArrays, ParallelKMeans, Random
using H2Trees: root, children, values, leaves

@testset "Near/well-separated traversal and compact storage" begin
    angle = pi * (3 - sqrt(5.0))
    points, trials = [
        [
            SVector(sqrt(1 - z^2) * cos(i * angle), sqrt(1 - z^2) * sin(i * angle), z) for
            i in 1:n for z in (1 - 2 * (i - 0.5) / n,)
        ] for n in (97, 37)
    ]
    trials .+= Ref(SVector(0.13, 0.07, 0.0))
    octree = buildtree(points; builder=TwoNTreeBuilder(; minvalues=5, root=5))
    trialtree = buildtree(trials; builder=TwoNTreeBuilder(; minvalues=5, root=13))
    kmeans = buildtree(
        points;
        builder=KMeansTreeBuilder(;
            minvalues=5,
            numberofclusters=4,
            splitterkwargs=(; n_threads=1, rng=MersenneTwister(1234)),
        ),
    )
    # Keep the original point-enclosing balls rather than forcing parent/child containment.
    unsafe = buildtree(
        points;
        builder=KMeansTreeBuilder(;
            minvalues=5,
            numberofclusters=4,
            updateradii=H2Trees.unsafemaxradiusboundingsphere,
            splitterkwargs=(; n_threads=1, rng=MersenneTwister(1234)),
        ),
    )
    @test any(H2Trees.DepthFirstIterator(unsafe)) do a
        any(children(unsafe, a)) do b
            return H2Trees.norm(H2Trees.center(unsafe, a) - H2Trees.center(unsafe, b)) +
                   H2Trees.radius(unsafe, b) > H2Trees.radius(unsafe, a) + 1e-12
        end
    end

    shiftednodes = [
        H2Trees.Node(
            node.data,
            iszero(node.nextsibling) ? 0 : node.nextsibling + 10,
            iszero(node.parent) ? 0 : node.parent + 10,
            iszero(node.firstchild) ? 0 : node.firstchild + 10,
        ) for node in unsafe.nodes
    ]
    shifted = H2Trees.BoundingBallTree(
        shiftednodes,
        root(unsafe) + 10,
        H2Trees.center(unsafe, root(unsafe)),
        H2Trees.radius(unsafe, root(unsafe)),
        [nodes .+ 10 for nodes in H2Trees.nodesatlevel(unsafe)],
    )
    for (test, trial) in (
        (octree, octree),
        (octree, trialtree),
        (kmeans, kmeans),
        (unsafe, unsafe),
        (shifted, shifted),
        (kmeans, shifted),
    )
        tree = BlockTree(test, trial)
        predicate = H2Trees.isnear()(tree)
        memberships = [copy(values(test, a)) for a in leaves(test)]
        reference = sort!(collect(blockinteractions(tree)))
        for symmetric in (test === trial ? (false, true) : (false,))
            interactions = @inferred blockinteractions(tree; galerkinsymmetric=symmetric)
            @test interactions isa BlockInteractions
            @test interactions.galerkinsymmetric == symmetric
            pairs = collect(interactions)
            if symmetric
                append!(pairs, [(b, a, far) for (a, b, far) in interactions if a != b])
            end
            @test sort!(pairs) == reference
            nearcounts = zeros(
                Int, H2Trees.numberofvalues(test), H2Trees.numberofvalues(trial)
            )
            wellseparatedcounts = zeros(Int, size(nearcounts))
            for (a, b, wellseparated) in interactions
                counts = wellseparated ? wellseparatedcounts : nearcounts
                for row in values(test, a), column in values(trial, b)
                    counts[row, column] += 1
                    if symmetric && a != b
                        counts[column, row] += 1
                    end
                end
            end
            # Every entry belongs to exactly one near or well-separated block.
            @test all(==(1), nearcounts + wellseparatedcounts)
            @test_throws BoundsError interactions[0]
            @test_throws BoundsError interactions[length(interactions) + 1]
            @test all(interactions) do (a, b, wellseparated)
                return wellseparated == (
                    H2Trees.level(test, a) == H2Trees.level(trial, b) &&
                    !predicate(test, trial, a, b)
                )
            end
            @test all(interactions.near) do (a, b)
                return H2Trees.isleaf(test, a) && H2Trees.isleaf(trial, b)
            end
            # As for the former well-separated filter, every pair of ancestors of a
            # well-separated pair is near.
            @test all(interactions.wellseparated) do (a, b)
                testparent, trialparent = H2Trees.parent(test, a), H2Trees.parent(trial, b)
                while !iszero(testparent) && !iszero(trialparent)
                    predicate(test, trial, testparent, trialparent) || return false
                    testparent = H2Trees.parent(test, testparent)
                    trialparent = H2Trees.parent(trial, trialparent)
                end
                return true
            end
        end
        @test memberships == [values(test, a) for a in leaves(test)]
    end
end

@testset "Starting regions, predicates, and symmetry" begin
    angle = pi * (3 - sqrt(5.0))
    points = [
        SVector(sqrt(1 - z^2) * cos(i * angle), sqrt(1 - z^2) * sin(i * angle), z) for
        i in 1:53 for z in (1 - 2 * (i - 0.5) / 53,)
    ]
    tree = buildtree(points; builder=TwoNTreeBuilder(; minvalues=5, root=7))
    blocktree = BlockTree(tree, tree)
    @test (@inferred blockinteractions(blocktree)) isa BlockInteractions
    @test (@inferred blockinteractions(tree)) isa BlockInteractions
    full = blockinteractions(blocktree)
    @test sort!(collect(blockinteractions(tree))) == sort!(collect(full))
    @test isempty(blockinteractions(tree; startpairs=NTuple{2,Int}[]))
    a = first(children(tree, root(tree)))
    one = blockinteractions(tree; startpairs=(a, a))
    expected = zeros(Int, 53, 53)
    expected[values(tree, a), values(tree, a)] .= 1
    half = blockinteractions(tree; startpairs=(a, a), galerkinsymmetric=true)
    for interactions in (one, half)
        counts = zeros(Int, 53, 53)
        pairs = collect(interactions)
        if interactions.galerkinsymmetric
            append!(pairs, [(b, a, far) for (a, b, far) in interactions if a != b])
        end
        @test sort!(pairs) == sort!(collect(one))
        for (a, b, _) in pairs, row in values(tree, a), column in values(tree, b)
            counts[row, column] += 1
        end
        @test counts == expected
    end

    for symmetric in (false, true)
        original = blockinteractions(tree; galerkinsymmetric=symmetric)
        nears = [(a, b) for (a, b, wellseparated) in original if !wellseparated]
        calls = Ref(0)
        wellseparatedfactory = context -> begin
            @test context === tree
            calls[] += 1
            return (tree, a, b) -> false
        end
        refined = blockinteractions(
            tree;
            galerkinsymmetric=symmetric,
            startpairs=(p for p in nears),
            isnear=wellseparatedfactory,
        )
        @test calls[] == 1
        @test sort!([(a, b) for (a, b, wellseparated) in refined]) == sort!(copy(nears))
        @test all(refined) do (a, b, wellseparated)
            return wellseparated == (H2Trees.level(tree, a) == H2Trees.level(tree, b))
        end
    end

    allwellseparated = blockinteractions(tree; isnear=t -> (t, a, b) -> false)
    @test collect(allwellseparated) == [(root(tree), root(tree), true)]
    allnear = blockinteractions(tree; isnear=t -> (t, a, b) -> true)
    @test !any(last, allnear)
    counts = zeros(Int, 53, 53)
    for (a, b, _) in allnear, row in values(tree, a), column in values(tree, b)
        counts[row, column] += 1
    end
    @test all(==(1), counts)
    other = buildtree(points[1:31]; builder=TwoNTreeBuilder(; minvalues=5))
    @test_throws ArgumentError blockinteractions(
        BlockTree(tree, other); galerkinsymmetric=true
    )
end

@testset "Matching well-separated levels and unequal leaf levels" begin
    points = [SVector(i / 1000, 0.0, 0.0) for i in 1:8]
    push!(points, SVector(1.0, 0.0, 0.0))
    tree = buildtree(points; builder=TwoNTreeBuilder(; minvalues=1))
    leafnodes = leaves(tree)
    levels = H2Trees.level.(Ref(tree), leafnodes)
    shallow, deep = leafnodes[argmin(levels)], leafnodes[argmax(levels)]
    @test H2Trees.level(tree, shallow) < H2Trees.level(tree, deep)
    allwellseparated = t -> (t, a, b) -> false

    interactions = blockinteractions(
        tree; startpairs=(shallow, deep), isnear=allwellseparated
    )
    @test isempty(interactions.wellseparated)
    @test interactions.near == [(shallow, deep)]

    child = first(children(tree, root(tree)))
    aligned = blockinteractions(
        tree; startpairs=(root(tree), child), isnear=allwellseparated
    )
    @test isempty(aligned.near)
    @test sort(aligned.wellseparated) ==
        sort([(node, child) for node in children(tree, root(tree))])
    @test all(aligned.wellseparated) do (a, b)
        return H2Trees.level(tree, a) == H2Trees.level(tree, b)
    end

    interactions = blockinteractions(tree)
    counts = zeros(Int, length(points), length(points))
    for (a, b, _) in interactions, row in values(tree, a), column in values(tree, b)
        counts[row, column] += 1
    end
    @test all(==(1), counts)
end

@testset "blockinteractions on one and two trees" begin
    testpoints = [SVector(mod(37i, 300) / 300, mod(53i, 300) / 300) for i in 1:300]
    trialpoints = [SVector(mod(37i, 200) / 200 + 0.3, mod(53i, 200) / 200) for i in 1:200]
    testtree = buildtree(testpoints; builder=TwoNTreeBuilder(; minvalues=8, root=1))
    trialtree = buildtree(trialpoints; builder=TwoNTreeBuilder(; minvalues=8, root=5))

    @testset "blockinteractions on $name" for (name, tree, ntrial) in (
        ("two trees", BlockTree(testtree, trialtree), length(trialpoints)),
        ("one tree", BlockTree(testtree, testtree), length(testpoints)),
    )
        interactions = blockinteractions(tree)
        @test interactions isa AbstractVector{Tuple{Int,Int,Bool}}
        nearcounts = zeros(Int, length(testpoints), ntrial)
        wellseparatedcounts = zeros(Int, length(testpoints), ntrial)
        for (testnode, trialnode, wellseparated) in interactions
            counts = wellseparated ? wellseparatedcounts : nearcounts
            for row in H2Trees.values(H2Trees.testtree(tree), testnode),
                column in H2Trees.values(H2Trees.trialtree(tree), trialnode)

                counts[row, column] += 1
            end
        end
        # Every matrix entry is covered once, either near or well-separated.
        @test all(==(1), nearcounts + wellseparatedcounts)
        @test any(last, interactions) && !all(last, interactions)

        # Near blocks join two leaves, wellseparated blocks are wellseparated.
        isnear = H2Trees.isnear()(tree)
        for (testnode, trialnode, iswellseparated) in interactions
            @test iswellseparated == (
                H2Trees.level(H2Trees.testtree(tree), testnode) ==
                H2Trees.level(H2Trees.trialtree(tree), trialnode) &&
                !isnear(
                    H2Trees.testtree(tree), H2Trees.trialtree(tree), testnode, trialnode
                )
            )
            iswellseparated || @test(
                H2Trees.isleaf(H2Trees.testtree(tree), testnode) &&
                    H2Trees.isleaf(H2Trees.trialtree(tree), trialnode)
            )
        end

        # Starting from the pairs of the root children gives the same blocks, since the root pair
        # is near and visits exactly these pairs.
        start = [
            (testnode, trialnode) for testnode in H2Trees.children(H2Trees.testtree(tree))
            for trialnode in H2Trees.children(H2Trees.trialtree(tree))
        ]
        @test sort(blockinteractions(tree; startpairs=start)) == sort(interactions)
    end
end

end
