module TestingUtils

using H2Trees
using H2Trees: treetrait, isBlockTree

"""
    testwellseparatedness(tree)

Check that the near/well-separated partition of `tree` covers every pair of test and trial
leaves exactly once.

A leaf pair is covered either by a near block or by one well-separated pair, possibly
between ancestors of the two leaves. In particular, a translation must not be duplicated
through another route (for example, also via parents), and no pair may be missed.

# Returns

`true` if each leaf pair is covered exactly once; otherwise throws an error.
"""
function testwellseparatedness(tree)
    testtree, trialtree = if treetrait(tree) isa isBlockTree
        H2Trees.testtree(tree), H2Trees.trialtree(tree)
    else
        tree, tree
    end
    interactions = H2Trees.blockinteractions(tree)

    testleaves = Dict(leaf => i for (i, leaf) in enumerate(H2Trees.leaves(testtree)))
    trialleaves = Dict(leaf => i for (i, leaf) in enumerate(H2Trees.leaves(trialtree)))
    connections = zeros(Int, length(testleaves), length(trialleaves))
    for (testnode, trialnode, _) in interactions
        for testleaf in H2Trees.leaves(testtree, testnode),
            trialleaf in H2Trees.leaves(trialtree, trialnode)

            connections[testleaves[testleaf], trialleaves[trialleaf]] += 1
        end
    end

    for testleaf in keys(testleaves), trialleaf in keys(trialleaves)
        count = connections[testleaves[testleaf], trialleaves[trialleaf]]
        if count != 1
            error(
                "Detected connection error: test leaf $testleaf and trial leaf $trialleaf " *
                "are covered $count times",
            )
            return false
        end
    end
    return true
end

end # module TestingUtils
