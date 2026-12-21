"""
    nearinteractions(plans::PlanSet; extractselfvalues=false)

Return `(values, nearvalues)` from the stored near node pairs in `plans`.
Trial values are grouped by test leaf without a geometric traversal or evaluating
the near predicate. Symmetric partitions are expanded to include both directions.

For single-tree plans, self-interactions are returned as separate blocks.
Set `extractselfvalues=true` to return `(selfvalues, values, nearvalues)` instead.
This option is not supported for two-tree plans.
"""
function nearinteractions(plans::PlanSet; extractselfvalues=false)
    single = isgalerkin(plans)
    if extractselfvalues && !single
        throw(
            ArgumentError(
                "extractselfvalues is only supported for single-tree nearinteractions"
            ),
        )
    end
    test, trial = single ? (tree(plans), tree(plans)) : (testtree(plans), trialtree(plans))
    interactions = blockinteractions(plans)
    offset = root(test) - 1
    counts = zeros(Int, numberofnodes(test))
    selfvalues = Vector{Int}[]

    _foreachpair(interactions.near, interactions.galerkinsymmetric) do testnode, trialnode
        if single && testnode == trialnode
            push!(selfvalues, values(data(test, testnode)))
            return nothing
        end
        isempty(values(data(test, testnode))) && return nothing
        counts[testnode - offset] += length(values(data(trial, trialnode)))
        return nothing
    end

    testvalues = extractselfvalues ? Vector{Int}[] : copy(selfvalues)
    trialvalues = extractselfvalues ? Vector{Int}[] : copy(selfvalues)
    nblocks = length(testvalues) + count(!iszero, counts)
    sizehint!(testvalues, nblocks)
    sizehint!(trialvalues, nblocks)
    destinations = Vector{Vector{Int}}(undef, length(counts))
    for node in leaves(test)
        slot = node - offset
        iszero(counts[slot]) && continue
        destination = Vector{Int}(undef, counts[slot])
        destinations[slot] = destination
        push!(testvalues, values(data(test, node)))
        push!(trialvalues, destination)
        counts[slot] = 0
    end

    _foreachpair(interactions.near, interactions.galerkinsymmetric) do testnode, trialnode
        single && testnode == trialnode && return nothing
        isempty(values(data(test, testnode))) && return nothing
        trialnodevalues = values(data(trial, trialnode))
        isempty(trialnodevalues) && return nothing
        slot = testnode - offset
        copyto!(
            destinations[slot],
            counts[slot] + 1,
            trialnodevalues,
            1,
            length(trialnodevalues),
        )
        counts[slot] += length(trialnodevalues)
        return nothing
    end

    if extractselfvalues
        return selfvalues, testvalues, trialvalues
    end
    return testvalues, trialvalues
end
