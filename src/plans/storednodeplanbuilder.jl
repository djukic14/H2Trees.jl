# Shared construction algorithm for `AggregatePlan` and `DisaggregatePlan`.
#
# Both plans visit nodes selected by a storage predicate plus descendants whose
# ancestors are selected. The differences are traversal order, level indexing,
# level validation, empty-plan policy, and the final concrete plan type.
abstract type StoredNodePlanBuildKind end
struct AggregateStoredNodeBuild <: StoredNodePlanBuildKind end
struct DisaggregateStoredNodeBuild <: StoredNodePlanBuildKind end

_storednodebuildlevels(::AggregateStoredNodeBuild, tree) = collect(H2Trees.levels(tree))
function _storednodebuildlevels(::DisaggregateStoredNodeBuild, tree)
    return collect(reverse(H2Trees.levels(tree)))
end

function _storednodelevelid(::AggregateStoredNodeBuild, tree, level)
    return numberoflevels(tree) - level + minimumlevel(tree)
end
_storednodelevelid(::DisaggregateStoredNodeBuild, tree, level) = leveltolevelid(tree, level)

function _validatestorednodelevels(::AggregateStoredNodeBuild, levels)
    return _validatedaggregationlevels(levels)
end
function _validatestorednodelevels(::DisaggregateStoredNodeBuild, levels)
    return _validateddisaggregationlevels(levels)
end

function _checkemptystorednodeplan(::AggregateStoredNodeBuild, nodes, levels)
    (isempty(nodes) || isempty(levels)) &&
        throw(ArgumentError("Empty AggregatePlan not supported."))
    return nothing
end
_checkemptystorednodeplan(::DisaggregateStoredNodeBuild, nodes, levels) = nothing

# `_blockvisitnodes` lists parents before children; aggregation visits children first.
function _orderstorednodevisits!(::AggregateStoredNodeBuild, nodes, levels)
    reverse!(nodes)
    reverse!(levels)
    return nothing
end
_orderstorednodevisits!(::DisaggregateStoredNodeBuild, nodes, levels) = nothing

# Aggregation stores moments at translating nodes, disaggregation at receiving nodes.
function _storednodeofpair(::AggregateStoredNodeBuild, receivingnode, translatingnode)
    return translatingnode
end
function _storednodeofpair(::DisaggregateStoredNodeBuild, receivingnode, translatingnode)
    return receivingnode
end

function _materializestorednodeplan(
    ::AggregateStoredNodeBuild, nodes, levels, storenodes, rootoffset, tree
)
    return AggregatePlan(nodes, levels, storenodes, rootoffset, tree)
end
function _materializestorednodeplan(
    ::DisaggregateStoredNodeBuild, nodes, levels, storenodes, rootoffset, tree
)
    return DisaggregatePlan(nodes, levels, storenodes, rootoffset, tree)
end

function _buildstorednodeplan(kind::StoredNodePlanBuildKind, tree, storenode)
    storenodesarray = zeros(Bool, numberofnodes(tree))
    root = H2Trees.root(tree)
    rootoffset = root - 1

    rawlevels = zeros(Int, numberoflevels(tree))
    visitnodes = Vector{Vector{Int}}(undef, numberoflevels(tree))

    lk = Threads.SpinLock()
    for level in _storednodebuildlevels(kind, tree)
        levelnodes = Int[]

        @threads for node in LevelIterator(tree, level)
            nodeindex = node - rootoffset

            if storenode(node)
                storenodesarray[nodeindex] = true
                @lock lk push!(levelnodes, node)
            end

            storenodesarray[nodeindex] && continue

            for parent in ParentUpwardsIterator(tree, node)
                if storenode(parent)
                    @lock lk push!(levelnodes, node)
                    break
                end
            end
        end

        isempty(levelnodes) && continue

        levelid = _storednodelevelid(kind, tree, level)
        rawlevels[levelid] = level
        visitnodes[levelid] = levelnodes
    end

    indicestodelete = Int[]
    for i in eachindex(visitnodes)
        isassigned(visitnodes, i) || push!(indicestodelete, i)
    end
    deleteat!(rawlevels, indicestodelete)
    deleteat!(visitnodes, indicestodelete)

    rawlevels = _validatestorednodelevels(kind, rawlevels)
    _checkemptystorednodeplan(kind, visitnodes, rawlevels)

    return _materializestorednodeplan(
        kind, visitnodes, rawlevels, storenodesarray, rootoffset, tree
    )
end

"""
    _blockvisitnodes(tree, flags)

Return the nodes visited by a plan that stores the nodes marked in `flags`: the marked
nodes and all their descendants.

Returns the nodes per level, the corresponding tree levels, and the flags of all
visited nodes.
"""
function _blockvisitnodes(tree, flags)
    active = copy(flags)
    offset = root(tree) - 1
    counts = zeros(Int, numberoflevels(tree))
    for node in Iterators.reverse(treeindex(tree).depthfirstnodes)
        parentnode = parent(tree, node)
        if !iszero(parentnode) && active[parentnode - offset]
            active[node - offset] = true
        end
        counts[leveltolevelid(tree, level(tree, node))] += active[node - offset]
    end
    # Levels are listed from the root downwards and the nodes of a level in `nodesatlevel`
    # order, so the visiting order is fixed. The predicate-based `_buildstorednodeplan`
    # collects the nodes of a level in threaded loops, so there this order is not fixed.
    visitnodes, visitlevels = Vector{Int}[], Int[]
    for treelevel in levels(tree)
        n = counts[leveltolevelid(tree, treelevel)]
        iszero(n) && continue
        selected = Vector{Int}(undef, n)
        k = 0
        for node in nodesatlevel(tree, treelevel)
            active[node - offset] || continue
            k += 1
            selected[k] = node
        end
        push!(visitnodes, selected)
        push!(visitlevels, treelevel)
    end
    return visitnodes, visitlevels, active
end

function _buildstorednodeplan(kind::StoredNodePlanBuildKind, tree, flags::Vector{Bool})
    nodes, levels, _ = _blockvisitnodes(tree, flags)
    _orderstorednodevisits!(kind, nodes, levels)
    levels = _validatestorednodelevels(kind, levels)
    _checkemptystorednodeplan(kind, nodes, levels)
    return _materializestorednodeplan(kind, nodes, levels, flags, root(tree) - 1, tree)
end

function _buildstorednodeplan(
    kind::StoredNodePlanBuildKind, tree, interactions::BlockInteractions
)
    flags = zeros(Bool, numberofnodes(tree))
    offset = root(tree) - 1
    _foreachpair(
        interactions.wellseparated, interactions.galerkinsymmetric
    ) do receivingnode, translatingnode
        flags[_storednodeofpair(kind, receivingnode, translatingnode) - offset] = true
        return nothing
    end
    return _buildstorednodeplan(kind, tree, flags)
end
