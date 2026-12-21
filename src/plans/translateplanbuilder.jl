"""
    TranslatePlanBuildKind

Internal strategy marker for the shared translating-plan builder.

`_buildtranslateplan` owns the traversal used by both
[`AggregateTranslatePlan`](@ref) and [`DisaggregateTranslatePlan`](@ref). Each
build kind supplies the traversal order, node-mask convention, empty-plan policy,
and final materialization for precomputed translation lists.
"""
abstract type TranslatePlanBuildKind end

"""
    AggregateTranslateBuild <: TranslatePlanBuildKind

Build-kind marker for [`AggregateTranslatePlan`](@ref).
"""
struct AggregateTranslateBuild <: TranslatePlanBuildKind end

"""
    DisaggregateTranslateBuild <: TranslatePlanBuildKind

Build-kind marker for [`DisaggregateTranslatePlan`](@ref).
"""
struct DisaggregateTranslateBuild <: TranslatePlanBuildKind end

function _validatetranslatelevels(::AggregateTranslateBuild, levels)
    return _validatedaggregationlevels(levels)
end
function _validatetranslatelevels(::DisaggregateTranslateBuild, levels)
    return _validateddisaggregationlevels(levels)
end

function _checkemptytranslateplan(::AggregateTranslateBuild, nodes, levels)
    (isempty(nodes) || isempty(levels)) &&
        throw(ArgumentError("Empty AggregatePlan not supported."))
    return nothing
end
_checkemptytranslateplan(::DisaggregateTranslateBuild, nodes, levels) = nothing

# `_blockvisitnodes` lists parents before children; aggregation visits children first.
function _ordertranslatevisits!(::AggregateTranslateBuild, nodes, levels, dicts)
    reverse!(nodes)
    reverse!(levels)
    reverse!(dicts)
    return nothing
end
_ordertranslatevisits!(::DisaggregateTranslateBuild, nodes, levels, dicts) = nothing

"""
    _finalnodeflags(kind, flags, visited)

Return the node-flag vector stored by the materialized translating plan: the translating
nodes for aggregation, and all visited nodes for disaggregation.
"""
_finalnodeflags(::AggregateTranslateBuild, flags, visited) = flags
_finalnodeflags(::DisaggregateTranslateBuild, flags, visited) = visited

function _materializetranslateplan(
    ::AggregateTranslateBuild, dicts, nodes, levels, flags, rootoffset, tree
)
    return _makeaggregatetranslateplan(dicts, nodes, levels, flags, rootoffset, tree)
end
function _materializetranslateplan(
    ::DisaggregateTranslateBuild, dicts, nodes, levels, flags, rootoffset, tree
)
    return _makedisaggregatetranslateplan(dicts, nodes, levels, flags, rootoffset, tree)
end

"""
    _buildtranslateplan(kind::TranslatePlanBuildKind, tree, dicts, flags)

Shared construction algorithm for `AggregateTranslatePlan` (`kind = AggregateTranslateBuild()`)
and `DisaggregateTranslatePlan` (`kind = DisaggregateTranslateBuild()`). Visits every node
marked in `flags` and its descendants, and stores the per-level translating/receiving pairs
of `dicts` into a compacted, validated set of levels.

The builder preserves each concrete plan's storage convention: aggregation
levels are stored from fine to coarse, while disaggregation levels are stored
from coarse to fine.
"""
function _buildtranslateplan(
    kind::TranslatePlanBuildKind,
    tree,
    dicts::Vector{Dict{Int,Vector{Int}}},
    flags::Vector{Bool},
)
    nodes, levels, visited = _blockvisitnodes(tree, flags)
    selected = [dicts[leveltolevelid(tree, treelevel)] for treelevel in levels]
    _ordertranslatevisits!(kind, nodes, levels, selected)
    levels = _validatetranslatelevels(kind, levels)
    _checkemptytranslateplan(kind, nodes, levels)
    return _materializetranslateplan(
        kind,
        selected,
        nodes,
        levels,
        _finalnodeflags(kind, flags, visited),
        root(tree) - 1,
        tree,
    )
end

"""
    _blocktranslationdata(testtree, trialtree, interactions, leveltree)

Collect the translating nodes of each receiving node from the well-separated pairs
of `interactions`. Receiving nodes belong to `testtree`, translating nodes to `trialtree`.

Returns the per-level dictionaries `receivingnode => translatingnodes`, indexed by the
levels of `leveltree`, and the flags of the translating and receiving nodes.
"""
function _blocktranslationdata(testtree, trialtree, interactions, leveltree)
    if interactions.galerkinsymmetric && testtree !== trialtree
        throw(
            ArgumentError(
                "Galerkin-symmetric interactions require the same tree on both sides"
            ),
        )
    end
    testrootoffset, trialrootoffset = root(testtree) - 1, root(trialtree) - 1
    counts = zeros(Int, numberofnodes(testtree))
    translatingflags = zeros(Bool, numberofnodes(trialtree))
    receivingflags = zeros(Bool, length(counts))
    _foreachpair(
        interactions.wellseparated, interactions.galerkinsymmetric
    ) do receivingnode, translatingnode
        counts[receivingnode - testrootoffset] += 1
        translatingflags[translatingnode - trialrootoffset] = true
        return nothing
    end
    lists = Vector{Vector{Int}}(undef, length(counts))
    dicts = [Dict{Int,Vector{Int}}() for _ in 1:numberoflevels(leveltree)]
    for node in treeindex(testtree).depthfirstnodes
        slot = node - testrootoffset
        iszero(counts[slot]) && continue
        lists[slot] = Vector{Int}(undef, counts[slot])
        levelid = leveltolevelid(leveltree, level(testtree, node))
        dicts[levelid][node] = lists[slot]
        receivingflags[slot] = true
        counts[slot] = 0
    end
    _foreachpair(
        interactions.wellseparated, interactions.galerkinsymmetric
    ) do receivingnode, translatingnode
        slot = receivingnode - testrootoffset
        counts[slot] += 1
        lists[slot][counts[slot]] = translatingnode
        return nothing
    end
    for leveldict in dicts, nodes in Base.values(leveldict)
        sort!(nodes)
    end
    return dicts, translatingflags, receivingflags
end
