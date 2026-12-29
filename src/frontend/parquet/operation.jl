function _combinegroups(groups, getid, operator, name)
    # combine diagrams in a group into one composite diagram
    gdf = combine(groups) do group # for each group in groups
        # check the documentation of ``combine" for details https://dataframes.juliadata.org/stable/man/split_apply_combine/
        # id = isnothing(getid) ? GenericId(group.diagram[1].id.para, Tuple(group[1, fields])) : getid(group)
        id = getid(group)

        if nrow(group) == 1
            # if there is only one diagram in df, and the new id is either GenericId or the id of the existing diagram, 
            # then simply return the current df without creating a new diagram
            # ! the new factor will be multiplied to the factor of the exisiting diagram!
            if id isa GenericId || typeof(id) == typeof(group.diagram[1].properties)
                # diag = deepcopy(group[1, :diagram])
                diag = group.diagram[1]
                return (diagram=diag, hash=diag.id)
            end
        end
        diag = Graph(group.diagram; properties=id, operator=operator, name=name)
        return (diagram=diag, hash=diag.id)
    end
    return gdf
end

function _mergediag(group, id, operator, name)
    if nrow(group) == 1
        # if there is only one diagram in df, and the new id is either GenericId or the id of the existing diagram, 
        # then simply return the current df without creating a new diagram
        # ! the new factor will be multiplied to the factor of the exisiting diagram!
        if id isa GenericId || typeof(id) == typeof(group.diagram[1].properties)
            # diag = deepcopy(group[1, :diagram])
            diag = group.diagram[1]
            return diag
        end
    end
    return Graph(group.diagram; properties=id, operator=operator, name=name)
end

function _combine(groups, getid, operator, name)
    """
    # if fields = [:response, :extT], then

    # 1. groups.cols is like: Vector{Symbol}[:response, :extT]

    # 2. groups.keymap is like: 

    #     Dict{Any, Int64} with 2 entries:
    #     (UpDown, (1, 1, 1, 1)) => 2
    #     (UpUp, (1, 1, 1, 1))   => 1
    # """
    d = Dict{Symbol,Any}()
    _keys = keys(groups)
    for col in groupcols(groups)
        d[col] = [key[col] for key in _keys]
    end
    d[:diagram] = [_mergediag(groups[key], getid(groups[key]), operator, name) for key in _keys]
    d[:hash] = [diag.id for diag in d[:diagram]]
    return DataFrame(d, copycols=false)
end

# function mergeby(df::DataFrame, fields=Vector{Symbol}();
#     operator=Sum(), name::Symbol=:none,
#     getid::Function=g -> GenericId(g[1, :diagram].properties.para, Tuple(g[1, fields]))
# )
#     if isempty(df)
#         return df
#     else
#         return mergeby(df, fields; operator=operator, name=name, getid=getid)
#     end
# end

"""
    function mergeby(df::DataFrame, fields=Vector{Symbol}();
        operator=Sum(), name::Symbol=:none,
        getid::Function=g -> GenericId(g[1, :diagram].properties.para, Tuple(g[1, fields]))
    )

Aggregates and merges rows in a DataFrame based on specified fields and an aggregation operator.
It is designed to work with data frames containing diagram representations or similar structured data, 
allowing for flexible aggregation based on custom identifiers and properties.

# Parameters
- `df`: A DataFrame to be processed. It must contain a column named :diagram which holds `Graph`.
- `fields`: A vector of Symbols specifying the columns based on which the aggregation groups are formed.
- `operator`: The aggregation operator to be applied. This operator is used to aggregate data across rows within each group formed by the specified fields. The default is Sum().
- `name`: An optional Symbol representing the name of a new column to store the aggregated results. The default is :none.
- `getid`: A function that generates a unique identifier for each group based on the specified fields and the properties of the :diagram column. The default function is `g -> GenericId(g[1, :diagram].properties.para, Tuple(g[1, fields]))`.
"""
function mergeby(df::DataFrame, fields=Vector{Symbol}();
    operator=Sum(), name::Symbol=:none,
    getid::Function=g -> GenericId(g[1, :diagram].properties.para, Tuple(g[1, fields]))
)
    if isempty(df)
        return df
    else
        if all(x -> typeof(x.properties) == typeof(df.diagram[1].properties), df[!, :diagram]) == false
            @warn "Not all DiagramIds in $df are the same!"
        end
        groups = DataFrames.groupby(df, fields, sort=true)
        ########  less memory usage but can not pass the test right now ##############
        d = _combine(groups, getid, operator, name)
        ######## alternative approach (more memory)  ##################
        # d = _combinegroups(groups, getid, factor, operator, name)
        # println("old\n$d \n new\n$cd")
        return d
    end
end

# function mergeby(diags::Union{Graph,Tuple,AbstractVector}, fields=nothing; idkey=nothing, kwargs...)
#     if diags isa Graph
#         return diags
#     else
#         if isempty(diags)
#             return diags
#         else
#             W = typeof(diags[1].weight)
#             @assert all(x -> (x.weight isa W), diags) "all diagrams should be of the same type. \n$diags"
#             diags = collect(diags)
#             if isnothing(fields) && isnothing(idkey)
#                 return mergeby(diags; kwargs...)
#             else
#                 return mergeby(diags, fields; idkey=idkey, kwargs...)
#             end
#         end
#     end
# end

# # function mergeby(diags::AbstractVector, fields=[]; idkey::Vector{Symbol}=[], kwargs...)
# function mergeby(diags::Vector{Graph{F,W}}, fields; idkey=Vector{Symbol}(), kwargs...) where {F,W}
#     if isempty(diags)
#         return diags
#     else
#         df = toDataFrame(diags, idkey)
#         mergedf = mergeby(df, fields; kwargs...)
#         return Vector{Graph{F,W}}(mergedf.diagram)
#     end
# end

function mergeby(diags::Vector{Graph{F,W}};
    operator=Sum(), name::Symbol=:none,
    getid::Function=d -> GenericId(d[1].properties.para)
) where {F,W}
    if isempty(diags)
        return diags
    else
        id = getid(diags)
        if length(diags) == 1 && (id isa GenericId || typeof(id) == typeof(diags[1].properties))
            # if there is only one diagram, and the new id is either GenericId or the id of the existing diagram, 
            # then simply return the current diagram without creating a new diagram
            # ! the new factor will be multiplied to the factor of the exisiting diagram!
            return diags
        end
        diag = Graph(diags; properties=id, operator=operator, name=name)
        return [diag,]
    end
end
# mergeby(df::DataFrame; kwargs...) = mergeby(df, []; kwargs...)
# mergeby(diags::Vector{Graph}; kwargs...) = mergeby(diags, []; kwargs...)

"""
    update_extKT!(diags, para, legK, extraLoopIdx=nothing)

Embed a GV vertex template in a parent diagram, in place. The template stores
the independent external legs first, followed by the vertex's own loop basis.
The fourth leg is fixed by conservation. The internal block starts at
`para.firstLoopIdx` (or immediately after an explicit `extraLoopIdx`).
"""
function update_extKT!(diags::Vector{Graph}, para::DiagPara, legK::Vector{Vector{Float64}}, extraLoopIdx=nothing)
    # This is a substitution, not a change of basis: external legs may coincide
    # (forward scattering), be zero, or be linear combinations of parent loops.
    nexternal = length(legK) - 1
    offset = isnothing(extraLoopIdx) ? para.firstLoopIdx - 1 : extraLoopIdx
    dim = length(first(legK))
    visited = Base.IdSet{Graph}()
    for graph in diags
        tau_shift = para.firstTauIdx - graph.properties.extT[1]
        for node in PreOrderDFS(graph)
            # The templates share subgraphs and uidreset() can recycle numeric IDs.
            node in visited && continue
            push!(visited, node)
            node.id = IR.uid()
            prop = IR.properties(node)
            if prop isa Ver4Id || prop isa Ver3Id
                node.properties = FrontEnds.reconstruct(prop, :para => para,
                    :extK => copy.(legK), :extT => prop.extT .+ tau_shift)
            elseif prop isa PropagatorId || prop isa GreenId || prop isa SigmaId || prop isa PolarId
                coeffs = prop.extK
                momentum = zeros(dim)
                for i in 1:nexternal
                    momentum .+= coeffs[i] .* legK[i]
                end
                for i in nexternal+1:length(coeffs)
                    momentum[offset + i - nexternal] += coeffs[i]
                end
                node.properties = FrontEnds.reconstruct(prop, :extK => momentum,
                    :extT => prop.extT .+ tau_shift)
            end
        end
    end
end

"""
    update_extKT(diags, para, legK, extraLoopIdx=nothing)

Return a copy of the templates embedded by [`update_extKT!`](@ref).
"""
function update_extKT(diags::Vector{Graph}, para::DiagPara, legK::Vector{Vector{Float64}}, extraLoopIdx=nothing)
    graphs = deepcopy(diags)
    update_extKT!(graphs, para, legK, extraLoopIdx)
    return graphs
end
