module GeoIO_utils

using GeoIO

import GeophysicalModelGenerator: import_geometries

function import_geometries(filename::AbstractString; depth = 0.0, atts = nothing, kwargs...)
    return import_geometries(GeoIO.load(filename; kwargs...); depth, atts = something(atts, Dict("source" => filename)))
end

end
