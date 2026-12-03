module LouverGeometry

export LouverArray, signed_distance, blade_vertices, write_svg

const Point2 = NTuple{2,Float64}
const Blade = NTuple{6,Point2}

add(a, b) = (a[1] + b[1], a[2] + b[2])
sub(a, b) = (a[1] - b[1], a[2] - b[2])
mul(s, a) = (s * a[1], s * a[2])
dot2(a, b) = a[1] * b[1] + a[2] * b[2]
cross2(a, b) = a[1] * b[2] - a[2] * b[1]
normal(a) = (-a[2], a[1])

"""
    LouverArray(; n=7, L=1.0, A=0.25, thickness=0.06,
                  pitch=1.3, theta=deg2rad(10), phi=deg2rad(50),
                  origin=(0.0, 0.0))

Construct disjoint, finite-thickness bent louvers in the xy plane.

Each blade has a short foot of centerline length `A` along the baseline
at angle `theta`, followed by a long leg of centerline length `L` at
angle `theta + phi`. Angles are in radians, counterclockwise from +x.
`origin` is the first foot's starting centerline point. Successive feet
start `pitch` apart *along the baseline*. All lengths use the same units.

Thickness is measured normal to each leg. The elbow has a miter join;
both free ends are flat, perpendicular to their respective centerlines.
The sketch's gap δ and clearance w are derived quantities, not inputs.
No duct walls or collector are included.

Call `g(x, y)`, `g((x, y))`, or `signed_distance(g, x, y)` to obtain the
Euclidean signed distance: negative in solid, zero on its boundary,
positive in fluid. A point with extra coordinates is treated as an
infinite extrusion in z. This is a sharp polygonal geometry, so normals
are not unique at corners or equidistant points.

Intersecting or touching blades are rejected: this guarantees that the
minimum of the individual polygon distances is the exact union SDF.
"""
struct LouverArray
    blades::Vector{Blade}
end

function segment_distance(p, a, b)
    v = sub(b, a)
    t = clamp(dot2(sub(p, a), v) / dot2(v, v), 0, 1)
    q = sub(sub(p, a), mul(t, v))
    return hypot(q[1], q[2])
end

# Ray crossing gives the sign; the nearest polygon edge gives magnitude.
function polygon_distance(p, vertices)
    d = segment_distance(p, vertices[end], vertices[1])
    inside = false
    a = vertices[end]
    for b in vertices
        d = min(d, segment_distance(p, a, b))
        if (a[2] > p[2]) != (b[2] > p[2])
            xcross = a[1] + (p[2] - a[2]) * (b[1] - a[1]) / (b[2] - a[2])
            inside = xor(inside, p[1] < xcross)
        end
        a = b
    end
    return inside ? -d : d
end

function edges_intersect(a, b, c, d)
    ab, cd = sub(b, a), sub(d, c)
    s1, s2 = cross2(ab, sub(c, a)), cross2(ab, sub(d, a))
    s3, s4 = cross2(cd, sub(a, c)), cross2(cd, sub(b, c))
    # Inclusive bounds handle collinear segments and touching endpoints.
    boxes_overlap = max(min(a[1], b[1]), min(c[1], d[1])) <= min(max(a[1], b[1]), max(c[1], d[1])) &&
                    max(min(a[2], b[2]), min(c[2], d[2])) <= min(max(a[2], b[2]), max(c[2], d[2]))
    return boxes_overlap && ((s1 <= 0 <= s2) || (s2 <= 0 <= s1)) &&
                            ((s3 <= 0 <= s4) || (s4 <= 0 <= s3))
end

function polygons_overlap(a, b)
    for i in eachindex(a), j in eachindex(b)
        edges_intersect(a[i], a[mod1(i + 1, length(a))],
                        b[j], b[mod1(j + 1, length(b))]) && return true
    end
    return polygon_distance(a[1], b) <= 0 || polygon_distance(b[1], a) <= 0
end

function LouverArray(; n=7, L=1.0, A=0.25, thickness=0.06,
                     pitch=1.3, theta=deg2rad(10), phi=deg2rad(50),
                     origin=(0.0, 0.0))
    n isa Integer && n >= 1 || throw(ArgumentError("n must be a positive integer"))
    all(isfinite, (L, A, thickness, pitch, theta, phi, origin[1], origin[2])) ||
        throw(ArgumentError("all geometry parameters must be finite"))
    min(L, A, thickness, pitch) > 0 || throw(ArgumentError("lengths must be positive"))
    abs(phi) < pi || throw(ArgumentError("phi must lie strictly between -π and π"))
    h = thickness / 2
    # Prevent a miter from extending beyond either free end.
    h * abs(tan(phi / 2)) < min(A, L) ||
        throw(ArgumentError("thickness is too large for this bend and leg lengths"))
    u = (cos(theta), sin(theta))
    v = (cos(theta + phi), sin(theta + phi))
    nu, nv = normal(u), normal(v)
    miter = mul(h / (1 + dot2(u, v)), add(nu, nv))
    blades = Blade[]
    for k in 0:n-1
        p = add(origin, mul(k * pitch, u))
        elbow = add(p, mul(A, u))
        tip = add(elbow, mul(L, v))
        vertices = (add(p, mul(h, nu)), add(elbow, miter),
                    add(tip, mul(h, nv)), sub(tip, mul(h, nv)),
                    sub(elbow, miter), sub(p, mul(h, nu)))
        push!(blades, vertices)
    end
    for i in 1:n, j in i+1:n
        polygons_overlap(blades[i], blades[j]) &&
            throw(ArgumentError("blades $i and $j overlap or touch; increase pitch or change geometry"))
    end
    return LouverArray(blades)
end

"""Return polygon vertices for a blade; intended for plotting/export."""
blade_vertices(g::LouverArray, i::Integer) = g.blades[i]

function signed_distance(g::LouverArray, x, y)
    p = (x, y)
    d = polygon_distance(p, g.blades[1])
    for i in 2:length(g.blades)
        d = min(d, polygon_distance(p, g.blades[i]))
    end
    return d
end
signed_distance(g::LouverArray, p) = signed_distance(g, p[1], p[2])
(g::LouverArray)(x::Number, y::Number) = signed_distance(g, x, y)
(g::LouverArray)(p) = signed_distance(g, p)

"""Write a dependency-free SVG preview (Cartesian y points upward)."""
function write_svg(path::AbstractString, g::LouverArray)
    points = [p for blade in g.blades for p in blade]
    xmin, xmax = extrema(p[1] for p in points)
    ymin, ymax = extrema(p[2] for p in points)
    pad = 0.1 * max(xmax - xmin, ymax - ymin)
    open(path, "w") do io
        println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"$(xmin-pad) $(-ymax-pad) $(xmax-xmin+2pad) $(ymax-ymin+2pad)\" width=\"1100\" height=\"350\">")
        println(io, "<rect x=\"$(xmin-pad)\" y=\"$(-ymax-pad)\" width=\"$(xmax-xmin+2pad)\" height=\"$(ymax-ymin+2pad)\" fill=\"white\"/>")
        for blade in g.blades
            coords = join(("$(p[1]),$(-p[2])" for p in blade), " ")
            println(io, "<polygon points=\"$coords\" fill=\"#172d3e\"/>")
        end
        println(io, "</svg>")
    end
    return path
end

end # module

# Run `julia louver_geometry.jl` for a preview next to this file.
if abspath(PROGRAM_FILE) == @__FILE__
    using .LouverGeometry
    geometry = LouverArray()
    preview = write_svg(joinpath(@__DIR__, "louver_preview.svg"), geometry)
    println("Wrote ", preview)
    println("Example signed distance: ", geometry(0.5, 0.5))
end
