"""
    visualize_sampling(input::Input, output; filename = "basic_test.png")

Draw a schematic representation of the setup: the input photons on the left, the output
photons on the right. `output` is a [`ModeOccupation`](@ref), such as the result of
[`sample!`](@ref), or a list of the occupied output modes (with repetitions), such as
`[2, 2, 5]`.

The drawing is saved to `filename` and returned; with `filename = nothing` it is only kept in
memory.
"""
visualize_sampling(input::Input, output::ModeOccupation; kwargs...) =
    visualize_sampling(input, fill_arrangement(output); kwargs...)

function visualize_sampling(input::Input, output; filename = "basic_test.png")

    filename === nothing ? Drawing(1500, 1500, :png) : Drawing(1500, 1500, filename)
    origin()
    background("white")
    setopacity(1)

    setline(8)
    sethue("black")
    polysmooth(box(O, 1000, 720, vertices=true), 10, :stroke)
    fontsize(120)
    fontface("italic")
    textcentred("U")

    setline(5)
    inter = 700/(input.m-1)
    counter = 1

    for i in 10:inter:710
        line(Point(-550,i-360), Point(-500,i-360), :stroke)
        line(Point(500,i-360), Point(550,i-360), :stroke)

        if input.r.state[counter] == 1
            p = Point(-550,i-360)
            sethue("blue")
            circle(p,15,:fill)
            sethue("black")
        end

        counter += 1
    end

    sethue("red")
    fontsize(25)
    fontface("italic")
    counter = countmap(output)
    for i = 1:length(output)
        p = Point(550, output[i]*inter-350-inter)
        circle(p,15,:fill)
        if counter[output[i]] > 1
            sethue("black")
            Luxor.text(string(counter[output[i]]), p, valign=:center, halign=:center)
            sethue("red")
        end
    end

    clipreset()
    finish()
    drawing = preview()
    if filename === nothing && isempty(drawing.bufferdata)
        # Luxor 3 can leave the PNG data of an in-memory drawing in its buffer only
        drawing.bufferdata = take!(drawing.buffer)
    end
    drawing
end

"""
    visualize_proba(input::Input, output, data)

Draw a schematic representation associated to the event with probability `data`.    
"""
function visualize_proba(input::Input, output, data)

    nlist = output_mode_occupation(input.n, input.m)

    if output in nlist
        idx = findfirst(x -> x==output, nlist)
        print("event probability: ", data[idx])
        visualize_sampling(input, output)
    else
        throw(ArgumentError("invalid argument(s)"))
    end

end
