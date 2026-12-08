include(joinpath(@__DIR__, "src", "launcher.jl"))
try
    execute("check", ARGS)
catch e
    println(stderr, "ERROR: ", sprint(showerror,e))
    exit(1)
end
