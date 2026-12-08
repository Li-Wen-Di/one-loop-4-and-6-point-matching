using TOML, Dates, SHA, Pkg
const ROOT = normpath(joinpath(@__DIR__, ".."))
const JULIA_ENV = joinpath(ROOT,"work","julia-env")
const JULIA_DEPOT = joinpath(ROOT,"work","julia-depot")
const FEAMGEN_VERSION = "1.1.5"
const FEAMGEN_TREE = "7fa9a9075428f27174b90a2d81f1b91026519b62"
const FEAMGEN_UUID = "09acbd30-6a93-4470-b10f-afabe20e3192"
const ENVIRONMENT_REPORT = joinpath(JULIA_ENV,"checked.toml")

function read_config(args)
    if !(isempty(args) || (length(args)==2 && args[1]=="--config"))
        error("Usage: julia <entry>.jl [--config config.toml]")
    end
    path = isempty(args) ? joinpath(ROOT,"config.toml") : abspath(args[2])
    !isempty(args) && !isfile(path) && error("Configuration file does not exist: $path")
    isfile(path) ? TOML.parsefile(path) : Dict{String,Any}()
end

function executables(config)
    out = Dict{String,String}()
    entries = get(config,"executables",Dict())
    for (key,env,name) in [("form","FORM","form"),("qgraf","QGRAF","qgraf"),
            ("wolframscript","WOLFRAMSCRIPT","wolframscript"),("python","APPENDIXA_PYTHON","python3")]
        explicit = get(entries,key,"")
        configured = get(ENV,env,"")
        value = isempty(explicit) ? (isempty(configured) ? name : configured) : explicit
        path = isabspath(value) ? value : Sys.which(value)
        isnothing(path) && error("Cannot locate $key: $value. Set executables.$key in config.toml.")
        isfile(path) && (filemode(path)&0o111 != 0) || error("Not an executable file for $key: $path")
        out[key] = abspath(path)
    end
    out
end

function configure_artifacts(programs)
    # Local precedence prevents personal artifact overrides from changing this run.
    artifactdir=joinpath(JULIA_DEPOT,"artifacts");mkpath(artifactdir)
    overrides=Dict("ad6fea1375348ca4e3bad6f69fc88169fd8570e3"=>dirname(realpath(programs["qgraf"])))
    open(joinpath(artifactdir,"Overrides.toml"),"w") do io; TOML.print(io,overrides); end
    filter!(p->abspath(p)!=abspath(JULIA_DEPOT),DEPOT_PATH)
    pushfirst!(DEPOT_PATH,JULIA_DEPOT)
    ENV["JULIA_DEPOT_PATH"]=join(DEPOT_PATH,":")
    Pkg.Artifacts.load_overrides(;force=true)
end

function check_integrity()
    hashes=TOML.parsefile(joinpath(ROOT,"src","source_hashes.toml"))["files"]
    for (path,wanted) in hashes
        file=joinpath(ROOT,path)
        isfile(file) && bytes2hex(sha256(read(file)))==wanted || error("Bundled file missing or modified: $path")
    end
end

function stage_packages(destination)
    bundled = joinpath(ROOT,"packages")
    symlink(joinpath(bundled,"PackageX"),joinpath(destination,"PackageX"))
    opiter = joinpath(bundled,"OPITeR")
    staged = joinpath(destination,"opiter")
    cp(joinpath(opiter,"opiter"),staged)
    for table in ("projectors","grammatrix")
        archive = joinpath(opiter,table*".tar.gz")
        run(`tar -xzf $archive -C $staged`)
    end
end

function stage_runtime(packages)
    # ASCII staging avoids FORM include-parser and upstream shell path limitations.
    base=mktempdir("/tmp";prefix="appendixa-",cleanup=false)
    mkdir(joinpath(base,"models")); mkdir(joinpath(base,"results")); mkdir(joinpath(base,"logs"))
    for (from,to) in [("UV_UFO","TwoScalarUV_UFO"),("EFT_UFO","ScalarGreenEFT_UFO")]
        cp(joinpath(ROOT,"models",from),joinpath(base,"models",to))
    end
    cp(joinpath(ROOT,"src","qgraf-feamgen"),joinpath(base,"qgraf-feamgen"))
    chmod(joinpath(base,"qgraf-feamgen"),0o755)
    symlink(packages,joinpath(base,"packages"))
    base
end

function runtime_env(programs,base)
    merge(copy(ENV),Dict("APPENDIXA_ROOT"=>ROOT,"APPENDIXA_RUNTIME"=>base,
        "APPENDIXA_QGRAF"=>programs["qgraf"],"FORM"=>programs["form"],
        "WOLFRAMSCRIPT"=>programs["wolframscript"],"PYTHONDONTWRITEBYTECODE"=>"1"))
end

function invoke(command,env,log)
    mkpath(dirname(log))
    println("Running ",basename(log)); flush(stdout)
    open(log,"w") do io
        process=run(pipeline(setenv(command,env),stdout=io,stderr=io);wait=false)
        wait(process)
        if !success(process)
            diagnostic=read(log,String)
            println(stderr,last(diagnostic,min(length(diagnostic),4000)))
            error("External stage failed: $(basename(log)). Diagnostics are preserved under work/.")
        end
    end
end

function probe(programs,base,reportdir)
    env=runtime_env(programs,base)
    python_probe = """
        import json, sys
        if sys.version_info < (3, 10):
            raise SystemExit("Python 3.10 or later is required")
        import sympy
        print(json.dumps({"executable": sys.executable, "version": sys.version, "sympy": sympy.__version__}, indent=2))
        """
    invoke(`$(programs["python"]) -c $python_probe`,env,joinpath(reportdir,"python.log"))
    invoke(`$(Base.julia_cmd()) --startup-file=no --project=$JULIA_ENV $(joinpath(ROOT,"src","probe_interfaces.jl")) $(programs["python"]) $FEAMGEN_VERSION $FEAMGEN_TREE`,
           env,joinpath(reportdir,"interfaces.log"))
    report=Dict("status"=>"PASS","time_utc"=>string(now(UTC)),"platform"=>string(Sys.KERNEL,"/",Sys.ARCH),
                "julia"=>string(VERSION),"feamgen_version"=>FEAMGEN_VERSION,"feamgen_tree"=>FEAMGEN_TREE,
                "julia_environment"=>JULIA_ENV,"executables"=>programs)
    open(joinpath(reportdir,"environment.toml"),"w") do io; TOML.print(io,report); end
    cp(joinpath(reportdir,"environment.toml"),ENVIRONMENT_REPORT;force=true)
    println("Environment check PASS; report: ",reportdir)
end

function verify_feamgen()
    manifest = joinpath(JULIA_ENV,"Manifest.toml")
    isfile(manifest) || error("Run check_environment.jl to prepare the Julia environment.")
    deps = get(TOML.parsefile(manifest),"deps",Dict())
    feamgen = only(deps["FeAmGen"])
    identity = (get(feamgen,"uuid",nothing),get(feamgen,"version",nothing),get(feamgen,"git-tree-sha1",nothing))
    identity == (FEAMGEN_UUID,FEAMGEN_VERSION,FEAMGEN_TREE) ||
        error("The local Julia environment must use registered FeAmGen $FEAMGEN_VERSION. Run check_environment.jl.")
end

function prepare_environment(programs,reportdir)
    mkpath(JULIA_ENV)
    rm(ENVIRONMENT_REPORT;force=true)
    project = joinpath(JULIA_ENV,"Project.toml")
    if !isfile(project)
        open(project,"w") do io
            TOML.print(io,Dict("deps"=>Dict("FeAmGen"=>FEAMGEN_UUID),
                               "compat"=>Dict("FeAmGen"=>"=$FEAMGEN_VERSION","julia"=>"1.10")))
        end
    end
    ENV["PYTHON"]=programs["python"]
    Pkg.activate(JULIA_ENV)
    regs=Pkg.Registry.reachable_registries()
    !any(r->r.name=="General",regs) && Pkg.Registry.add("General")
    !any(r->r.name=="IHEP-Multiloop",regs) && Pkg.Registry.add(Pkg.RegistrySpec(url="https://code.ihep.ac.cn/IHEP-Multiloop/JuliaRegistry.git"))
    Pkg.instantiate(;update_registry=false,allow_autoprecomp=false)
    verify_feamgen()

    expected = strip(read(`$(programs["python"]) -c "import sys; print(sys.executable)"`,String))
    binding_probe = """
        id = Base.PkgId(Base.UUID("438e738f-606a-5dbb-bf0a-cddfbfd45ab0"), "PyCall")
        py = Base.require(id)
        exit(abspath(py.pyimport("sys").executable) == abspath(only(ARGS)) ? 0 : 1)
        """
    bound = open(joinpath(reportdir,"pycall.log"),"w") do io
        success(pipeline(ignorestatus(`$(Base.julia_cmd()) --startup-file=no --project=$JULIA_ENV -e $binding_probe $expected`),
                         stdout=io,stderr=io))
    end
    if !bound
        # PyCall writes its interpreter binding into its package tree.
        # Isolate a rebuild from other projects that share the package cache.
        source = only(p.source for p in values(Pkg.dependencies()) if p.name=="PyCall")
        local_source = joinpath(JULIA_DEPOT,"packages","PyCall",basename(source))
        if !isdir(local_source)
            mkpath(dirname(local_source))
            cp(source,local_source)
        end
        Pkg.build("PyCall")
    end
end

function use_prepared_environment(programs)
    isfile(ENVIRONMENT_REPORT) || error("Run check_environment.jl before starting a calculation.")
    checked = TOML.parsefile(ENVIRONMENT_REPORT)
    checked["julia"] == string(VERSION) && checked["executables"]["python"] == programs["python"] ||
        error("Julia or Python has changed. Run check_environment.jl again.")
    verify_feamgen()
end

function run_options(mode,args)
    mode != "run" && return args, Int[]
    config_args = String[]
    selected = nothing
    iseven(length(args)) || error("Expected options in pairs: --config FILE and --channel 4|6|all")
    for i in 1:2:length(args)
        option,value = args[i],args[i+1]
        if option == "--config" && isempty(config_args)
            append!(config_args, [option, value])
        elseif option == "--channel" && isnothing(selected) && value in ("4", "6", "all")
            selected = value
        else
            error("Unexpected option: $option $value. Use --config FILE and --channel 4|6|all")
        end
    end
    config_args, selected == "all" ? [4,6] : selected == "6" ? [6] : [4]
end

function run_channel(legs, programs, base, stamp)
    env = runtime_env(programs,base)
    env["APPENDIXA_CHANNEL"] = string(legs)
    env["APPENDIXA_RUN_ID"] = "$stamp-$(legs)pt"
    logs = joinpath(base,"logs")
    for file in ["generate_diagrams.jl","generate_offshell_amplitudes.jl"]
        invoke(Cmd(vcat(Base.julia_cmd().exec,["--startup-file=no","--project=$JULIA_ENV",joinpath(ROOT,"src",file)])),
            env,joinpath(logs,file*".log"))
    end
    scripts = legs == 4 ? ["classify.py","contract_offshell_amplitudes.py","check_offshell_adapter.py"] :
                          ["contract_offshell_amplitudes.py"]
    append!(scripts,["run_regions.py","integrate_regions.py","summarize_appendix_a.py","export_results.py"])
    for file in scripts
        invoke(Cmd([programs["python"],joinpath(ROOT,"src",file)]),env,joinpath(logs,file*".log"))
    end
end

function publish_channels(channels, bases, reportdir, stamp)
    target = joinpath(ROOT,"results")
    staging = joinpath(reportdir,"published")
    mkdir(staging)
    for legs in (4,6)
        index = findfirst(==(legs),channels)
        source = isnothing(index) ? joinpath(target,"$(legs)pt") : joinpath(bases[index],"published")
        isdir(source) || continue
        channel_dir = joinpath(staging,"$(legs)pt")
        mkdir(channel_dir)
        for file in ("uvsoft.wl","uvhard.wl","eft_one_loop.wl","soft_equality.wl")
            cp(joinpath(source,file),joinpath(channel_dir,file))
        end
    end
    open(joinpath(staging,"run-summary.toml"),"w") do io
        records = [Dict("external_legs"=>legs,"run_id"=>"$stamp-$(legs)pt",
                        "status"=>"PASS","soft_pole_residual"=>0,"soft_finite_residual"=>0) for legs in channels]
        TOML.print(io,Dict("status"=>"PASS","run_id"=>stamp,"channels"=>records))
    end
    prior = joinpath(reportdir,"previous-results")
    isdir(target) && mv(target,prior)
    try
        mv(staging,target)
    catch
        isdir(prior) && !ispath(target) && mv(prior,target)
        rethrow()
    end
end

function execute(mode,args)
    config_args,channels = run_options(mode,args)
    config = read_config(config_args)
    stamp = Dates.format(now(UTC),"yyyymmddTHHMMSS")*"-"*string(getpid())
    reportdir = joinpath(ROOT,"work",mode*"-"*stamp)
    mkpath(reportdir)
    println("Run reports: ",reportdir)
    bases = String[]
    lock = joinpath(ROOT,"work","run.lock")
    locked = false
    active_channel = 0
    packages = nothing
    try
        isdir(lock) && error("Another environment check or calculation owns work/run.lock.")
        mkdir(lock)
        locked = true
        open(joinpath(lock,"owner.toml"),"w") do io
            TOML.print(io,Dict("pid"=>getpid(),"run_id"=>stamp))
        end
        programs = executables(config)
        configure_artifacts(programs)
        check_integrity()
        packages = mktempdir("/tmp";prefix="appendixa-packages-")
        stage_packages(packages)
        if mode == "check"
            prepare_environment(programs,reportdir)
            push!(bases,stage_runtime(packages))
            probe(programs,only(bases),reportdir)
        else
            use_prepared_environment(programs)
            for legs in channels
                active_channel = legs
                base = stage_runtime(packages)
                push!(bases,base)
                println("Computing $legs-point channel")
                run_channel(legs,programs,base,stamp)
            end
            publish_channels(channels,bases,reportdir,stamp)
        end
        open(joinpath(reportdir,"status.toml"),"w") do io
            TOML.print(io,Dict("status"=>"PASS","run_id"=>stamp,"mode"=>mode,"channels"=>channels))
        end
        println(uppercase(mode)," PASS")
    catch e
        open(joinpath(reportdir,"status.toml"),"w") do io
            TOML.print(io,Dict("status"=>"FAIL","run_id"=>stamp,"channel"=>active_channel,"error"=>sprint(showerror,e)))
        end
        rethrow()
    finally
        try
            for (index,base) in enumerate(bases)
                rm(joinpath(base,"packages");force=true)
                runtime = mode == "check" ? "runtime-check" : "runtime-$(channels[index])pt"
                mv(base,joinpath(reportdir,runtime))
            end
        finally
            locked && rm(lock;recursive=true)
            isnothing(packages) || rm(packages;recursive=true,force=true)
        end
    end
end
