using SPAC, CSV, DataFrames, Dates, Statistics, Random, SHA
const ROOT = normpath(joinpath(@__DIR__,"..","..","SPAC.jl"))
@assert realpath(pathof(SPAC)) == realpath(joinpath(ROOT,"src","SPAC.jl")) "Activate the supplied SPAC project"
const OUT = joinpath("Results","05_pmlv2_model")
const SET = CSV.read(joinpath(OUT,"settings.csv"),DataFrame)[1,:]
const FRAME = Int(SET.history_days)-1
const MODELS = [("M0",0.0),("M1",Float64(SET.k_M1)),("M2",Float64(SET.k_M2))]
const FIELDS = [:GPP,:Gc,:Ga,:Ec,:Es,:Ei,:ET]
const FLUX = [:GPP,:Ec,:Es,:Ei,:ET]
const PARS = [:VCmax25,:g1]

function predict(d,theta,k)
    parts=DataFrame[]
    for g in groupby(d,:segment;sort=false)
        evap=Evapotranspiration_PML{Float64}()
        photo=Photosynthesis_Rong2018{Float64}()
        stomatal=Stomatal_BallBerry1987{Float64}()
        photo.VCmax25=theta[1];photo.PC_photo=k>0;photo.d_PC=k
        stomatal.g1=theta[2];stomatal.PC_g0=false;stomatal.PC_g1=false
        vars=[:LAI,:Prcp,:Tavg,:Rs,:Rn,:VPD,:U2,:Pa,:Ca,:PC]
        f=DataFrame([v=>Float64.(g[!,v]) for v in vars])
        # Same call as the original run_all_sites.jl, with explicit D1 history.
        r=DataFrame(evapotranspiration(evap,photo,stomatal,f;frame=FRAME))
        # Zero equilibrium evaporation: the physical limiting value of Es is zero.
        # This only resolves the 0/0 boundary, never fills invalid forcing.
        for i in eachindex(r.Es)
            if r.Es_eq[i]==0 && !isfinite(r.Es[i])
                r.Es[i]=0.0;r.ET[i]=r.Ec[i]+r.Ei[i]
            end
        end
        # Zero rs/ra is the native no-canopy sentinel, not infinite conductance.
        r.Gc=[x>0 && isfinite(x) ? 1/x : lai<=.01 ? 0.0 : x==Inf ? 0.0 : NaN for (x,lai) in zip(r.rs,g.LAI)]
        r.Ga=[x>0 && isfinite(x) ? 1/x : NaN for x in r.ra]
        push!(parts,r[:,FIELDS])
    end
    vcat(parts...)
end

function fit_m0(h,train)
    go=Float64.(h.GPP_obs[train]);eo=Float64.(h.ET_obs[train])
    sg=max(std(go;corrected=false),.1);se=max(std(eo;corrected=false),.1)
    function loss(theta)
        r=predict(h,theta,0.0);g=r.GPP[train];e=r.ET[train]
        all(x->isfinite(x)&&x>=0,g)&&all(x->isfinite(x)&&x>=0,e)||return 1e12
        mean(((g.-go)./sg).^2)+mean(((e.-eo)./se).^2)
    end
    model=LandModel{Float64}(Evapotranspiration_PML{Float64}(),Photosynthesis_Rong2018{Float64}(),Stomatal_BallBerry1987{Float64}())
    p=Params(model);inds=[only(findall(==(n),p.name)) for n in PARS]
    lo=Float64[p.bound[i][1] for i in inds];hi=Float64[p.bound[i][2] for i in inds]
    theta0=Float64[p.value[i] for i in inds]
    theta,feval,flag=SPAC.sceua(loss,theta0,lo,hi;maxn=Int(SET.maxn))
    value=loss(theta);isfinite(value)&&value<1e12||error("Invalid M0 calibration")
    (;theta=Float64.(theta),objective=value,exitflag=string(flag),
      at_bound=any(isapprox.(theta,lo;atol=1e-4))||any(isapprox.(theta,hi;atol=1e-4)))
end

function run_site(d)
    sort!(d,:date)
    lasttrain=findlast(==(1),d.split);isnothing(lasttrain)&&error("No training dates")
    h=d[1:lasttrain,:];train=h.split.==1;test=d.split.==2
    count(train)>=Int(SET.min_days)&&count(test)>=Int(SET.min_days)||error("Insufficient prepared dates")
    maximum(h.season_year[train])<minimum(d.season_year[test])||error("Training/validation overlap")
    f=fit_m0(h,train)
    keep=[:site,:date,:season_year,:local_month,:IGBP,:lat,:GPP_obs,:ET_obs,:PC,:Tavg,:VPD,:LAI,:Rn,:Rn_raw]
    out=d[test,keep]
    for (label,k) in MODELS
        r=predict(d,f.theta,k)
        for v in FLUX
            all(x->isfinite(x)&&x>=0,r[test,v])||error("Invalid validation flux: $label $v")
        end
        all(isapprox.(r.ET[test],r.Ec[test].+r.Es[test].+r.Ei[test];atol=1e-8,rtol=1e-8))||error("ET component closure")
        for v in FIELDS
            out[!,Symbol("$(v)_$(label)")]=r[test,v]
        end
        if label != "M0"
            for v in [:Es,:Ei]
                all(isapprox.(out[!,Symbol("$(v)_$(label)")],out[!,Symbol("$(v)_M0")];atol=1e-8,rtol=1e-8))||error("Fixed-parameter component mismatch")
            end
        end
    end
    pars=DataFrame([(site=string(d.site[1]),VCmax25=f.theta[1],g1=f.theta[2],
       n_train=count(train),n_test=count(test),objective=f.objective,exitflag=f.exitflag,at_bound=f.at_bound)])
    (;out,pars)
end

function experiment_id()
    files=[joinpath(OUT,"forcing.csv"),joinpath(OUT,"settings.csv"),@__FILE__,joinpath(ROOT,"Project.toml"),joinpath(ROOT,"Manifest.toml")]
    for (dir,_,names) in walkdir(joinpath(ROOT,"src"))
        append!(files,[joinpath(dir,n) for n in names if endswith(n,".jl")])
    end
    hashes=String[]
    for f in sort(files)
        push!(hashes,open(f,"r") do io
            bytes2hex(sha256(io))
        end)
    end
    bytes2hex(sha256(join(hashes,"\n")*"\n"*string(VERSION)))
end
function savecsv(path,data)
    CSV.write(path*".tmp",data);mv(path*".tmp",path;force=true)
end

function main()
    isempty(ARGS)||error("Run all eligible stations, no station argument")
    d=CSV.read(joinpath(OUT,"forcing.csv"),DataFrame;types=Dict(:site=>String,:date=>Date))
    sort!(d,[:site,:date]);@assert nrow(unique(d,[:site,:date]))==nrow(d)
    sites=sort(unique(d.site));@assert !isempty(sites)
    filenames=replace.(sites,r"[^A-Za-z0-9_-]"=>"_")
    @assert length(unique(filenames))==length(sites)
    mkpath(joinpath(OUT,"sites"))
    id=experiment_id();idfile=joinpath(OUT,"experiment_id.txt")
    if isfile(idfile)
        strip(read(idfile,String))==id||error("Experiment changed: use a new project copy")
    else
        isempty(readdir(joinpath(OUT,"sites")))||error("Unidentified existing checkpoints")
        write(idfile,id*"\n")
    end
    # Checkpoints are isolated by station and experiment; never use partial output as a full result.
    status=DataFrame(site=sites,status=fill("pending",length(sites)),message=fill("",length(sites)),n_test=zeros(Int,length(sites)))
    savecsv(joinpath(OUT,"T04_model_run_status.csv"),status)
    outputs=DataFrame[];params=DataFrame[]
    for (i,site) in enumerate(sites)
        println("[",i,"/",length(sites),"] ",site);flush(stdout)
        g=d[d.site.==site,:];stem=joinpath(OUT,"sites",filenames[i]);Random.seed!(Int(SET.seed)+i)
        try
            if isfile(stem*".csv")&&isfile(stem*"_parameters.csv")
                out=CSV.read(stem*".csv",DataFrame;types=Dict(:site=>String,:date=>Date));pars=CSV.read(stem*"_parameters.csv",DataFrame;types=Dict(:site=>String))
                @assert out[:,[:site,:date]]==g[g.split.==2,[:site,:date]]
                @assert nrow(pars)==1 && pars.site[1]==site
                @assert all(Symbol("$(v)_$(m)") in propertynames(out) for (m,_) in MODELS for v in FIELDS)
                r=(;out,pars);status.message[i]="reused"
            else
                r=run_site(g);savecsv(stem*".csv",r.out);savecsv(stem*"_parameters.csv",r.pars)
            end
            push!(outputs,r.out);push!(params,r.pars)
            status.status[i]="completed";status.n_test[i]=nrow(r.out)
        catch err
            err isa InterruptException && rethrow()
            status.status[i]="failed";status.message[i]=sprint(showerror,err)
            @warn "Station failed" site exception=(err,catch_backtrace())
        end
        savecsv(joinpath(OUT,"T04_model_run_status.csv"),status);flush(stdout)
    end
    isempty(outputs)&&error("No successful station")
    savecsv(joinpath(OUT,"T05_daily_validation.csv"),vcat(outputs...));savecsv(joinpath(OUT,"T03_calibrated_parameters.csv"),vcat(params...))
    println("Completed ",length(outputs)," / ",length(sites)," stations")
    all(==("completed"),status.status)||error("Batch incomplete; inspect T04_model_run_status.csv")
end
main()
