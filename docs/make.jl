using Documenter

makedocs(;
    root = @__DIR__,
    sitename = "KineticTransport.jl",
    remotes = nothing,
    format = Documenter.HTML(;
        edit_link = nothing,
        repolink = "https://github.com/romka-star/KineticTransport.jl",
        prettyurls = get(ENV, "GITHUB_ACTIONS", "") == "true",
        lang = "ru",
    ),
    pages = [
        "Обзор" => "index.md",
        "Вязкость" => "viscosity.md",
        "Теплопроводность" => "conductivity.md",
        "Диффузия" => "diffusion.md",
    ],
)

if get(ENV, "GITHUB_ACTIONS", "") == "true"
    deploydocs(;
        repo = "github.com/romka-star/KineticTransport.jl",
        devbranch = "master",
    )
end
