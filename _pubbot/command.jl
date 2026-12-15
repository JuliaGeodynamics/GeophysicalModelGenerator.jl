# Apply the `/pubbot` commands of a pull request comment.
#
#   julia --project=_pubbot _pubbot/command.jl [--report FILE] [--root DIR]
#
# The comment is read from the COMMENT_BODY environment variable. DIR is the checkout of the
# pull request branch whose publications.md and seen_dois.txt are edited (default: this one).

using PubBot

report_path = nothing
root = dirname(PubBot.BOTDIR)
let args = copy(ARGS)
    while !isempty(args)
        arg = popfirst!(args)
        if arg == "--report"
            global report_path = popfirst!(args)
        elseif arg == "--root"
            global root = popfirst!(args)
        else
            error("Unknown argument: $arg")
        end
    end
end

PubBot.run_commands(
    get(ENV, "COMMENT_BODY", ""); report_path,
    page_path = joinpath(root, relpath(PubBot.PAGE, dirname(PubBot.BOTDIR))),
    seen_path = joinpath(root, relpath(PubBot.SEEN, dirname(PubBot.BOTDIR)))
)
