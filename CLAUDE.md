# Roly.jl

Roly.jl enumerates polyforms (aggregates formed by gluing building blocks together) in 2D and 3D by reverse search.
Crafts.jl depends on it, so changes to exported names or their behavior affect Crafts.jl.

## Commands

- Run the full tests with `julia --project -e 'using Pkg; Pkg.test()'`.
- Build the docs with `julia --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'` followed by `julia --project=docs docs/make.jl`.
- CI runs on Julia 1.13.

## Code

- Format Julia code in blue style with a line width of 120 (see `.JuliaFormatter.toml`), and format only the files you change.
- Comment only when necessary.
- Do not use filler lines of repeated characters in comments, and use `###` where a separator is needed.
- Never align `=` signs with whitespace.
- Always write explicit return statements, but never write `return nothing`.
- Add tests for new behavior in `test/` and include new test files in `test/runtests.jl`.

## Docstrings

- Use SciML style and keep docstrings minimal: signature, one-line summary, argument list.
- Start with the active form, for example "Return ... if ...".
- Document each method separately, and repeat a description where several methods share it.
- State only what a user of the function needs to know.

## Writing

These rules apply to documentation, docstrings, comments, commit messages, and pull request text.

- Write in a concise scientific style, without idioms or metaphors.
- Give a complete description when a concept is introduced for the first time.
- Define every symbol used in a formula.
- Use established terminology instead of new terms.
- Use American English.
- Do not use em-dashes, avoid semicolons, and avoid italics and bold.
- In Markdown, write one sentence per line.
