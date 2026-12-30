# Saving and loading

```@meta
CurrentModule = Roly
```

Binding rules and polyforms are written to files with [`tofile`](@ref) and read back with [`fromfile`](@ref), whose use is described in [Getting started](../workflow.md#Saving-and-loading).
This page documents the file format and the serialization of custom species.

```@example io
using Roly
rules = BindingRules([1 1 2 3], UnitSquare)
polys = filter(p -> nparticles(p) > 0, polygen(rules; maxsize=2))
file = tofile(joinpath(mktempdir(), "dimers.rly"), polys)
print(read(file, String))
```

```@example io
fromfile(file)
```

A file holds a set of binding rules, a single polyform, or a vector of polyforms.
Since a polyform refers to the species and sites of its rules by number, a file that contains polyforms always contains their rules as well.

## Contents

Every file begins with a header of three entries.

- `contenttype` is `roly/rulesonly`, `roly/polysingle` or `roly/polylist`, and also identifies the file as a Roly.jl file.
- `formatversion` is the version of the file format, which [`fromfile`](@ref) checks.
- `rolyversion` is the version of Roly.jl that wrote the file.

The binding rules are stored as their species together with one row `[species1, site1, species2, site2]` per pair of binding sites that bond, the form that the [`BindingRules`](@ref) constructor accepts.
The entry `allow_noninteracting` states whether sites with no possible bond between them may touch.
It is read as `false` if it is missing, as in files of earlier versions.
A polyform is stored as the species of its particles, in order, and one row `[particle1, site1, particle2, site2, twist]` per bond, where the twist is the one that [`twist`](@ref) reports, always 0 in 2D.
A polyform is read back by attaching its particles one bond at a time, so its absolute position and orientation are not preserved.

## Formats

The format is chosen by the file extension, or by the keyword `format`.

| Format | Extensions | Keyword |
|:--|:--|:--|
| TOML | `.rly`, `.toml` | `format=:toml` |
| JLD2 | `.rlyb`, `.jld2` | `format=:jld2` |

Files with any other extension are written as TOML.
TOML files are plain text and can be read and edited by hand.
JLD2 files are binary and require `using JLD2`.
They are HDF5 files laid out with plain groups and arrays, so other HDF5 tools can read them.
A dictionary is stored as a group, a list of rows of equal length as a matrix with one column per row, and any other list as a group with members `1`, `2`, and so on.
The polyforms of a `polylist` file are stored as flat columns, `species` with `nparticles` and `bonds` with `nbonds`, which keeps files of many polyforms compact.

## Serializing species

[`tofile`](@ref) writes through [`todict`](@ref), and [`fromfile`](@ref) reads through [`fromdict`](@ref).
These convert rules, polyforms and species into a `Dict{String,Any}` of strings, numbers and arrays, and back.
Every built-in species stores the arguments of its most general constructor, and is rebuilt by calling that constructor.

A custom species supports files by defining both methods.
Its dictionary names its type, including the module, in the entry `type`.

```julia
Roly.todict(ps::MySpecies) = Dict{String,Any}("type" => "MyPackage.MySpecies", "size" => ps.size)
Roly.fromdict(::Type{<:MySpecies}, d) = MySpecies(d["size"])
```

A species without these methods is written with only its type, its number of sites and its colors, which is not enough to read the file back.
