# generate.jl: builds the Markdown pages that are derived from the source code.
#
# The WAVEGEM code is a set of scripts plus helper files, not a package, and most functions
# have no docstrings. So instead of loading the code (which needs every dependency and would
# run the scripts), the source files are *parsed* and each function is described by
#   - its docstring, if it has one;
#   - the comment block directly above it and the comment lines at the start of its body;
#   - its signature and its last `return` line, quoted from the source;
#   - its file and line number.
# Database tables are documented from the `CREATE TABLE` statements in the code.
#
# Used by make.jl; nothing here touches the source files.

const SEPARATOR = r"^\s*#{10,}\s*$"   # lines like "##########" that frame section titles

# ------------------------------------------------------------------------------------------
# Function extraction

struct FuncDoc
    name::String
    line::Int          # line of the `function` keyword (or of the short-form definition)
    signature::String  # source text of the signature
    comments::Vector{String}
    docstring::String
    ret::String        # last `return ...` line of the body, if any
    section::String    # nearest section title above the function in its file
end

isfuncdef(ex) = ex isa Expr && (ex.head === :function ||
    (ex.head === :(=) && ex.args[1] isa Expr && ex.args[1].head in (:call, :where)))

function funcname(sig)
    while sig isa Expr && sig.head in (:where, :(::))
        sig = sig.args[1]
    end
    if sig isa Expr && sig.head === :call
        f = sig.args[1]
        if f isa Expr && f.head === :curly
            f = f.args[1]
        end
        return string(f)
    end
    return string(sig)
end

# Source text from line `l` until the parentheses of the signature are balanced
function signature_text(lines, l)
    depth = 0
    out = String[]
    for k in l:min(l + 30, length(lines))
        s = replace(lines[k], r"#.*$" => "")
        push!(out, rstrip(lines[k]))
        depth += count(==('('), s) - count(==(')'), s)
        if depth <= 0 && occursin('(', join(out))
            break
        end
    end
    sig = strip(join(out, "\n"))
    sig = replace(sig, r"^function\s+" => "")
    # short-form definitions: keep only the part before the `=`
    if !startswith(strip(lines[l]), "function")
        sig = strip(split(sig, r"\)\s*=\s*"; limit = 2)[1]) * ")"
    end
    return sig
end

iscomment(s) = startswith(lstrip(s), "#") && !occursin(SEPARATOR, s)
uncomment(s) = strip(replace(lstrip(s), r"^#+" => ""))

function comments_above(lines, l)
    out = String[]
    k = l - 1
    while k >= 1 && iscomment(lines[k])
        pushfirst!(out, uncomment(lines[k]))
        k -= 1
    end
    # A comment block framed by separators is a section title, not a description
    if k >= 1 && occursin(SEPARATOR, lines[k])
        return String[]
    end
    return out
end

function comments_inside(lines, l, sigend)
    out = String[]
    k = sigend + 1
    while k <= length(lines) && iscomment(lines[k])
        push!(out, uncomment(lines[k]))
        k += 1
    end
    return out
end

function section_titles(lines)
    # title of the section each line belongs to: "#####\n# Title\n" (optionally "#####" after)
    titles = fill("", length(lines))
    current = ""
    for k in eachindex(lines)
        if occursin(SEPARATOR, lines[k]) && k < length(lines) && iscomment(lines[k+1])
            t = uncomment(lines[k+1])
            if !isempty(t) && length(t) < 80
                current = strip(t, ['-', ' ', '%'])
            end
        end
        titles[k] = current
    end
    return titles
end

function extract_functions(path)
    text = read(path, String)
    lines = split(text, '\n')
    titles = section_titles(lines)
    top = try
        Meta.parseall(text; filename = path)
    catch err
        @warn "Could not parse $path: $err"
        return FuncDoc[]
    end
    # (line, expr, docstring) of every top-level function definition, also inside modules
    found = Tuple{Int,Any,String}[]
    function walk(args)
        line = 0
        for ex in args
            if ex isa LineNumberNode
                line = ex.line
            elseif isfuncdef(ex)
                push!(found, (line, ex, ""))
            elseif ex isa Expr && ex.head === :macrocall && length(ex.args) >= 4 &&
                   ex.args[1] isa GlobalRef && ex.args[1].name === Symbol("@doc") &&
                   isfuncdef(ex.args[4])
                doc = ex.args[3] isa AbstractString ? String(ex.args[3]) : string(ex.args[3])
                push!(found, (line, ex.args[4], doc))
            elseif ex isa Expr && ex.head === :module
                walk(ex.args[3].args)
            end
        end
    end
    walk(top.args)
    sort!(found; by = first)

    docs = FuncDoc[]
    for (i, (line, ex, doc)) in enumerate(found)
        # the LineNumberNode of a docstring points at the docstring: find the definition line
        l = line
        while l <= length(lines) && !occursin(r"^\s*(function\s|[\w\.\!\p{L}\p{N}_]+\(.*\)\s*=)", lines[l])
            l += 1
        end
        l > length(lines) && continue
        sig = signature_text(lines, l)
        sigend = l + count(==('\n'), sig)
        stop = i < length(found) ? found[i+1][1] - 1 : length(lines)
        ret = ""
        for k in sigend:stop
            if occursin(r"^\s{4}return\b", lines[k])
                ret = strip(lines[k])
            end
        end
        name = funcname(ex.args[1])
        push!(docs, FuncDoc(name, l, sig, vcat(comments_above(lines, line), comments_inside(lines, l, sigend)),
                            strip(doc), ret, titles[l]))
    end
    return docs
end

# ------------------------------------------------------------------------------------------
# Markdown output

# One-line summary: first prose line of the docstring, else the first comment line
function docsummary(f)
    if !isempty(f.docstring)
        incode = false
        for l in split(f.docstring, '\n')
            if startswith(lstrip(l), "```")
                incode = !incode
                continue
            end
            # skip blank lines, indented code and a leading "name(args)" signature line
            if !incode && !isempty(strip(l)) && !startswith(l, "    ") &&
               !startswith(strip(l), f.name * "(")
                return strip(l)
            end
        end
    end
    for c in f.comments
        isempty(c) || return c
    end
    return ""
end

# Docstrings cite other functions as [`name`](@ref). The site has no Julia bindings to resolve
# them, so point them at that function's entry in the same file, or leave plain code.
function resolve_refs(doc, fns, relpath)
    return replace(doc, r"\[`([^`]+)`\]\(@ref\)" => function (m)
        name = match(r"\[`([^`]+)`\]", m)[1]
        i = findfirst(x -> x.name == name, fns)
        if i === nothing
            return "`" * name * "`"
        end
        return "[`" * name * "`](@ref " * anchor(relpath, fns[i]) * ")"
    end)
end

anchor(file, f) = "$(splitext(basename(file))[1])-$(f.name)-$(f.line)"

function write_api_page(io, relpath, abspath, blurb)
    fns = extract_functions(abspath)
    println(io, "# `", basename(relpath), "`\n")
    println(io, "*Source: `", relpath, "`. ", length(fns), " functions.*\n")
    isempty(blurb) || println(io, blurb, "\n")
    isempty(fns) && return fns

    println(io, "| Function | Line | Summary |\n|---|---|---|")
    for f in fns
        summary = resolve_refs(docsummary(f), fns, relpath)
        summary = replace(summary, "|" => "\\|")
        println(io, "| [`", f.name, "`](@ref ", anchor(relpath, f), ") | ", f.line, " | ", summary, " |")
    end
    println(io)

    section = ""
    for f in fns
        if f.section != section && !isempty(f.section)
            section = f.section
            println(io, "## ", section, "\n")
        end
        println(io, "### [`", f.name, "`](@id ", anchor(relpath, f), ")\n")
        println(io, "```julia\n", f.signature, "\n```\n")
        if !isempty(f.docstring)
            # docstrings often repeat the signature in a code block: Documenter renders it as is
            println(io, resolve_refs(f.docstring, fns, relpath), "\n")
        end
        if !isempty(f.comments)
            # comments are code notes, not Markdown: show them verbatim
            println(io, "```text\n", join(f.comments, "\n"), "\n```\n")
        end
        if isempty(f.docstring) && isempty(f.comments)
            println(io, "*No description in the source.*\n")
        end
        isempty(f.ret) || println(io, "**Returns:** `", replace(f.ret, r"^return\s*" => ""), "`\n")
        println(io, "*Defined at `", relpath, ":", f.line, "`.*\n")
    end
    return fns
end

# ------------------------------------------------------------------------------------------
# Database tables

function extract_tables(path)
    text = read(path, String)
    lines = split(text, '\n')
    titles = section_titles(lines)
    tables = NamedTuple[]
    func = ""
    vars = Dict{String,String}()
    k = 1
    while k <= length(lines)
        m = match(r"^function\s+([^\s(]+)", lines[k])
        if m !== nothing
            func = m[1]
            empty!(vars)
        end
        for v in eachmatch(r"(\w+)\s*=\s*\"(\w+)\"", lines[k])
            vars[v[1]] = v[2]
        end
        m = match(r"CREATE TABLE IF NOT EXISTS\s+(\$\(?\w+\)?|\w+)", lines[k])
        if m !== nothing
            raw = m[1]
            name = startswith(raw, "\$") ? get(vars, strip(raw, ['$', '(', ')']), raw) : raw
            cols = String[]
            j = k + 1
            depth = 1
            while j <= length(lines) && depth > 0
                depth += count(==('('), lines[j]) - count(==(')'), lines[j])
                if depth > 0 || !occursin(r"^\s*\)", lines[j])
                    s = rstrip(lines[j])
                    isempty(strip(s)) || push!(cols, s)
                end
                j += 1
            end
            # comments directly above the execute call
            notes = String[]
            i = k - 1
            while i >= 1 && (occursin("execute", lines[i]) || occursin("\"\"\"", lines[i]))
                i -= 1
            end
            while i >= 1 && iscomment(lines[i])
                pushfirst!(notes, uncomment(lines[i]))
                i -= 1
            end
            push!(tables, (name = name, func = func, line = k, section = titles[k],
                           cols = cols, notes = notes))
            k = j
            continue
        end
        k += 1
    end
    return tables
end

function write_db_page(io, root, files)
    println(io, "# Database tables\n")
    println(io, """
    Generated from the `CREATE TABLE` statements in the code. Each table shows the function that
    creates it and the source line. Column names are ASCII; `library/databases/var_naming`
    maps them to the mathematical symbols. Schema changes are not migrated: delete the database
    file and regenerate it.
    """)
    for rel in files
        tabs = extract_tables(joinpath(root, rel))
        isempty(tabs) && continue
        println(io, "## `", basename(rel), "`\n")
        current = nothing
        for t in tabs
            group = isempty(t.section) ? "`" * t.func * "`" : t.section
            if group != current
                current = group
                println(io, "### ", group, "\n")
            end
            println(io, "#### `", t.name, "`\n")
            println(io, "*Created by `", t.func, "` at `", rel, ":", t.line, "`.*\n")
            isempty(t.notes) || println(io, "```text\n", join(t.notes, "\n"), "\n```\n")
            println(io, "```sql\n", join(lstrip_common(t.cols), "\n"), "\n```\n")
        end
    end
end

function lstrip_common(ls)
    ind = minimum([length(l) - length(lstrip(l)) for l in ls if !isempty(strip(l))]; init = typemax(Int))
    ind == typemax(Int) && return ls
    return [length(l) >= ind ? l[nextind(l, 0, ind + 1):end] : l for l in ls]
end
