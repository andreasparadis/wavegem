# SQLiteQueries.jl
# Entry point for the database functions, kept so that the scripts' existing
# `include("func/SQLiteQueries.jl")` lines keep working. The functions live in:
#   SQLiteSchemas.jl  - init_*_db: table schemas
#   SQLitePopulate.jl - add_* and other writers, plus the generic insert_rows
#   SQLiteQuery.jl    - read_* and other readers, plus the generic query_table
# Expects `using SQLite, DataFrames` in the calling script.
# The pre-split single file is in git history: git show d947eb1:src/func/SQLiteQueries.jl

include("SQLiteSchemas.jl")
include("SQLitePopulate.jl")
include("SQLiteQuery.jl")
