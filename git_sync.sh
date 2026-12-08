#!/usr/bin/env bash
# Commit and push the src directory, Project.toml/Manifest.toml and the SQLite
# databases under library/SE. Everything else in library is excluded by .gitignore.
#
# Usage:  ./git_sync.sh "commit message"
#
# Only these paths (see `paths` below) are committed;
# anything else that happens to be staged stays staged and is left out.

set -euo pipefail

cd "$(dirname "$(readlink -f "$0")")"     # repository root

msg="${1:-}"
if [ -z "$msg" ]; then
    echo "Usage: $0 \"commit message\""
    exit 1
fi

paths=(src library Project.toml Manifest.toml .gitignore git_sync.sh)

if ! git remote get-url origin > /dev/null 2>&1; then
    echo "No remote 'origin'. Add the GitHub repository first:"
    echo "  git remote add origin git@github.com:<user>/<repo>.git"
    exit 1
fi

# A database with open WAL/journal files is being written: committing it could store a broken copy
open_dbs=$(find -L library/SE \( -name "*.db-wal" -o -name "*.db-journal" \) 2>/dev/null || true)
if [ -n "$open_dbs" ]; then
    echo "These databases are open (close Julia sessions using them first):"
    echo "$open_dbs"
    exit 1
fi

# GitHub rejects files larger than 100 MB
big=$(find -L library/SE -name "*.db" -size +95M 2>/dev/null || true)
if [ -n "$big" ]; then
    echo "Databases larger than 95 MB (GitHub limit 100 MB):"
    echo "$big"
    exit 1
fi

# Stage new, modified and deleted files (in library only the SE .db files pass .gitignore)
git add -A -- "${paths[@]}"

if git diff --cached --quiet -- "${paths[@]}"; then
    echo "Nothing new to commit in: ${paths[*]}"
else
    echo "Changes to commit:"
    git diff --cached --stat -- "${paths[@]}" | tail -n 25
    git commit -m "$msg" -- "${paths[@]}"
fi

# Push (sets the upstream on the first push)
branch=$(git rev-parse --abbrev-ref HEAD)
if git rev-parse --abbrev-ref --symbolic-full-name "@{u}" > /dev/null 2>&1; then
    git push
else
    git push -u origin "$branch"
fi
