#!/usr/bin/bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 <root_dir1> <root_dir2>"
    exit 1
fi

root1="$1"
root2="$2"

if [[ ! -d "$root1" || ! -d "$root2" ]]; then
    echo "Both arguments must be directories."
    exit 1
fi

# Loop through numbered directories in root1
for dir in "$root1"/*; do
    base="$(basename "$dir")"

    # Check if directory name is purely numeric
    if [[ -d "$dir" && "$base" =~ ^[0-9]+$ ]]; then
        file1="$root1/$base/ranks.csv"
        file2="$root2/$base/ranks.csv"

        echo "========================================"
        echo "Comparing $file1 <-> $file2"

        if [[ -f "$file1" && -f "$file2" ]]; then
            diff "$file1" "$file2" || true
        else
            echo "One of the files does not exist."
        fi
    fi
done