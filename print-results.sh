#!/usr/bin/bash

base_dir="/datadrive/Datasets/benchmark-output"
echo "$1"
echo "DP"
for item in $base_dir/"$1"/DP/*; do
    if [ -d "$item" ]; then
        num=$(basename $item)
        echo -n "$num - "
        ./rank_accuracy.py "$base_dir/"$1"/baseline" "$item/"
    fi
done;
echo "--------"
echo "TDTR"
for item in $base_dir/"$1"/TDTR/*; do
    if [ -d "$item" ]; then
        num=$(basename $item)
        echo -n "$num - "
        ./rank_accuracy.py "$base_dir/"$1"/baseline" "$item/"
    fi
done;
echo "--------"
echo "Uniform"
for item in $base_dir/"$1"/Uniform/*; do
    if [ -d "$item" ]; then
        num=$(basename $item)
        echo -n "$num - "
        ./rank_accuracy.py "$base_dir/"$1"/baseline" "$item/"
    fi
done;
echo "--------"