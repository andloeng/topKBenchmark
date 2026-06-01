#!/usr/bin/bash
script_dir=$(dirname "$(readlink -f "$0")")
base_dir="/datadrive/Datasets/benchmark-output"
echo "$1"
echo "DP"
dp_items=$(printf "%s\n" $base_dir/"$1"/DP/* | sort -V)

echo "Factor, Accuracy, Distribution"
for item in $dp_items; do
    if [ -d "$item" ]; then
        num=$(basename $item)
        num=${num%"x"}
        echo -n "$num, "
        "$script_dir/rank_accuracy.py" "$base_dir/"$1"/baseline" "$item/" -m -l
    fi
done;
echo "--------"
echo "TDTR"
echo "Factor, Accuracy, Distribution"
tdtr_items=$(printf "%s\n" $base_dir/"$1"/TDTR/* | sort -V)
for item in $tdtr_items; do
    if [ -d "$item" ]; then
        num=$(basename $item)
        num=${num%"x"}
        echo -n "$num, "
        "$script_dir/rank_accuracy.py" "$base_dir/"$1"/baseline" "$item/" -m -l
    fi
done;
echo "--------"
echo "Uniform"
echo "Factor, Accuracy, Distribution"
uniform_items=$(printf "%s\n" $base_dir/"$1"/Uniform/* | sort -V)
for item in $uniform_items; do
    if [ -d "$item" ]; then
        num=$(basename $item)
        num=${num%"x"}
        echo -n "$num, "
        "$script_dir/rank_accuracy.py" "$base_dir/"$1"/baseline" "$item/" -m -l
    fi
done;
echo "--------"