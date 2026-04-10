#!/usr/bin/bash

param_path="parameters"
datasets=('geolife' 'lifetrack' 'amsa' 'indoor')
# factors=('2x' '4x' '6x' '8x' '10x' '12x' '14x' '16x' '18x' '20x')

# #Compression parameters
# geolife_DP=(0.0000061 0.0000227 0.0000425 0.0000644 0.000088 0.0001133 0.00014 0.0001686 0.000199 0.0002308)
# geolife_TDTR=(0.0000158 0.000056 0.0001053 0.000162 0.0002253 0.0002967 0.000375 0.000461 0.000553 0.0006515)
# geolife_Uniform=(2 4 6 8 10 12 14 16 18 20)

# lifetrack_DP=(0.0000133 0.0000616 0.0001383 0.0002386 0.000339 0.000447 0.00057 0.000709 0.000866 0.00104125)
# lifetrack_TDTR=(0.0000217 0.0001155 0.00027 0.000461 0.0006908 0.000998 0.001408 0.001994 0.002585 0.003325)
# lifetrack_Uniform=(2 4 6 8 10 12 14 16 18 20)

# amsa_DP=(0.0001602 0.004059 0.010406 0.01807 0.0263 0.0354 0.0463 0.0582 0.0714 0.0856)
# amsa_TDTR=(0.0006409 0.01208 0.0333 0.0565 0.07904 0.1018 0.127 0.153 0.1805 0.2109)
# amsa_Uniform=(2 4 6 8 10 12 14 16 18 20)

# indoor_DP=(0.006409 0.0172 0.0283 0.0393 0.05023 0.06085 0.07092 0.08057 0.0899 0.0988)
# #NOTE indoor_TDTR for 2,4,6,8 are the same as for 10, because the dataset doesn't want to compress lower than ~9.8
# indoor_TDTR=(0.0166 0.0166 0.0166 0.0166 0.0166 0.166 0.387 0.527 0.6201 0.697)
# indoor_Uniform=(2 4 6 8 10 12 14 16 18 20)


#Arrays to be used
DP=()
DP_factors=()
TDTR=()
TDTR_factors=()
Uniform=()
Uniform_factors=()
output="$2"
dataset=""
if [ ! -d "$output" ]; then
    echo "Error: $2 does not exist" >&2
    return 1
fi

#Check if dataset matches pre-defined values
for item in $datasets; do
    if [ "$item" = "$1" ]; then
        dataset=$1
        break;
    fi
done;

#If no match found, exit program
if [ -z $dataset ]; then
    echo "Error: Invalid dataset specified" >&2
    return 1;
fi
# case "$1" in
#     'geolife')
#     DP=("${geolife_DP[@]}")
#     TDTR=("${geolife_TDTR[@]}")
#     Uniform=("${geolife_Uniform[@]}")
#     output+="/geolife/"
#     dataset="geolife"
#     ;;
#     'lifetrack')
#     DP=("${lifetrack_DP[@]}")
#     TDTR=("${lifetrack_TDTR[@]}")
#     Uniform=("${lifetrack_Uniform[@]}")
#     output+="/lifetrack/"
#     dataset="lifetrack"
#     ;;
#     'amsa')
#     DP=("${amsa_DP[@]}")
#     TDTR=("${amsa_TDTR[@]}")
#     Uniform=("${amsa_Uniform[@]}")
#     output+="/amsa/"
#     dataset="amsa"
#     ;;
#     'indoor')
#     DP=("${indoor_DP[@]}")
#     TDTR=("${indoor_TDTR[@]}")
#     Uniform=("${indoor_Uniform[@]}")
#     output+="/indoor/"
#     dataset="indoor"
#     ;;
#     *)
#     echo "Error: Invalid dataset specified" >&2
#     return 1
#     ;;
# esac

DP=( $(cut -d ',' -f2 ""$param_path"/"$dataset"_DP.csv" | tail -n +2) )
DP_factors=( $(cut -d ',' -f1 ""$param_path"/"$dataset"_DP.csv" | tail -n +2) )
TDTR=( $(cut -d ',' -f2 ""$param_path"/"$dataset"_TDTR.csv" | tail -n +2) )
TDTR_factors=( $(cut -d ',' -f1 ""$param_path"/"$dataset"_TDTR.csv" | tail -n +2) )
Uniform=( $(cut -d ',' -f2 ""$param_path"/"$dataset"_Uniform.csv" | tail -n +2) )
Uniform_factors=( $(cut -d ',' -f1 ""$param_path"/"$dataset"_Uniform.csv" | tail -n +2) )
output+="/$dataset/"

# for i in "${!DP[@]}";
# do
#     eps="${DP[$i]}"
#     datadir="$output/DP/${DP_factors[$i]}x"
#     mkdir -p "$datadir" && bin/parallel --dataset "$dataset" --prune -k 10 --dp "$eps" --output "$datadir" > "$output/DP/${DP_factors[$i]}x.txt"
#     echo "Completed DP for ${DP_factors[$i]}x"
# done
# echo "Completed run for DP"

# for i in "${!TDTR[@]}";
# do
#     eps="${TDTR[$i]}"
#     datadir="$output/TDTR/${TDTR_factors[$i]}x"
#     mkdir -p "$datadir" && bin/parallel --dataset "$dataset" --prune -k 10 --tdtr "$eps" --output "$datadir" > "$output/TDTR/${TDTR_factors[$i]}x.txt"
#     echo "Completed TDTR for ${TDTR_factors[$i]}x"
# done
# echo "Completed run for TDTR"

for i in "${!Uniform[@]}";
do
    eps="${Uniform[$i]}"
    datadir="$output/Uniform/${Uniform_factors[$i]}x"
    mkdir -p "$datadir" && bin/parallel --dataset "$dataset" --prune -k 10 --uniform "$eps" --output "$datadir" > "$output/Uniform/${Uniform_factors[$i]}x.txt"
    echo "Completed Uniform for ${Uniform_factors[$i]}x"
done