#!/usr/bin/bash

datasets=('geolife' 'lifetrack' 'amsa' 'indoor')
factors=('2x' '4x' '6x' '8x' '10x' '12x' '14x' '16x' '18x' '20x')

#Compression parameters
geolife_DP=(0.0000061 0.0000425 0.0000227 0.0000644 0.000088 0.0001133 0.00014 0.0001686 0.000199 0.0002308)
geolife_TDTR=(0.0000158 0.000056 0.0001053 0.000162 0.0002253 0.0002967 0.000375 0.000461 0.000553 0.0006515)
geolife_Uniform=(2 4 6 8 10 12 14 16 18 20)

lifetrack_DP=(0.0000133 0.0000616 0.0001383 0.0002386 0.000339 0.000447 0.00057 0.00709 0.000866 0.00104125)
lifetrack_TDTR=(0.0000217 0.0001155 0.00027 0.000461 0.0006908 0.000998 0.001408 0.001994 0.002585 0.003325)
lifetrack_Uniform=(2 4 6 8 10 12 14 16 18 20)

#TODO Fill out
amsa_DP=(0.0000133 0.0000133 0.0000133 0.0000133 0.0000133 0.0000133 0.0000133 0.0000133 0.0000133 0.0000133)
amsa_TDTR=(0.0000217 0.0000217 0.0000217 0.0000217 0.0000217 0.0000217 0.0000217 0.0000217 0.0000217 0.0000217)
amsa_Uniform=(2 4 6 8 10 12 14 16 18 20)

#TODO Fill out
indoor_DP=(0.0000133 0.0000133 0.0000133 0.0000133 0.0000133 0.0000133 0.0000133 0.0000133 0.0000133 0.0000133)
indoor_TDTR=(0.0000217 0.0000217 0.0000217 0.0000217 0.0000217 0.0000217 0.0000217 0.0000217 0.0000217 0.0000217)
indoor_Uniform=(2 4 6 8 10 12 14 16 18 20)


#Arrays to be used
DP=()
TDTR=()
Uniform=()
output="$2"
dataset=""
if [ ! -d "$output" ]; then
    echo "Error: $2 does not exist" >&2
    return 1
fi

case "$1" in
    'geolife')
    DP=("${geolife_DP[@]}")
    TDTR=("${geolife_TDTR[@]}")
    Uniform=("${geolife_Uniform[@]}")
    output+="/geolife/"
    dataset="geolife"
    ;;
    'lifetrack')
    DP=("${lifetrack_DP[@]}")
    TDTR=("${lifetrack_TDTR[@]}")
    Uniform=("${lifetrack_Uniform[@]}")
    output+="/lifetrack/"
    dataset="lifetrack"
    ;;
    'amsa')
    DP=("${amsa_DP[@]}")
    TDTR=("${amsa_TDTR[@]}")
    Uniform=("${amsa_Uniform[@]}")
    output+="/amsa/"
    dataset="amsa"
    ;;
    'indoor')
    DP=("${indoor_DP[@]}")
    TDTR=("${indoor_TDTR[@]}")
    Uniform=("${indoor_Uniform[@]}")
    output+="/indoor/"
    dataset="indoor"
    ;;
    *)
    echo "Error: Invalid dataset specified" >&2
    return 1
    ;;
esac


for i in "${!DP[@]}";
do
    eps="${DP[$i]}"
    datadir="$output/DP/${factors[$i]}"
    mkdir -p "$datadir" && bin/parallel --dataset "$dataset" --prune -k 10 --dp "$eps" --output "$datadir" > "$output/DP/${factors[$i]}.txt"
    echo "Completed DP for ${factors[$i]}"
done
echo "Completed run for DP"

for i in "${!TDTR[@]}";
do
    eps="${TDTR[$i]}"
    datadir="$output/TDTR/${factors[$i]}"
    mkdir -p "$datadir" && bin/parallel --dataset "$dataset" --prune -k 10 --tdtr "$eps" --output "$datadir" > "$output/TDTR/${factors[$i]}.txt"
    echo "Completed TDTR for ${factors[$i]}"
done
echo "Completed run for TDTR"

for i in "${!Uniform[@]}";
do
    eps="${Uniform[$i]}"
    datadir="$output/Uniform/${factors[$i]}"
    mkdir -p "$datadir" && bin/parallel --dataset "$dataset" --prune -k 10 --uniform "$eps" --output "$datadir" > "$output/Uniform/${factors[$i]}.txt"
    echo "Completed Uniform for ${factors[$i]}"
done