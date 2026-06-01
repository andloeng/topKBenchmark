#!/usr/bin/python3

import argparse
from os import listdir
from os.path import isfile, isdir
import pandas as pd
from collections import defaultdict
import matplotlib.pyplot as plt
import json

def accuracy(result1: list, result2: list, length: int):
    # Size of intersection / k
    return len(set(result1) & set(result2)) / length

parser = argparse.ArgumentParser(description="Calculate retrieval accuracy")
parser.add_argument("baseline", help="Directory containing baseline ranking")
parser.add_argument("dir",help="Directory containing the new rankings")
parser.add_argument("-m",action="store_true",help="Machine-readable (only output the number and nothing else)")
parser.add_argument("-l","--lost-ranks",action="store_true",help="Shows how many times each rank from the baseline was lost from the result")

args = parser.parse_args()

#Original
lost_ranks = defaultdict(int)
total_rank = 0
total_rankings = 0
base = list()
new = list()
for item in listdir(args.baseline):
    #Skip iteration if the item is not a query-directory
    if(not isdir(f"{args.baseline}/{item}")):
        continue
    df = pd.read_csv(f"{args.baseline}/{item}/ranks.csv", sep=",",header=None, usecols=[0,1], names=["traj","rank"])
    base = list(df["traj"])[:50]
    base_ranks = list(df["rank"])
    df = pd.read_csv(f"{args.dir}/{item}/ranks.csv", sep=",",header=None, usecols=[0,1], names=["traj","rank"])
    new = list(df["traj"])
    total_rank += accuracy(base,new,len(new))
    total_rankings += 1

    lost_traj = set(base) - set(new)
    lost = [base_ranks[x] for x,traj in enumerate(base) if traj in lost_traj]
    for x in lost: lost_ranks[x] += 1
if(args.m):
    print(total_rank/total_rankings, end="")
else:
    print("Total accuracy",total_rank/total_rankings, end="")

if(args.lost_ranks):
    lost_ranks = dict(lost_ranks)
    ranks_copy = dict()
    for k,v in lost_ranks.items():
        new_key = int(k[6:])
        ranks_copy[new_key] = round(1-v/total_rankings,3)
        
    ranks_copy = dict(sorted(ranks_copy.items()))
    ranks_json = json.dumps(ranks_copy)
    # plt.plot(ranks_copy.keys(),ranks_copy.values())
    # plt.show()
    print(f", {ranks_json}", end="")

print("\n",end="")