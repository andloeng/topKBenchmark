#!/usr/bin/python3

import argparse
from os import listdir
from os.path import isfile, isdir
import pandas as pd

def accuracy(result1: list, result2: list, length: int):
    # Size of intersection / k
    return len(set(result1) & set(result2)) / length

parser = argparse.ArgumentParser(description="Calculate retrieval accuracy")
parser.add_argument("baseline", help="Directory containing baseline ranking")
parser.add_argument("dir",help="Directory containing the new rankings")
parser.add_argument("-m",action="store_true",help="Machine-readable (only output the number and nothing else)")

args = parser.parse_args()

#Original
total_rank = 0
total_rankings = 0
base = list()
new = list()
for item in listdir(args.baseline):
    #Skip iteration if the item is not a query-directory
    if(not isdir(f"{args.baseline}/{item}")):
        continue
    df = pd.read_csv(f"{args.baseline}/{item}/ranks.csv", sep=",",header=None, usecols=[0], names=["traj"])
    base = list(df["traj"])
    df = pd.read_csv(f"{args.dir}/{item}/ranks.csv", sep=",",header=None, usecols=[0], names=["traj"])
    new = list(df["traj"])
    total_rank += accuracy(base,new,len(base))
    total_rankings += 1
if(args.m):
    print(total_rank/total_rankings)
else:
    print("Total accuracy",total_rank/total_rankings)