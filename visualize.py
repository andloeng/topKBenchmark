#!/usr/bin/python3

import argparse
from os import walk
import pandas as pd
import matplotlib.pyplot as plt

parser = argparse.ArgumentParser(description="Visualize trajectories")
parser.add_argument("directory", help="Directory containing csv trajectory files")
parser.add_argument("-m", "--multi",action="store_true",help="Graphs provided trajectories in separate windows/figures")

args = parser.parse_args()


for _,_,files in walk(args.directory):
    for idx,f in enumerate(files):
        if(f=="ranks.csv"):
            continue
        if(args.multi):
            plt.figure(idx)
        df = pd.read_csv(args.directory+"/"+f,sep=",")
        plt.plot(df["lat"], df["lon"],label=f)
        plt.legend()
plt.show()
