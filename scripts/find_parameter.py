#!/usr/bin/python3

import argparse
import subprocess as sp
from decimal import Decimal

def epsilon_binary_search(ratio:int, cmd:list, upper:float, lower:float):
    arg = (upper+lower)/2
    cmd[-1] = str(arg)
    result = sp.run(cmd,capture_output=True, text=True)
    print(ratio,arg,result.stdout)

    #If arg gives ratio to given precision, return arg
    if(round(float(Decimal(result.stdout)),2) == float(ratio)):
        return arg
    
    #Otherwise repeat search recursively
    if(float(Decimal(result.stdout)) > ratio):
        return epsilon_binary_search(ratio,cmd,arg, lower)
    else:
        return epsilon_binary_search(ratio,cmd,upper,arg)



def main():
    results = list()
    parser = argparse.ArgumentParser(description="Finds appropriate epsilon parameter for compression ratios")
    parser.add_argument("dataset", help="Name of the dataset to be used", choices=["geolife", "lifetrack", "amsa", "indoor"])
    parser.add_argument("algorithm",help="Algorithm you want parameters for", choices=["dp", "tdtr"])
    parser.add_argument("-l", "--limit", nargs="?", const=10, default=None,type=int,help="Upper limit for integer compression ratios to find")
    parser.add_argument("-n" "--number", type=int,help="Specific factor you wish to find")


    args = parser.parse_args()
    base_command =""
    match args.algorithm:
        case "dp":
            base_command = f"bin/compress --dataset {args.dataset} --dp EPSILON"
        case "tdtr":
            base_command = f"bin/compress --dataset {args.dataset} --tdtr EPSILON"


    base_array = base_command.split(" ")
    if not (args.limit == None):
        for i in range(2,args.limit+1, 2):
            results.append((i,epsilon_binary_search(i,base_array,1.0,0.0)))
        
    if not (args.n__number == None):
        results.append((args.n__number,epsilon_binary_search(args.n__number,base_array,1.0,0.0)))

    print(results)


    

if(__name__ == "__main__"):
    main()