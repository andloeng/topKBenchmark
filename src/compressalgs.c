#include "topKBenchmark/compressalgs.h"
#include <stdlib.h>
#include <stdio.h>
#include "topKBenchmark/trajtypes.h"
#include "topKBenchmark/trajmath.h"
#include <math.h>
#include <string.h>

#define max(a,b) ((a) > (b) ? (a) : (b))
#define min(a,b) ((a) < (b) ? (a) : (b))

//Perpendicular Euclidean Distance
// p is point to be discarded, a1 and a2 are the endpoints of the anchor-segment
real_t ped(point_t p, point_t a1, point_t a2) {
    //See Zhang2018 for clear alg reference
    real_t res;
    long double top = (a2.lon-a1.lon)*p.lat - (a2.lat-a1.lat)*p.lon + a2.lat*a1.lon - a2.lon*a1.lat;
    top = fabsl(top);
    real_t bottom = sqrt(d(&a1,&a2));
    res  = top/bottom;
    return res;
}

//Synchronized Euclidean Distance
// p is point to be discarded, a1 and a2 are the endpoints of the anchor-segment
real_t sed(point_t p, point_t a1, point_t a2) {
    //See Zhang2018 for clear alg reference, Meratnia2005 for alg intuition
    real_t res;
    point_t P = {0,0,0,{},""};
    P.lat = a1.lat + (a2.lat-a1.lat)/(a2.ts.tv_sec-a1.ts.tv_sec) * (p.ts.tv_sec-a1.ts.tv_sec);
    P.lon = a1.lon + (a2.lon-a1.lon)/(a2.ts.tv_sec-a1.ts.tv_sec) * (p.ts.tv_sec-a1.ts.tv_sec);
    res = d(&p,&P);
    return sqrt(res);
}

traj_t *compressUniform(traj_t *t, int n, traj_t *res) {

    res->traj = t->traj;
    res->length = 0;
    //Initial capacity for point list, dynamically increased in loop
    int cap = 10;
    res->points = malloc(sizeof(point_t)*cap);
    // res->points = realloc(res->points,sizeof(point_t)*cap);
    if(res->points == NULL) {
        perror("Failed to allocate memory for trajectory compression");
        exit(EXIT_FAILURE);
    }

    //Includes every nth point in new trajectory
    int j=0;
    for(int i=0; i<t->length; i+=n) {

        //Realloc more memory if not enough space for point
        if(res->length +1 > cap) {
            cap *= 2;
            res->points = realloc(res->points,sizeof(point_t)*cap);
            if(res->points == NULL) {
                perror("Failed to allocate memory for trajectory compression");
                exit(EXIT_FAILURE);
            }
        }
        //Insert point, update length
        res->points[j] = t->points[i];
        res->length++;

        j++;
    }
    // printf("n=%d, j=%d, tLen=%d, newLen=%d\n",n,j,t->length, res->length);
    //Shrink memory if overuse
    res->points = realloc(res->points,sizeof(point_t)*res->length);
    if(res->points == NULL) {
        perror("Failed to shrink memory post compression");
        exit(EXIT_FAILURE);
    }
    return res;
}

traj_t DPRecursive(traj_t *t, int anchorIdx, int floatIdx, real_t threshold, real_t (*distFunction)(point_t p, point_t aP, point_t fP)) {
    point_t anchorP = t->points[anchorIdx];
    point_t floatP =  t->points[floatIdx];
    real_t currMax = 0;
    real_t temp;
    traj_t res = {t->traj,NULL,0};

    int currMaxIdx = -1;
    // printf("------------------------------------------\n");
    // printf("anchor=%d, float=%d, e=%lf\n",anchorIdx,floatIdx,threshold);
    for(int i=anchorIdx; i<floatIdx; i++) {
        temp = max(distFunction(t->points[i],anchorP,floatP),currMax);
        if(temp!=currMax) {
            currMax=temp;
            currMaxIdx = i;
        }
        // printf("ped=%lf\n",ped(t->points[i],anchorP,floatP));
    }
    if(currMax>threshold) {
        //Recursively solve for left and right segment
        traj_t left = DPRecursive(t,anchorIdx,currMaxIdx,threshold,distFunction);
        traj_t right = DPRecursive(t,currMaxIdx,floatIdx,threshold,distFunction);

        //Allocate memory
        res.points = malloc(sizeof(point_t)*(left.length+right.length-1));
        if(res.points == NULL) {
            perror("Failed to allocate memory for DP recursive case");
            exit(EXIT_FAILURE);
        }
        res.length = left.length+right.length-1;
        //Merge return values and return
        memcpy(res.points,left.points,left.length*sizeof(point_t));
        memcpy(res.points+left.length,right.points+1,(right.length-1)*sizeof(point_t));
        free(left.points);
        free(right.points);
        return res;
    }
    res.points = malloc(sizeof(point_t)*2);
    if(res.points == NULL) {
        perror("Failed to allocate memory for DP base case");
        exit(EXIT_FAILURE);
    }

    res.points[0] = anchorP;
    res.points[1] = floatP;
    res.length = 2;
    return res;
}

traj_t *compressDP(traj_t *t, real_t epsilon, traj_t *res) {
    *res = DPRecursive(t,0,t->length-1,epsilon, ped);
    return res;
}

traj_t *compressDPHull(traj_t *t, real_t epsilon) {
    if(epsilon<2) {return t;}
    return t;
}

traj_t *compressTDTR(traj_t *t, real_t epsilon, traj_t *res) {
    *res = DPRecursive(t,0,t->length-1,epsilon,sed);
    return res;
}