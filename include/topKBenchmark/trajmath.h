#ifndef TRAJ_MATH_H
#define TRAJ_MATH_H 1
#include "topKBenchmark/trajtypes.h"
static inline int findIndexOfMax(real_t *arr, int length) {
    int curr;
    real_t best = 0;

    for(int i=0; i<length; i++) {
        if(arr[i] > best) {
            curr = i;
            best = arr[i];
        }
    }
    return curr;
}

static inline real_t findMax(real_t *arr, int length) {
    real_t best = 0;
    for(int i=0; i<length; i++) {
        best = arr[i] > best ? arr[i] : best;
    }
    return best;
}

//Distance function between points
static inline real_t d(const point_t* p1, const point_t* p2) {
    //Return squared Euclidean distance
    real_t dx = p2->lat - p1->lat;
    real_t dy = p2->lon - p1->lon;
    return (dx*dx + dy*dy);
}
#endif