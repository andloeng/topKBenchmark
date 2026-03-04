#include "topKBenchmark/dtw.h"
#include <stdlib.h>
#include <stdio.h>
#include "topKBenchmark/trajmath.h"

#define max(a,b) ((a) > (b) ? (a) : (b))
#define min(a,b) ((a) < (b) ? (a) : (b))
#define __REAL_MAX__ __DBL_MAX__
//Takes in trajectory pointer traj1 and traj2
real_t DTWDist(traj_t* s, traj_t* t, int w) {
    int n = s->length;
    int m = t->length;
    // real_t distance;

    
    //Adapt window size if needed
    w = max(w, abs(n-m));

    real_t* prev = malloc((m+1)*sizeof(real_t));
    real_t* curr = malloc((m+1)*sizeof(real_t));
    if(prev==NULL || curr==NULL) {
        perror("Could not allocate memory to DTW");
        exit(EXIT_FAILURE);
    }

    // real_t* DTW = malloc((n+1)*(m+1)*sizeof(real_t));
    // if(DTW==NULL) {
    //     perror("Could not allocate memory to DTW");
    //     exit(EXIT_FAILURE);
    // }
    for(int j=0; j<=m; j++) {
        prev[j] = __REAL_MAX__;
    }
    prev[0] = 0;
    for(int i=1; i<=n; i++) {
        curr[0] = __REAL_MAX__;

        int j_start = max(1, i-w);
        int j_end = min(m, i+w);
        for(int j=1; j<=m; j++) {
            curr[j] = __REAL_MAX__;
        }

        for(int j=j_start; j<=j_end; j++) {
            real_t cost = d(&s->points[i-1], &t->points[j-1]);
            curr[j] = cost + min(
                min(prev[j], curr[j-1]),
                prev[j-1]
            );
        }
        real_t *tmp = prev;
        prev = curr;
        curr = tmp;
    }
    // for(int i=0; i<(n+1)*(m+1); i++) {
    //     DTW[i] = __REAL_MAX__;
    // }
    // DTW(0,0) = 0;
    // for(int i=1; i<=n; i++) {
    //     for(int j=max(1,i-w); j<=min(m,i+w); j++) {
    //         DTW(i,j) = 0;
    //     }
    // }


    //Find distance
    // real_t cost;
    // for(int i=1; i<=n; i++) {
    //     for(int j=max(1,i-w); j<=min(m,i+w); j++) {
    //         cost = d(&s->points[i-1], &t->points[j-1]);
    //         // cost calculation        insertion   deletion     match
    //         DTW(i,j) = cost + min( min(DTW(i-1,j), DTW(i,j-1)), DTW(i-1,j-1) );
    //     }
    // }

    // distance = DTW(n,m);
    // free(DTW);
    real_t distance = prev[m];
    free(prev);
    free(curr);

    return distance;
}