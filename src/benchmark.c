// #define _POSIX_C_SOURCE 199309L
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <sys/stat.h>
#include "topKBenchmark/trajtypes.h"
#include "topKBenchmark/dtw.h"
#include "topKBenchmark/trajio.h"
#include "topKBenchmark/lbkeogh.h"
#include "topKBenchmark/compressalgs.h"
#include "topKBenchmark/trajmath.h"

//For fun including openmp
#ifdef _OPENMP
#include <omp.h>
#endif

#define __REAL_MAX__ __DBL_MAX__
#define max(a,b) ((a) > (b) ? (a) : (b))
#define min(a,b) ((a) < (b) ? (a) : (b))
#define DTW(i,j) DTW[(i)*(m+1)+(j)]


// real_t* DTW = NULL;

//TODO remove
size_t overallPruned = 0;

static void freeMemory( traj_t** trajLists, int lengths[], int num ) {
    //Loop through all given arrays
    for(int i=0; i<num; i++) {
        for(int j=0; j<lengths[i]; j++) {
            free(trajLists[i][j].points);
            trajLists[i][j].points = NULL;
        }

        free(trajLists[i]);
        trajLists[i] = NULL;
    }
    // if(DTW!=NULL) {
    //     free(DTW);
    // }
}

static int trajRankComp(const void *a, const void *b) {
    const trajRank_t *ta = (const trajRank_t *)a;
    const trajRank_t *tb = (const trajRank_t *)b;
    return ((ta->dist) > (tb->dist)) - (ta->dist < tb->dist);
}
//TODO Implement/figure out how pointCompare should work,
//when comparing with Upper we need to know if either coordinate is higher than U
//when comparing with Lower we need to know if either coordinate is lower than L
//probably calls for comparison that isn't compatible with qsort (though that probably doesn't matter)

static inline int pointLargerThan(const point_t *a, const point_t *b) {
    return ((a->lat - b->lat) > 0) || ((a->lon - b->lon) > 0);
}

static inline int pointSmallerThan(const point_t *a, const point_t *b) {
    return ((a->lat - b->lat) < 0) || ((a->lon - b->lon) < 0);
}


trajRank_t *topKSearch(traj_t *trajectories, size_t trajCount, traj_t *query, int K, trajRank_t *buffer) {
    //Variable declaration
    real_t candDist;
    real_t currMax = __REAL_MAX__;
    int currMaxIdx = 0;

    //Get bounds for Keogh
    point_t *U = malloc(query->length*sizeof(point_t));
    point_t *L = malloc(query->length*sizeof(point_t));
    if(U==NULL || L==NULL) {
        perror("Failed to allocate memory for Keogh bounds");
        exit(EXIT_FAILURE);
    }
    U = keoghUpper(query ,U, 50);
    L = keoghLower(query, L, 50);

    //Initialize buffers
    real_t *distBuffer = malloc(K*sizeof(real_t));
    traj_t **trajIdBuffer = malloc(K*sizeof(traj_t*));
    if(distBuffer == NULL || trajIdBuffer == NULL) {
        perror("Failed to allocate memory for topK buffers");
        exit(EXIT_FAILURE);
    }
    for(int i=0; i<K; i++) {
        distBuffer[i] = __REAL_MAX__;
    }
    // printTraj(&trajectories[1180]);
    int pruned = 0;
    for(size_t j=0; j<trajCount; j++) {
        // printf("traj=%d, dtw=%lf\n",trajectories[j].traj, DTWDist(&trajectories[j], &queries[0],50));

        //Check current candidate with Keogh
        //TODO Uncommend Keogh, commented for testing
        candDist = LB_Keogh(query, &trajectories[j], U, L);
        if(candDist > currMax) { pruned++;continue; }

        //If not pruned, calculate distance
        candDist = DTWDist(&trajectories[j],query,50);
        //Exit loop-iteration if distance not lower than current worst match
        if(candDist > currMax) { continue; }

        //Update buffer with new match, replacing the worst
        distBuffer[currMaxIdx] = candDist;
        trajIdBuffer[currMaxIdx] = &trajectories[j];

        //Update current max
        currMax = findMax(distBuffer,K);
        currMaxIdx = findIndexOfMax(distBuffer,K);
    }
    overallPruned += (size_t)pruned;
    // printf("Pruned %d out of %ld\n", pruned,trajCount);
        
    // printf("%lf",DTWDist(&trajectories[1080], &queries[0], 2));

    //Create rank structures
    for(int i=0; i<K; i++) {
        trajRank_t temp;
        temp.dist = distBuffer[i];
        temp.traj = trajIdBuffer[i];
        buffer[i] = temp;
    }
    free(distBuffer);
    free(trajIdBuffer);
    free(U);
    free(L);
    qsort(buffer,K,sizeof(trajRank_t),trajRankComp);
    //Add rankings
    for(int i = 0; i<K; i++) { buffer[i].rank = i+1; }
    return buffer;
}

int main() {
    traj_t *trajectories;
    traj_t *queries;
    int K = 10;
    printf("%ld",sizeof(point_t));
    //Initial trajectory-count
    //TODO adjust traj_count when using lots of data, using low number for testing
    size_t trajCount = 2;
    size_t queryCount = 2;
    char* trajFile = "/datadrive/Datasets/test-exports/geolife.csv";
    char* queryFile = "/datadrive/Datasets/test-exports/geolife-queries100.csv";

    trajectories = malloc(trajCount*sizeof(traj_t));
    if(trajectories == NULL) {
        perror("Failed to allocate memory for trajectories");
        exit(EXIT_FAILURE);
    }

    queries = malloc(queryCount*sizeof(traj_t));
    if(queries == NULL) {
        perror("Failed to allocate memory for queries");
        exit(EXIT_FAILURE);
    }

    // DTW = malloc(2500*2500*sizeof(real_t));
    // if(DTW==NULL) {
    //     perror("Failed to allocate memory for DTW matrix");
    //     exit(EXIT_FAILURE);
    // }

    trajectories = readCsv(&trajFile, trajectories, &trajCount);
    printf("Loaded trajectories\n");
    queries = readCsv(&queryFile, queries, &queryCount);
    printf("Loaded query trajectories\n");
    #ifdef _OPENMP
    #pragma omp parallel 
    #endif
    {

        trajRank_t *buffer = malloc(K*sizeof(trajRank_t));
        // char *compDir = "compressTest/";
        // size_t beforeSize = 0;
        // size_t afterSize = 0;
        #ifdef _OPENMP
        #pragma omp for
        #endif
        for(size_t i=0; i<queryCount; i++) {
            char outputDir[sizeof("topKData/")+18];
            buffer = topKSearch(trajectories,trajCount,&queries[i],K,buffer);
            printf("Computed all similarities for query %ld\n", i);
    
            sprintf(outputDir,"topKData/%ld",i);
            saveResults(&buffer,10,outputDir);

            //Compression testing

            // traj_t init = {0,NULL,0};
            // traj_t *comp = &init;
            // char filename[80];
            // // Make directory for query-separation
            // sprintf(filename,"%s%ld",compDir,i);
            // mkdir(filename,0755);

            // //Save uncompressed
            // sprintf(filename,"%s%ld/%ld.csv",compDir,i,i);
            // saveTrajToCsv(&queries[i],filename);

            //DP test
            // real_t jMax = 0.002;
            // real_t jStep = 0.00005;
            // for(real_t j=jStep; j<jMax; j+=jStep) {
            //     // printf("j=%lf\n",j);
            //     comp = compressDP(&queries[i],j,comp);
            //     sprintf(filename,"%s%ld/%lde=%lf.csv",compDir,i,i,j);
            //     printf("i=%ld ,epsilon=%lf, dist=%lf\n",i,j,DTWDist(&queries[i],comp,50));
            //     if(j>=jMax-jStep) {
            //         beforeSize += (size_t)queries[i].length;
            //         afterSize += (size_t)comp->length;
            //     }
            //     saveTrajToCsv(comp,filename);
            //     free(comp->points);
            //     comp->points=NULL;
            //     comp->length=0;
            // }

            //Uniform test
            // for(int n=2; n<20; n++) {
            //     comp = compressUniform(&queries[i],n,comp);
            //     sprintf(filename,"%s%ld/%ldn=%d.csv",compDir,i,i,n);
            //    // printf("n=%d, dist=%lf\n",n,DTWDist(&queries[i],comp,50));
            //     saveTrajToCsv(comp,filename);
            //     free(comp->points);
            //     comp->points=NULL;
            //     comp->length=0;
            // }
        }
        // printf("bef=%ld, aft=%ld, Total compression ratio=%lf\n", beforeSize, afterSize,beforeSize/(real_t)afterSize);
        free(buffer);
    }

    //TODO Change queryCount to the actual number, using 1 for testing purposes
    // #pragma omp parallel for
    printf("Overall prune-ratio: %lf",((real_t)overallPruned/(queryCount*trajCount)));

    //Free the memory
    traj_t* toFree[] = {trajectories, queries};
    int lengths[] = {trajCount, queryCount};
    freeMemory(toFree, lengths, 2);

    return 0;
}
//Correct top10 output for traj=1417
//10915
//1417
//1449
//1439
//1515
//1465
//1394
//8520
//8528
//8521