#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <math.h>
#include "topKBenchmark/trajio.h"
#include "topKBenchmark/compressalgs.h"
#include "topKBenchmark/trajtypes.h"
#include "topKBenchmark/dtw.h"
#ifdef _OPENMP
#include <omp.h>
#endif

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

int main() {
    traj_t *trajectories;
    traj_t *queries;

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
    trajectories = readCsv(&trajFile, trajectories, &trajCount);
    printf("Loaded trajectories\n");
    queries = readCsv(&queryFile, queries, &queryCount);
    printf("Loaded query trajectories\n");

    traj_t *globalbuffer = malloc(sizeof(traj_t)*trajCount);
    if(globalbuffer==NULL) {
        perror("Failed to allocate buffer for compression");
        exit(EXIT_FAILURE);
    }
    size_t beforeSize = 0;
    size_t afterSize = 0;
    #ifdef _OPENMP
    #pragma omp parallel
    #endif
    {
        
        #ifdef _OPENMP
        #pragma omp for
        #endif
        for(size_t i=0; i<trajCount; i++) {
            // Compression testing
    
            traj_t init = {0,NULL,0};
            traj_t *comp = &init;
            

            comp = compressDP(&trajectories[i],0.002,comp);
            beforeSize += trajectories[i].length;
            afterSize += comp->length;
            globalbuffer[i] = *comp;

        }

    }
    printf("bef=%ld, aft=%ld, Total compression ratio=%lf\n", beforeSize, afterSize,beforeSize/(real_t)afterSize);
    size_t start = (size_t)(rand() % (trajCount));
    size_t end = start+100;
    char *compDir = "compressTest/";
    for(size_t i = start; i<end; i++) {
            char filename[80];
            // Make directory for query-separation
            sprintf(filename,"%s%ld",compDir,i);
            mkdir(filename,0755);
    
            //Save uncompressed
            sprintf(filename,"%s%ld/%ld.csv",compDir,i,i);
            saveTrajToCsv(&trajectories[i],filename);

            //Save compressed
            sprintf(filename,"%s%ld/%ld-comp.csv",compDir,i,i);
            saveTrajToCsv(&globalbuffer[i],filename);

            printf("i=%ld, traj=%d, dist=%lf, ratio=%lf\n",
                i, //iteration number/filename
                trajectories[i].traj, //traj_id
                DTWDist(&trajectories[i], &globalbuffer[i],(int)floor(globalbuffer[i].length*0.1)), //self-dist
                trajectories[i].length/(real_t)globalbuffer[i].length); //compression-ratio
    }

    traj_t* toFree[] = {trajectories, queries,globalbuffer};
    int lengths[] = {trajCount, queryCount,trajCount};
    freeMemory(toFree,lengths,3);
    return 0;
}