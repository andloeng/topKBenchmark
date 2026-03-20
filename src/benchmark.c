// #define _POSIX_C_SOURCE 199309L
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <sys/stat.h>
#include <getopt.h>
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
enum algorithm {
    UNIFORM=1, DP, TDTR
};
struct benchmarkArguments {
    int K;
    char dataset[40];
    enum algorithm alg;
    int n;
    real_t epsilon;
    int prune;
};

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

int handleArguments(int argc, char *argv[], struct benchmarkArguments *args) {
    enum opt_flags {
        OPT_D = 1 << 0,
        OPT_D_LONG = 1 << 1,
        OPT_T = 1 << 2,
        OPT_T_LONG = 1 << 3,
        OPT_U = 1 << 4,
        OPT_U_LONG = 1 << 5,
        OPT_DATASET_LONG = 1 << 6,
        OPT_K = 1 << 7,
        OPT_PRUNE_LONG = 1 << 8
    };
    int c;
    int opts = 0;
    int exclusive_opts = OPT_D | OPT_T | OPT_U | OPT_D_LONG | OPT_T_LONG | OPT_U_LONG;
    args->n = 0;
    args->epsilon = 0.0;
    args->alg = 0;
    args->prune = 0;

    while(1) {
        int option_index = 0;
        static struct option long_options[] = {
            {"uniform", required_argument, 0, 1},
            {"dp", required_argument, 0, 2},
            {"tdtr", required_argument, 0, 3},
            {"dataset", required_argument,0,4},
            {"prune", no_argument,0,5},
            {0,0,0,0}
        };
        const char * optstring = "d:t:u:k:";
        c = getopt_long(argc,argv,optstring,long_options,&option_index);

        if(c == -1){
            break;
        }
        switch(c) {
            case 0:
                printf("option %s", long_options[option_index].name);
                if(optarg)
                    printf(" with arg %s", optarg);
                printf("\n");
                break;
            case UNIFORM:
                opts |= OPT_U_LONG;
                args->alg = UNIFORM;
                if(optarg)
                    args->n = atoi(optarg);
                break;
            case DP:
                opts |= OPT_D_LONG;
                args->alg = DP;
                if(optarg)
                    args->epsilon = atof(optarg);
                break;
            case TDTR:
                opts |= OPT_T_LONG;
                args->alg = TDTR;
                if(optarg)
                    args->epsilon = atof(optarg);
                break;
            //Dataset long-argument
            case 4:
                opts |= OPT_DATASET_LONG;
                if(optarg)
                    strncpy(args->dataset,optarg,39);
                break;
            //Prune switch
            case 5:
                opts |= OPT_PRUNE_LONG;
                args->prune = 1;
                break;
            case 'd':
                opts |= OPT_D;
                args->alg = DP;
                if(optarg)
                    args->epsilon = atof(optarg);
                break;
            case 't':
                opts |= OPT_T;
                args->alg = TDTR;
                if(optarg)
                    args->epsilon = atof(optarg);
                break;
            case 'u':
                opts |= OPT_U;
                args->alg = UNIFORM;
                if(optarg)
                    args->n = atoi(optarg);
                break;
            case 'k':
                opts |= OPT_K;
                if(optarg)
                    args->K = atoi(optarg);
                break;
            case '?':
                break;
            default:
                printf("?? getopt returned character code 0%o ??\n",c);
        }
    }
    //If dataset unspecified, default to geolife
    if(!(opts & OPT_DATASET_LONG)) {
        strncpy(args->dataset,"geolife",39);
    }
    if(!(opts & OPT_K)) {
        fprintf(stderr, "%s: You must specifiy a value for K\n", argv[0]);
        exit(EXIT_FAILURE);
    }
    if(__builtin_popcount(opts & exclusive_opts) > 1) {
        fprintf(stderr, "%s: You must specifiy at most one of -d, -t, -u, --dp, --tdtr, or --uniform\n",argv[0]);
        exit(EXIT_FAILURE);
    }
    if(optind < argc) {
        printf("non-option argv-elements: ");
        while (optind < argc) {
            printf("%s ", argv[optind++]);
        }
        printf("\n");
    }
    printf("dataset=%s\n",args->dataset);
    printf("k=%d,n=%d, eps=%lf, alg=%d\n",args->K,args->n,args->epsilon,args->alg);

    return 0;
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


trajRank_t *topKSearch(traj_t *trajectories, size_t trajCount, traj_t *query, int K, trajRank_t *buffer, int doPruning) {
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
    if(doPruning) {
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
    }
    else {
        for(size_t j=0; j<trajCount; j++) {
            // printf("traj=%d, dtw=%lf\n",trajectories[j].traj, DTWDist(&trajectories[j], &queries[0],50));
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

int main(int argc, char *argv[]) {
    struct benchmarkArguments args;
    handleArguments(argc,argv,&args);
    printf("K=%d, dataset=%s, alg=%d, n=%d, epsilon=%lf",args.K, args.dataset, args.alg, args.n, args.epsilon);

    traj_t *trajectories;
    traj_t *queries;
    int K;
    if(args.prune) {
        K = args.K*10;
    }
    else {
        K = args.K;
    }
    //Initial trajectory-count
    //TODO adjust traj_count when using lots of data, using low number for testing
    size_t trajCount = 2;
    size_t queryCount = 2;
    char* datasetBaseDir = "/datadrive/Datasets/test-exports/";

    //Size is length of basedir + maxlength of datasetName + 4 chars (.csv) + 1 nullterminator
    char* trajFile = malloc((strlen(datasetBaseDir)+40+4+1)*sizeof(char));

    //Size is length of basedir + maxlength of datasetName + sizeof additional chars ('queries100.csv) + 1 nullterminator
    char* queryFile = malloc((strlen(datasetBaseDir)+40+strlen("-queries100.csv")+1)*sizeof(char));
    if(trajFile == NULL || queryFile == NULL) {
        perror("Failed to allocate memory for filenames");
        exit(EXIT_FAILURE);
    }
    sprintf(trajFile,"%s%s%s",datasetBaseDir,args.dataset,".csv");
    sprintf(queryFile,"%s%s%s",datasetBaseDir,args.dataset,"-queries100.csv");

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
    free(trajFile);
    queries = readCsv(&queryFile, queries, &queryCount);
    printf("Loaded query trajectories\n");
    free(queryFile);
    #ifdef _OPENMP
    #pragma omp parallel 
    #endif
    {
        if(args.alg > 0) {
            #ifdef _OPENMP
            #pragma omp for
            #endif
            for(size_t i=0; i<trajCount; i++) {
                traj_t temp = trajectories[i];
                switch (args.alg) {
                    case UNIFORM:
                        compressUniform(&temp,args.n,&trajectories[i]);
                        break;
                    case DP:
                        compressDP(&temp,args.epsilon,&trajectories[i]);
                        break;
                    case TDTR:
                        compressTDTR(&temp, args.epsilon,&trajectories[i]);
                        break;
                    default:
                        break;
                }
                //Free the original trajectory heap-space
                free(temp.points);
                temp.points = NULL;
            }

            #ifdef _OPENMP
            #pragma omp for
            #endif
            for(size_t i=0; i<queryCount; i++) {
                traj_t temp = queries[i];
                switch (args.alg) {
                    case UNIFORM:
                        compressUniform(&temp,args.n,&queries[i]);
                        break;
                    case DP:
                        compressDP(&temp,args.epsilon,&queries[i]);
                        break;
                    case TDTR:
                        compressTDTR(&temp, args.epsilon,&queries[i]);
                        break;
                    default:
                        break;
                }
                //Free the original trajectory heap-space
                free(temp.points);
                temp.points = NULL;
            }
            printf("Compressed all trajectories with alg=%d\n", args.alg);
        }
        trajRank_t *buffer = malloc(K*sizeof(trajRank_t));
        // char *compDir = "compressTest/";
        // size_t beforeSize = 0;
        // size_t afterSize = 0;
        #ifdef _OPENMP
        #pragma omp for
        #endif
        for(size_t i=0; i<queryCount; i++) {
            char outputDir[sizeof("topKData/")+18];
            buffer = topKSearch(trajectories,trajCount,&queries[i],K,buffer,args.prune);
            printf("Computed all similarities for query %ld\n", i);
    
            sprintf(outputDir,"topKData/%ld",i);
            saveResults(&buffer,args.K,outputDir);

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