#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <math.h>
#include <getopt.h>
#include "topKBenchmark/trajio.h"
#include "topKBenchmark/compressalgs.h"
#include "topKBenchmark/trajtypes.h"
#include "topKBenchmark/dtw.h"
#ifdef _OPENMP
#include <omp.h>
#endif

enum algorithm {
    UNIFORM=1, DP, TDTR
};

struct limit {
    int min;
    int max;
};

struct range {
    real_t min;
    real_t max;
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

static real_t findParameter( traj_t* trajectories, size_t trajCount,enum algorithm alg, struct range bounds, int factor ) {
    size_t beforeSize;
    size_t afterSize;
    real_t achievedFactor;
    real_t margin = 0.005;
    real_t eps = (bounds.max + bounds.min)/2;
    // printf("eps=%lf, bounds=%lf,%lf\n",eps,bounds.min,bounds.max);
    switch (alg) {
    case DP:
        #ifdef _OPENMP
        #pragma omp parallel
        #endif
        {
            traj_t temp = {0,NULL,0};
            size_t localBefore = 0;
            size_t localAfter = 0;
            #ifdef _OPENMP
            #pragma omp for
            #endif
            for(size_t i=0; i<trajCount; i++) {
                compressDP(&trajectories[i],eps,&temp);
                localBefore += trajectories[i].length;
                localAfter += temp.length;

                temp.length = 0;
                free(temp.points);
                temp.points = NULL;
                temp.traj = 0;
            }

            #ifdef _OPENMP
            #pragma omp critical
            #endif
            {
                beforeSize += localBefore;
                afterSize += localAfter;
            }
        }
        achievedFactor = beforeSize / (real_t)afterSize;
        if(fabs(achievedFactor-factor) <= margin) {
            return eps;
        }
        else if(achievedFactor > factor) {
            struct range newBounds = {bounds.min,eps};
            return findParameter(trajectories,trajCount,alg,newBounds,factor);
        }
        else if(achievedFactor < factor) {
            struct range newBounds = {eps,bounds.max};
            return findParameter(trajectories,trajCount,alg,newBounds,factor);
        }
        else {
            return -1.0;
        }
        break;
    case TDTR:
        #ifdef _OPENMP
        #pragma omp parallel
        #endif
        {
            traj_t temp = {0,NULL,0};
            size_t localBefore = 0;
            size_t localAfter = 0;
            #ifdef _OPENMP
            #pragma omp for
            #endif
            for(size_t i=0; i<trajCount; i++) {
                compressTDTR(&trajectories[i],eps,&temp);
                localBefore += trajectories[i].length;
                localAfter += temp.length;


                temp.length = 0;
                free(temp.points);
                temp.points = NULL;
                temp.traj = 0;
            }

            #ifdef _OPENMP
            #pragma omp critical
            #endif
            {
                beforeSize += localBefore;
                afterSize += localAfter;
            }
        }
        achievedFactor = beforeSize / (real_t)afterSize;
        if(fabs(achievedFactor-factor) <= margin) {
            return eps;
        }
        else if(achievedFactor > factor) {
            struct range newBounds = {bounds.min,eps};
            return findParameter(trajectories,trajCount,alg,newBounds,factor);
        }
        else if(achievedFactor < factor) {
            struct range newBounds = {eps,bounds.max};
            return findParameter(trajectories,trajCount,alg,newBounds,factor);
        }
        else {
            return -1.0;
        }
        break;
    case UNIFORM:
        return (real_t)factor;
        break;
    default:
        return -1.0;
        break;
    }
}

int main(int argc, char *argv[]) {
    enum opt_flags {
        OPT_D = 1 << 0,
        OPT_D_LONG = 1 << 1,
        OPT_T = 1 << 2,
        OPT_T_LONG = 1 << 3,
        OPT_U = 1 << 4,
        OPT_U_LONG = 1 << 5,
        OPT_DATASET_LONG = 1 << 6,
        OPT_FIND_PARAM_LONG = 1 << 7,
        OPT_FIND_PARAM_UPPER = 1 << 8,
        OPT_FIND_PARAM_LOWER = 1 << 9,
        OPT_VERBOSE = 1 << 10
    };
    int c;
    int opts = 0;
    int exclusive_opts = OPT_D | OPT_T | OPT_U | OPT_D_LONG | OPT_T_LONG | OPT_U_LONG;
    real_t epsilon = -1;
    int n = 0;
    enum algorithm alg = 0;
    char datasetName[40];
    enum algorithm findParamAlg = 0;
    struct limit paramRange = {2,20};
    int verbose = 0;

    while(1) {
        int option_index = 0;
        static struct option long_options[] = {
            {"uniform", required_argument, 0, 1},
            {"dp", required_argument, 0, 2},
            {"tdtr", required_argument, 0, 3},
            {"dataset", required_argument,0,4},
            {"find",required_argument,0,5},
            {0,0,0,0}
        };
        const char * optstring = "d:t:u:l:L:v";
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
                alg = UNIFORM;
                if(optarg)
                    n = atoi(optarg);
                break;
            case DP:
                opts |= OPT_D_LONG;
                alg = DP;
                if(optarg)
                    epsilon = atof(optarg);
                break;
            case TDTR:
                opts |= OPT_T_LONG;
                alg = TDTR;
                if(optarg)
                    epsilon = atof(optarg);
                break;
            //Dataset long-argument
            case 4:
                opts |= OPT_DATASET_LONG;
                if(optarg)
                    strncpy(datasetName,optarg,39);
                break;
            //Parameter find long-argument
            case 5:
                opts |= OPT_FIND_PARAM_LONG;
                if(strcmp(optarg,"dp") == 0)
                    findParamAlg = DP;
                else if (strcmp(optarg,"tdtr") == 0)
                    findParamAlg = TDTR;
                else if (strcmp(optarg,"uniform") == 0)
                    findParamAlg = UNIFORM;
                else {
                    fprintf(stderr,"%s: Unknown algorithm for parameter finding \"%s\"",argv[0],optarg);
                    exit(EXIT_FAILURE);
                }
                break;
            case 'd':
                opts |= OPT_D;
                alg = DP;
                if(optarg)
                    epsilon = atof(optarg);
                break;
            case 't':
                opts |= OPT_T;
                alg = TDTR;
                if(optarg)
                    epsilon = atof(optarg);
                break;
            case 'u':
                opts |= OPT_U;
                alg = UNIFORM;
                if(optarg)
                    n = atoi(optarg);
                break;
            case 'l':
                opts |= OPT_FIND_PARAM_LOWER;
                if(optarg)
                    paramRange.min = atoi(optarg);
                else {
                    fprintf(stderr,"%s: Option \"-l\" requires exactly one argument",argv[0]);
                    exit(EXIT_FAILURE);
                }
                break;
            case 'L':
                opts |= OPT_FIND_PARAM_UPPER;
                if(optarg)
                    paramRange.max = atoi(optarg);
                else {
                    fprintf(stderr,"%s: Option \"-L\" requires exactly one argument",argv[0]);
                    exit(EXIT_FAILURE);
                }
                break;
            case 'v':
                opts |= OPT_VERBOSE;
                verbose = 1;
                break;
            case '?':
                break;
            default:
                printf("?? getopt returned character code 0%o ??\n",c);
        }
    }
    //If dataset unspecified, default to geolife
    if(!(opts & OPT_DATASET_LONG)) {
        strncpy(datasetName,"geolife",39);
    }
    //Need to specify exacly one algorithm with argument, unless the findparam argument is set
    if(__builtin_popcount(opts & exclusive_opts) != 1 && !(opts & OPT_FIND_PARAM_LONG)) {
        fprintf(stderr, "%s: You must specifiy exactly one of -d, -t, -u, --dp, --tdtr, or --uniform\n",argv[0]);
        exit(EXIT_FAILURE);
    }
    if(optind < argc) {
        printf("non-option argv-elements: ");
        while (optind < argc) {
            printf("%s ", argv[optind++]);
        }
        printf("\n");
    }
    if(n==1 || epsilon == 0.0) {
        printf("%lf\n",(real_t)0.0);
        exit(EXIT_SUCCESS);
    }
    // printf("dataset=%s\n",datasetName);
    // printf("n=%d, eps=%lf, alg=%d\n",n,epsilon,alg);
    traj_t *trajectories;
    traj_t *queries;

    size_t trajCount = 2;
    size_t queryCount = 2;

    char* datasetBaseDir = "/datadrive/Datasets/test-exports/";
    //Size is length of basedir + maxlength of datasetName + 4 chars (.csv) + 1 nullterminator
    char* trajFile = malloc((strlen(datasetBaseDir)+40+4+1)*sizeof(char));
    if(trajFile == NULL) {
        perror("Failed to allocate memory for trajFile path");
        exit(EXIT_FAILURE);
    }
    char* queryFile = "/datadrive/Datasets/test-exports/geolife-queries100.csv";
    sprintf(trajFile,"%s%s%s",datasetBaseDir,datasetName,".csv");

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
    if(verbose)
        printf("Loaded trajectories\n");
    free(trajFile);
    queries = readCsv(&queryFile, queries, &queryCount);
    if(verbose)
        printf("Loaded query trajectories\n");

    // printTraj(&trajectories[0]);
    traj_t *globalbuffer = malloc(sizeof(traj_t)*trajCount);
    if(globalbuffer==NULL) {
        perror("Failed to allocate buffer for compression");
        exit(EXIT_FAILURE);
    }
    
    //Skips the ordinary compression + calculation if the program is supposed to find parameters instead
    if(opts & OPT_FIND_PARAM_LONG) {
        int numberOfFactors = (paramRange.max - paramRange.min)/2 + 1;
        int *factors = malloc(numberOfFactors * sizeof(int));
        real_t *params = malloc(numberOfFactors * sizeof(real_t));
        if(factors == NULL || params == NULL) {
            perror("Failed to allocate memory for parameter storage");
            exit(EXIT_FAILURE);
        }
        for(int i=0; i<numberOfFactors; i++) {
            factors[i] = paramRange.min + 2*i;
            struct range searchBounds = {0.0,20.0};
            params[i] = findParameter(trajectories,trajCount,findParamAlg,searchBounds,factors[i]);
            if(verbose)
                printf("Found param for factor %d\n",factors[i]);
        }
        printf("Factor, Param\n");
        for(int i=0; i<numberOfFactors; i++) {
            if(findParamAlg==UNIFORM) printf("%d, %d\n",factors[i],(int)params[i]);
            else printf("%d, %.17e\n",factors[i],params[i]);
        }
        goto SKIP_NORMAL_COMPRESSION;
    }

    size_t beforeSize = 0;
    size_t afterSize = 0;
    #ifdef _OPENMP
    #pragma omp parallel
    #endif
    {   
        size_t localBeforeSize = 0;
        size_t localAfterSize = 0;
        switch(alg) {
            case UNIFORM:
                #ifdef _OPENMP
                #pragma omp for
                #endif
                for(size_t i=0; i<trajCount; i++) {
                    // Compression testing
            
                    traj_t init = {0,NULL,0};
                    traj_t *comp = &init;
                    
                    comp = compressUniform(&trajectories[i],n,comp);
                    localBeforeSize += trajectories[i].length;
                    localAfterSize += comp->length;
                    globalbuffer[i] = *comp;

                }
            break;
            case DP:
            #ifdef _OPENMP
            #pragma omp for reduction(+:beforeSize, afterSize)
            #endif
            for(size_t i=0; i<trajCount; i++) {
                // Compression testing
        
                traj_t init = {0,NULL,0};
                traj_t *comp = &init;

                comp = compressDP(&trajectories[i],epsilon,comp);
                localBeforeSize += trajectories[i].length;
                localAfterSize += comp->length;
                globalbuffer[i] = *comp;

            }
            break;
            case TDTR:
            #ifdef _OPENMP
            #pragma omp for reduction(+:beforeSize, afterSize)
            #endif
            for(size_t i=0; i<trajCount; i++) {
                // Compression testing
        
                traj_t init = {0,NULL,0};
                traj_t *comp = &init;
                
                comp = compressTDTR(&trajectories[i],epsilon,comp);
                localBeforeSize += trajectories[i].length;
                localAfterSize += comp->length;
                globalbuffer[i] = *comp;

            }
            break;
            default: fprintf(stderr, "Unknown algorithm specified");
        }
        #ifdef _OPENMP
        #pragma omp critical
        #endif
        {
            beforeSize += localBeforeSize;
            afterSize += localAfterSize;
        }

    }
    printf("%lf\n",beforeSize/(real_t)afterSize);
    SKIP_NORMAL_COMPRESSION:
    // printf("bef=%ld, aft=%ld, Total compression ratio=%lf\n", beforeSize, afterSize,beforeSize/(real_t)afterSize);
    goto END_PROGRAM;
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

    END_PROGRAM:
    traj_t* toFree[] = {trajectories, queries,globalbuffer};
    int lengths[] = {trajCount, queryCount,trajCount};
    freeMemory(toFree,lengths,3);
    return 0;
}