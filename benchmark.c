// #define _POSIX_C_SOURCE 199309L
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
//For fun including openmp
#include <omp.h>

typedef double real_t;
#define __REAL_MAX__ __DBL_MAX__

#define FIELDS 5
#define MAX_LINE 512
#define max(a,b) ((a) > (b) ? (a) : (b))
#define min(a,b) ((a) < (b) ? (a) : (b))
#define DTW(i,j) DTW[(i)*(m+1)+(j)]

typedef struct {
    int traj;
    real_t lat;
    real_t lon;
    struct timespec ts;
    char mode[10];
} point_t;
typedef struct {
    int traj;
    point_t *points;
    int length;
} traj_t;
// real_t* DTW = NULL;



void freeMemory( traj_t** trajLists, int lengths[], int num ) {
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

//Distance function between points
static inline real_t d(const point_t* p1, const point_t* p2) {
    //Return squared Euclidean distance
    real_t dx = p2->lat - p1->lat;
    real_t dy = p2->lon - p1->lon;
    return (dx*dx + dy*dy);
}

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

//Removes trailing newline if it exists
static void chomp(char *s) {
    size_t len = strlen(s);
    if(len && s[len-1] == '\n') {
        s[len-1]='\0';
    }
}

int parse_iso(const char *iso, struct tm *tm) {
    memset(tm, 0, sizeof(*tm));
    return strptime(iso, "%Y-%m-%d %H:%M:%S", tm) != NULL;
}

static int splitCsv(char *line, char *fields[FIELDS]) {
    int i=0;
    char *p = line;

    fields[i++] = p;

    while(*p && i < FIELDS) {
        if(*p==',') {
            *p = '\0';
            fields[i++] = p+1;
        }
        p++;
    }

    // Pad missing field as empty string for GeoLife mode
    while (i<FIELDS) {
        fields[i++] = "";
    }
    return i;
}
void printPoint(point_t *point) {
    printf("Point: traj=%d, lat=%lf, lon=%lf, ts=%jd, mode=%s\n",point->traj,point->lat,point->lon,point->ts.tv_sec, point->mode);
}
void printTraj(traj_t *traj) {
    printf("--Trajectory--\n");
    printf("traj=%d, length=%d\n",traj->traj,traj->length);
    printf("-First 10 Points-\n");
    for(int i=0; i<10; i++) {
        printPoint(&traj->points[i]);
    }
}
traj_t *readCsv( char** filename, traj_t* output, size_t* numElements ) {
    //Pointers for memory control
    traj_t *p =  output;
    traj_t *end = output + *numElements;
    
    FILE* input = fopen(*filename,"r");
    if(input==NULL) {
        exit(EXIT_FAILURE);
    }
    

    char line[MAX_LINE];
    char *fields[FIELDS];
    int i = -1;

    struct tm temp_time;
    int pointsCapacity = 20;

    //First traj special case
    traj_t firstTraj = {-1,NULL,0};
    *p = firstTraj;
    
    while(fgets(line, sizeof(line), input)) {
        //Skip headerline
        if(i==-1) {
            i++;
            continue;
        }

        point_t newPoint;
        chomp(line);

        //Skip empty lines
        if(line[0]=='\0') {
            continue;
        }

        splitCsv(line,fields);

        //Skip lines with malformed timestamps
        if(parse_iso(fields[3],&temp_time)!=1) {
            continue;
        }
        newPoint.traj = atoi(fields[0]);
        newPoint.lat = atof(fields[1]);
        newPoint.lon = atof(fields[2]);
        newPoint.ts.tv_sec = timegm(&temp_time);
        snprintf(newPoint.mode,sizeof(newPoint.mode),"%s",fields[4]);

        //Checks if the currently found traj_id matches the one in working memory
        if(p->traj != newPoint.traj) {
            p->points = realloc(p->points,(p->length) * sizeof(point_t));
            if(p->points == NULL) {
                perror("Failed to reallocate memory for points array");
                exit(EXIT_FAILURE);
            }

            //Create a new traj struct, if new traj_id is encountered
            pointsCapacity = 20;
            point_t *points = malloc(pointsCapacity*sizeof(point_t));
            if(points == NULL) {
                perror("Failed to allocate memory for points array");
                exit(EXIT_FAILURE);
            }
            traj_t newTraj = {newPoint.traj,points,0};

            //Increment working pointer if not first traj
            if(p->traj!=-1) {
                p++;
            }

            //Dynamically expand traj array if too little space
            if(p == end) {
                size_t offset = p - output;
                *numElements*=2; //double capacity
                output = realloc(output, *numElements*sizeof(traj_t));
                if(output==NULL) {
                    perror("Failed to reallocate memory for trajectory array");
                    exit(EXIT_FAILURE);
                }
                p = output + offset; //Restore working pointer location
                end = output +  *numElements; //set new end-point
            }

            //Assign newly created trajectory to address
            *p = newTraj;
        }

        //Dynamically expand points array if too little space
        if(p->length == pointsCapacity) {
            pointsCapacity*=2; //double point-capacity
            p->points = realloc(p->points, pointsCapacity*sizeof(point_t));
            if(p->points == NULL) {
                perror("Failed to reallocate memory");
                exit(EXIT_FAILURE);
            }
        }
        //Add point to trajectory pointarray
        p->points[p->length++] = newPoint;
        
    }
    //Storing how many trajectories there really are, and shrinking memory accordingly
    *numElements = p - output + 1;
    output = realloc(output,*numElements*sizeof(traj_t));
    if(output==NULL) {
        perror("Failed to reallocate memory for trajectories");
        exit(EXIT_FAILURE);
    }
    // printTraj(&output[0]);
    fclose(input);
    return output;
}


int main() {
    traj_t *trajectories;
    traj_t *queries;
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

    // printTraj(&trajectories[1180]);
    // #pragma omp parallel for
    for(size_t i=0; i<queryCount; i++) {
        for(size_t j=0; j<trajCount; j++) {
            // printf("traj=%d, dtw=%lf\n",trajectories[j].traj, DTWDist(&trajectories[j], &queries[0],50));
            DTWDist(&trajectories[j],&queries[i],50);
        }
        printf("Computed all similarities for query %ld\n", i);
    }
    // printf("%lf",DTWDist(&trajectories[1080], &queries[0], 2));

    //Free the memory
    traj_t* toFree[] = {trajectories, queries};
    int lengths[] = {trajCount, queryCount};
    freeMemory(toFree, lengths, 2);

    return 0;
}