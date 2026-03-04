// #define _POSIX_C_SOURCE 199309L
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <sys/stat.h>
//For fun including openmp
#ifdef _OPENMP
#include <omp.h>
#endif

typedef double real_t;
#define __REAL_MAX__ __DBL_MAX__

#define FIELDS 5
#define MAX_LINE 512
#define max(a,b) ((a) > (b) ? (a) : (b))
#define min(a,b) ((a) < (b) ? (a) : (b))
#define DTW(i,j) DTW[(i)*(m+1)+(j)]

typedef struct point_t{
    int traj;
    real_t lat;
    real_t lon;
    struct timespec ts;
    char mode[10];
} point_t;
typedef struct traj_t{
    int traj;
    point_t *points;
    int length;
} traj_t;
typedef struct trajRank_t{
    traj_t* traj;
    real_t dist;
    int rank;
} trajRank_t;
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
static int parse_iso(const char *iso, struct tm *tm) {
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
int saveTrajToCsv(traj_t *traj, char *filename) {
    FILE *output = fopen(filename,"w");
    if(output==NULL) {
        return 1;
    }

    //Write header
    fputs("traj,lat,lon,timestamp,mode\n", output);

    for(int i=0; i<traj->length; i++) {
        fprintf(
            output,
            "%d,%lf,%lf,%ld,%s\n",
            traj->traj,
            traj->points[i].lat,
            traj->points[i].lon,
            traj->points[i].ts.tv_sec,
            traj->points[i].mode);
    }

    fclose(output);
    return 0;
}
void saveResults(trajRank_t **results, int resultCount, char *directory){
    mkdir(directory,0755);
    trajRank_t *res = *results;
    char filename[sizeof(directory)+100];

    sprintf(filename,"%s/ranks.csv",directory);

    FILE *rankFile = fopen(filename,"w");
    if(rankFile==NULL) {
        perror("Failed to open rankfile");
        exit(EXIT_FAILURE);
    }
    for(int i=0; i<resultCount; i++) {
        fprintf(rankFile,"traj=%d, rank=%d, dist=%lf\n",res[i].traj->traj, res[i].rank, res[i].dist);
    }
    fclose(rankFile);


    for(int i=0; i<resultCount; i++) {
        char trajName[sizeof(directory)+31];
        sprintf(trajName,"%s/%d.csv",directory,res[i].traj->traj);
        saveTrajToCsv(res[i].traj,trajName);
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
            else {
                free(p->points);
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

//Perpendicular Euclidean Distance
// p is point to be discarded, a1 and a2 are the endpoints of the anchor-segment
real_t ped(point_t p, point_t a1, point_t a2) {
    //See Zhang2018 for clear alg reference
    real_t res;
    real_t top = (a2.lon-a1.lon)*p.lat - (a2.lat-a1.lat)*p.lon + a2.lat*a1.lon - a2.lon*a1.lat;
    top = fabs(top);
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
    //Initial capacity for point list, dynamically increased in loop
    int cap = 10;
    res->points = realloc(res->points,sizeof(point_t)*cap);
    if(res->points == NULL) {
        perror("Failed to allocate memory for trajectory compression");
        exit(EXIT_FAILURE);
    }

    //Includes every nth point in new trajectory
    int j=0;
    for(int i=0; i+n-1<t->length; i+=n) {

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
        res.points = malloc(sizeof(point_t)*(left.length+right.length));
        if(res.points == NULL) {
            perror("Failed to allocate memory for DP recursive case");
            exit(EXIT_FAILURE);
        }
        res.length = left.length+right.length;
        //Merge return values and return
        memcpy(res.points,left.points,left.length*sizeof(point_t));
        memcpy(res.points+left.length,right.points,right.length*sizeof(point_t));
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

static void interpolate(traj_t *t, int newLength, traj_t *newTraj) {
    //IDEA FOR HOW THIS COULD WORK:
    //Dividie existing points along new list of points (give them indices so they spread evenly)
    //Any empty indices after that is where we need to interpolate points
    //From there standard interpolation (though needs to be able to handle more than just single point gaps)
    int gaps = t->length - 1; //fence post problem
    int pointDiff = newLength - t->length;
    point_t *newPoints = malloc(newLength*sizeof(point_t));
    if(newPoints == NULL) {
        perror("Failed to allocate memory for interpolation");
        exit(EXIT_FAILURE);
    }

    real_t pointsPerGap = (real_t)pointDiff / gaps;

    //Integer division for the number of points that always need to be interpolated
    int minPointsPerGap = pointDiff / gaps;
    real_t frac = pointsPerGap - minPointsPerGap;
    
    //Variables used in inteprolation loop
    // int counter = 0;
    int realPointIdx = 0;
    real_t fracSum = 0;
    //Add starting point from original trajectory
    point_t left;
    point_t right;

    // printf("pointsPerGap=%lf, minPointsPerGap=%d, frac=%lf\n",pointsPerGap,minPointsPerGap,frac);
    for(int i=0; i<gaps; i++) {

        //fracSum should never exceed a value of 1.99, so cast to int for whole part is safe
        fracSum += frac;
        int gapPoints = minPointsPerGap + (int)fracSum;

        //Subtract whole part from fracSum to restart counting
        fracSum -= (int)fracSum;
        //As gaps = t->length - 1, that means i <= t->length -2, so indexing of i+1 is always within address range
        left = t->points[i];
        right = t->points[i+1];

        //Add left point
        newPoints[realPointIdx] = left;
        // counter++;

        //Add the interpolated points
        real_t latDiff = (right.lat - left.lat) / (gapPoints+1);
        real_t lonDiff = (right.lon - left.lon) / (gapPoints+1);
        for(int j=0; j<gapPoints; j++) {
            //Interpolates lat and lon evenly between left and right original points
            point_t p = {0,left.lat+(j+1)*latDiff,left.lon+(j+1)*lonDiff,{},""};
            newPoints[realPointIdx+j+1] = p;
            // counter++;
        }
        newPoints[realPointIdx+gapPoints+1] = right;

        realPointIdx += gapPoints+1;
    }
    //Counter increment for last point
    // counter++;
    newTraj->points = newPoints;
    newTraj->length = newLength;
    newTraj->traj = t->traj;

    // saveTrajToCsv(newTraj,"inter.csv");
    // saveTrajToCsv(t,"original.csv");
    // exit(EXIT_SUCCESS);
    
    return;
}

static int findIndexOfMax(real_t *arr, int length) {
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

static real_t findMax(real_t *arr, int length) {
    real_t best = 0;
    for(int i=0; i<length; i++) {
        best = arr[i] > best ? arr[i] : best;
    }
    return best;
}

//TODO Implement calculation of Upper bound
static point_t *keoghUpper(traj_t *query, point_t *buffer, real_t r) {
    int length = query->length;
    real_t latMax = -91;
    real_t lonMax = -181;
    //Loop through query
    for(int i=0; i<length; i++) {
        point_t p = {0,0,0,{},""};

        //Find max lat and lon within i-r:i+r
        for(int j=max(i-r,0); j<min(i+r,length); j++) {
            latMax = max(latMax,query->points[j].lat);
            lonMax = max(lonMax,query->points[j].lon);
        }
        p.lat = latMax;
        p.lon = lonMax;
        buffer[i] = p;
        //Reset temp maxiumums
        latMax = -91;
        lonMax = -181;
    }
    return buffer;
}

//TODO Implement calculation of Lower bound
static point_t *keoghLower(traj_t *query, point_t *buffer, real_t r) {
    int length = query->length;
    real_t latMin = -91;
    real_t lonMin = -181;
    //Loop through query
    for(int i=0; i<length; i++) {
        point_t p = {0,0,0,{},""};

        //Find max lat and lon within i-r:i+r
        for(int j=max(i-r,0); j<min(i+r,length); j++) {
            latMin = min(latMin,query->points[j].lat);
            lonMin = min(lonMin,query->points[j].lon);
        }
        p.lat = latMin;
        p.lon = lonMin;
        buffer[i] = p;
        //Reset temp maxiumums
        latMin = -91;
        lonMin = -181;
    }
    return buffer;
}
//TODO Currently if query longer, candidate is interpolated, but if candidate
//is longer then we end up truncating (we only iterate on query-length below)
//might be an idea to do something special/smarter than truncation, but it may 
//have ill effects on runtime idk

real_t LB_Keogh(traj_t *query, traj_t *candidate, point_t *U, point_t *L) {
    traj_t interpolated = {0,NULL,0};
    int length = query->length;
    real_t runningSum = 0;
    int qInterpolated = 0;

    if(query->length > candidate->length) {
        interpolate(candidate,query->length, &interpolated);
        candidate = &interpolated;
    }
    if(query->length < candidate->length) {
        interpolate(query,candidate->length,&interpolated);
        query = &interpolated;
        length = query->length;
        qInterpolated = 1;
        U = malloc(length*sizeof(point_t));
        L = malloc(length*sizeof(point_t));
        if(U == NULL || L == NULL) {
            perror("Failed to reallocate memory to keogh bounds");
            exit(EXIT_FAILURE);
        }
        U = keoghUpper(query,U,50);
        L = keoghLower(query,L,50);
    }

    //Standard Keogh
    real_t diff;
    for(int i=0; i<length; i++) {
        //Adding distance directly from d() to runningSum as d() returns square Euclidean distance

        if(candidate->points[i].lat > U[i].lat) {
            diff = candidate->points[i].lat - U[i].lat;
            runningSum += diff*diff;
        }

        if(candidate->points[i].lon > U[i].lon) {
            diff = candidate->points[i].lon - U[i].lon;
            runningSum += diff*diff;
        }

        if(candidate->points[i].lat < L[i].lat) {
            diff = candidate->points[i].lat - L[i].lat;
            runningSum += diff*diff;
        }

        if(candidate->points[i].lon < L[i].lon) {
            diff = candidate->points[i].lon - L[i].lon;
            runningSum += diff*diff;
        }
        // //If candidate point greater than Upper
        // if(pointLargerThan(&candidate->points[i], &U[i])) {
        //     runningSum += d(&candidate->points[i],&U[i]);
        //     continue;
        // }

        // //If candidate point less than Lower
        // if(pointSmallerThan(&candidate->points[i], &L[i])) {
        //     runningSum += d(&candidate->points[i],&L[i]);
        //     continue;
        // }
    }

    free(interpolated.points);
    if(qInterpolated) {
        free(U);
        free(L);
    }
    //TODO Does this need sqrt? Or is square sufficient?
    return runningSum;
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