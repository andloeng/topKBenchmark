#define _GNU_SOURCE
#include <stdio.h>
#include "topKBenchmark/trajio.h"
#include <time.h>
#include <stdlib.h>
#include <string.h>
#include "topKBenchmark/trajtypes.h"
#include <sys/stat.h>

#define FIELDS 5
#define MAX_LINE 512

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
        perror("Could not read CSV");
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