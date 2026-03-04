#ifndef TRAJTYPES_H
#define TRAJTYPES_H 1
#include <time.h>
typedef double real_t;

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

#endif