#ifndef TRAJIO_H
#define TRAJIO_H 1
#include "topKBenchmark/trajtypes.h"

void printPoint(point_t *point);
void printTraj(traj_t *traj);
int saveTrajToCsv(traj_t *traj, char *filename);
void saveResults(trajRank_t **results, int resultCount, char *directory);
traj_t *readCsv( char** filename, traj_t* output, size_t* numElements );

#endif