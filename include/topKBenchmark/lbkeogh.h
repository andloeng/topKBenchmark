#ifndef LB_KEOGH_H
#define LB_KEOGH_H 1
#include "topKBenchmark/trajtypes.h"

point_t *keoghUpper(traj_t *query, point_t *buffer, real_t r);

point_t *keoghLower(traj_t *query, point_t *buffer, real_t r);

real_t LB_Keogh(traj_t *query, traj_t *candidate, point_t *U, point_t *L);
#endif