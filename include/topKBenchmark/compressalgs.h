#ifndef COMPRESSALGS_H
#define COMPRESSALGS_H
#include "topKBenchmark/trajtypes.h"

traj_t *compressUniform(traj_t *t, int n, traj_t *res);

traj_t *compressDP(traj_t *t, real_t epsilon, traj_t *res);

traj_t *compressTDTR(traj_t *t, real_t epsilon, traj_t *res);

#endif