#include "topKBenchmark/lbkeogh.h"
#include "topKBenchmark/trajtypes.h"
#include <stdlib.h>
#include <stdio.h>

#define max(a,b) ((a) > (b) ? (a) : (b))
#define min(a,b) ((a) < (b) ? (a) : (b))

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
//TODO Implement calculation of Upper bound
point_t *keoghUpper(traj_t *query, point_t *buffer, real_t r) {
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
point_t *keoghLower(traj_t *query, point_t *buffer, real_t r) {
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