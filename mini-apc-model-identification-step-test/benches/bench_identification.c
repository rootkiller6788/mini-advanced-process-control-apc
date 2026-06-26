#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include "../include/model_identification.h"

int main(void) {
    size_t n_runs=5000,n_samples=200;
    clock_t start,end;
    MIDataBuffer *buf=mi_buffer_alloc(n_samples,0.1);
    MIFOPDT tm={2,3,1};
    mi_buffer_fill_fopdt_sim(buf,&tm,1,0.02);
    MIModelResult r;
    /* Benchmark area method */
    start=clock();
    size_t i;
    for(i=0;i<n_runs;i++) mi_identify_fopdt_area(buf,&r);
    end=clock();
    double t_area=(double)(end-start)/CLOCKS_PER_SEC;
    printf("Area method:  %zu runs in %.3f s (%.1f us/run)\n",
           n_runs,t_area,t_area*1e6/(double)n_runs);
    /* Benchmark two-point method */
    start=clock();
    for(i=0;i<n_runs;i++) mi_identify_fopdt_twopoint(buf,&r);
    end=clock();
    double t_tp=(double)(end-start)/CLOCKS_PER_SEC;
    printf("Two-point:    %zu runs in %.3f s (%.1f us/run)\n",
           n_runs,t_tp,t_tp*1e6/(double)n_runs);
    mi_buffer_free(buf);
    return 0;
}
