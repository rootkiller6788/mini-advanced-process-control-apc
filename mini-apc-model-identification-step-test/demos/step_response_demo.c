#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/model_identification.h"

int main(void) {
    printf("Step Response Demo: Comparing FOPDT Identification Methods\n");
    printf("%12s %10s %10s %10s %8s\n","Method","K","tau","theta","R2");
    printf("---------------------------------------------------------\n");
    MIFOPDT models[] = {
        {1.0,2.0,0.2},{2.0,5.0,1.0},{0.5,10.0,2.0},
        {3.0,1.0,0.5},{1.5,3.0,0.8}
    };
    int i,j;
    for(j=0;j<5;j++) {
        MIDataBuffer *b=mi_buffer_alloc(300,0.05);
        mi_buffer_fill_fopdt_sim(b,&models[j],1.0,0.03);
        MIModelResult ra,rt,rl;
        mi_identify_fopdt_area(b,&ra);
        mi_identify_fopdt_twopoint(b,&rt);
        mi_identify_fopdt_ls(b,&rl);
        printf("True:       %10.3f %10.3f %10.3f\n",
               models[j].K,models[j].tau,models[j].theta);
        printf("Area:       %10.3f %10.3f %10.3f %8.3f\n",
               ra.model.fopdt.K,ra.model.fopdt.tau,ra.model.fopdt.theta,ra.r_squared);
        printf("Two-Point:  %10.3f %10.3f %10.3f %8.3f\n",
               rt.model.fopdt.K,rt.model.fopdt.tau,rt.model.fopdt.theta,rt.r_squared);
        printf("LS:         %10.3f %10.3f %10.3f %8.3f\n\n",
               rl.model.fopdt.K,rl.model.fopdt.tau,rl.model.fopdt.theta,rl.r_squared);
        mi_buffer_free(b);
    }
    return 0;
}
