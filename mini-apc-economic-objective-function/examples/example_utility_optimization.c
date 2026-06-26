/**
 * example_utility_optimization.c — Utility System Economic Optimization
 *
 * Demonstrates the economic optimization of an industrial utility system
 * with multiple boilers, steam turbine power generation, and grid power trading.
 *
 * L6 Canonical Problem: Utility system economic dispatch
 * L7 Industrial: Real steam/power system optimization
 */
#include "../include/economic_objective.h"
#include "../include/production_economics.h"
#include <stdio.h>
#include <string.h>
#include <math.h>

int main(void) {
    printf("=== Industrial Utility System Economic Optimization ===\n\n");

    /* Utility system configuration */
    UtilityOptimization util;
    memset(&util, 0, sizeof(util));

    /* Steam demands at different pressure levels */
    util.steam_hp_demand = 80.0;    /* High-pressure steam: 80 ton/h */
    util.steam_mp_demand = 45.0;    /* Medium-pressure steam: 45 ton/h */
    util.steam_lp_demand = 30.0;    /* Low-pressure steam: 30 ton/h */

    /* Power system */
    util.power_demand = 25.0;       /* Electric power demand: 25 MW */

    /* Boiler specifications */
    util.boiler_capacity = 120.0;   /* Max steam generation: 120 ton/h */
    util.boiler_efficiency = 0.88;  /* 88% thermal efficiency */

    /* Fuel and power prices */
    util.fuel_price = 4.5;          /* Natural gas: $4.50/MMBTU */
    util.power_import_price = 75.0; /* Grid import: $75/MWh */
    util.power_export_price = 55.0; /* Export credit: $55/MWh */

    /* Steam turbine */
    util.turbine_capacity = 15.0;   /* 15 MW extraction turbine */
    util.turbine_efficiency = 0.35; /* 35% isentropic efficiency */

    /* Run optimization */
    int ret = utility_system_optimize(&util);
    if (ret != 0) {
        printf("Utility system optimization FAILED!\n");
        return 1;
    }

    printf("Steam System:\n");
    printf("  HP steam demand:    %.1f ton/h\n", util.steam_hp_demand);
    printf("  MP steam demand:    %.1f ton/h\n", util.steam_mp_demand);
    printf("  LP steam demand:    %.1f ton/h\n", util.steam_lp_demand);
    printf("  Optimal boiler load: %.1f ton/h\n", util.optimal_boiler_load);
    printf("  Boiler efficiency:  %.1f%%\n", util.boiler_efficiency * 100);

    printf("\nPower System:\n");
    printf("  Power demand:       %.1f MW\n", util.power_demand);
    printf("  Turbine generation: %.1f MW\n",
           util.steam_mp_demand * util.turbine_efficiency * 0.1);
    printf("  Grid import:        %.1f MW\n", util.optimal_power_import);
    printf("  Import price:       $%.1f/MWh\n", util.power_import_price);

    printf("\nEconomics:\n");
    printf("  Minimum utility cost: $%.2f/h\n", util.minimum_utility_cost);
    printf("  Daily cost (24h):     $%.2f/day\n", util.minimum_utility_cost * 24);
    printf("  Annual cost (350d):   $%.2fM/year\n",
           util.minimum_utility_cost * 24 * 350 / 1e6);

    /* Multi-boiler optimization */
    printf("\n=== Multi-Boiler Loading Optimization ===\n\n");

    double boiler_effs[] = {0.88, 0.85, 0.82, 0.78};
    double boiler_caps[] = {50.0, 40.0, 35.0, 25.0};
    double fuel_prices[] = {4.5, 5.0, 6.0, 3.5};
    double loads[4] = {0};

    double total_demand = 100.0;
    double total_cost = boiler_loading_optimization(
        boiler_effs, boiler_caps, fuel_prices, 4, total_demand, loads);

    printf("Boiler  Efficiency  Capacity  Fuel$/MBTU  Load(ton/h)  Cost$/h\n");
    printf("-------------------------------------------------------------\n");
    int i;
    for (i = 0; i < 4; i++) {
        double boiler_cost = loads[i] * fuel_prices[i] / boiler_effs[i];
        printf("  %d       %.0f%%      %5.0f     %6.2f      %7.1f     %7.2f\n",
               i+1, boiler_effs[i]*100, boiler_caps[i],
               fuel_prices[i], loads[i], boiler_cost);
    }
    printf("-------------------------------------------------------------\n");
    printf("Total demand: %.1f ton/h, Total cost: $%.2f/h\n",
           total_demand, total_cost);

    /* Steam value by pressure level */
    double efficiencies[] = {0.85, 0.80};
    double steam_values[3] = {0};
    double hp_cost = util.fuel_price / util.boiler_efficiency * 0.08;
    steam_value_by_pressure(hp_cost, efficiencies, steam_values);

    printf("\n=== Steam Value by Pressure Level ===\n");
    printf("HP steam (40 bar):   $%.2f/ton\n", steam_values[0]);
    printf("MP steam (15 bar):   $%.2f/ton\n", steam_values[1]);
    printf("LP steam (4 bar):    $%.2f/ton\n", steam_values[2]);

    /* Economic benefit of optimization */
    double unoptimized_cost = total_demand * fuel_prices[0] / boiler_effs[0];
    double savings = unoptimized_cost - total_cost;
    printf("\n=== Optimization Benefit ===\n");
    printf("Unoptimized (single boiler): $%.2f/h\n", unoptimized_cost);
    printf("Optimized (4 boilers):       $%.2f/h\n", total_cost);
    printf("Savings:                     $%.2f/h (%.1f%%)\n",
           savings, savings/unoptimized_cost*100);
    printf("Annual savings:              $%.2f/year\n",
           savings * 24 * 350);

    return 0;
}