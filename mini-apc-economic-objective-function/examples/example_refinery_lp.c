/**
 * example_refinery_lp.c — Refinery Crude Selection LP
 *
 * Demonstrates economic objective function for refinery crude oil selection:
 * Given 3 candidate crudes with different yields and costs, and a set of
 * product prices, find the optimal crude slate that maximizes gross margin.
 *
 * This is the classic refinery LP problem — the most widely deployed
 * economic optimization in the process industries (~700 refineries worldwide).
 *
 * L6 Canonical Problem: Refinery Planning LP
 * L7 Industrial: Real refinery economics with market prices
 */
#include "../include/economic_objective.h"
#include "../include/production_economics.h"
#include <stdio.h>
#include <string.h>
#include <math.h>

int main(void) {
    printf("=== Refinery Crude Selection Economic Optimization ===\n\n");

    /* Three candidate crudes */
    CrudeAssay crudes[3];
    memset(crudes, 0, sizeof(crudes));

    /* Arab Light — medium sour */
    strcpy(crudes[0].crude_name, "Arab Light");
    crudes[0].api_gravity = 33.0;
    crudes[0].sulfur_wt_pct = 1.8;
    crudes[0].purchase_price = 72.0;
    crudes[0].freight_cost = 3.0;
    crudes[0].lpg_yield = 4.0;
    crudes[0].light_naphtha_yield = 9.0;
    crudes[0].heavy_naphtha_yield = 10.0;
    crudes[0].kerosene_yield = 12.0;
    crudes[0].diesel_yield = 25.0;
    crudes[0].vgo_yield = 22.0;
    crudes[0].residue_yield = 18.0;

    /* Bonny Light — light sweet */
    strcpy(crudes[1].crude_name, "Bonny Light");
    crudes[1].api_gravity = 35.0;
    crudes[1].sulfur_wt_pct = 0.15;
    crudes[1].purchase_price = 78.0;
    crudes[1].freight_cost = 4.0;
    crudes[1].lpg_yield = 6.0;
    crudes[1].light_naphtha_yield = 12.0;
    crudes[1].heavy_naphtha_yield = 12.0;
    crudes[1].kerosene_yield = 15.0;
    crudes[1].diesel_yield = 28.0;
    crudes[1].vgo_yield = 17.0;
    crudes[1].residue_yield = 10.0;

    /* Maya — heavy sour (cheap but low yield of valuable products) */
    strcpy(crudes[2].crude_name, "Maya");
    crudes[2].api_gravity = 22.0;
    crudes[2].sulfur_wt_pct = 3.5;
    crudes[2].purchase_price = 58.0;
    crudes[2].freight_cost = 3.5;
    crudes[2].lpg_yield = 2.0;
    crudes[2].light_naphtha_yield = 5.0;
    crudes[2].heavy_naphtha_yield = 6.0;
    crudes[2].kerosene_yield = 8.0;
    crudes[2].diesel_yield = 18.0;
    crudes[2].vgo_yield = 25.0;
    crudes[2].residue_yield = 36.0;

    /* Current market prices (representative) */
    RefineryPrices prices;
    memset(&prices, 0, sizeof(prices));
    prices.lpg_price = 55.0;
    prices.naphtha_price = 75.0;
    prices.gasoline_95_price = 95.0;
    prices.gasoline_91_price = 88.0;
    prices.jet_a1_price = 90.0;
    prices.diesel_10ppm_price = 88.0;
    prices.diesel_500ppm_price = 78.0;
    prices.fuel_oil_1pct_price = 60.0;
    prices.fuel_oil_35pct_price = 42.0;
    prices.sulfur_price = 80.0;
    prices.hydrogen_price = 1500.0;

    /* Refinery configuration — 200,000 bbl/day medium complexity */
    RefineryConfig config;
    memset(&config, 0, sizeof(config));
    config.crude_capacity = 200000.0;
    config.reformer_capacity = 40000.0;
    config.fcc_capacity = 60000.0;
    config.hydrocracker_capacity = 30000.0;
    config.hydrotreater_capacity = 50000.0;
    config.alkylation_capacity = 15000.0;

    /* Compute individual crude margins */
    printf("%-15s %10s %10s %10s\n", "Crude", "Price$/bbl", "GRM$/bbl", "NCM$/bbl");
    printf("--------------------------------------------------\n");

    int i;
    for (i = 0; i < 3; i++) {
        double grm = refinery_gross_margin(&crudes[i], &prices, 100000.0);
        double ncm = refinery_net_cash_margin(&crudes[i], &prices, 100000.0, 3.5);
        printf("%-15s %10.2f %10.2f %10.2f\n",
               crudes[i].crude_name,
               crudes[i].purchase_price + crudes[i].freight_cost,
               grm, ncm);
    }

    /* Optimize crude slate */
    double optimal_rates[3] = {0};
    double total_grm = refinery_crude_optimization(crudes, 3, &prices, &config, optimal_rates);

    printf("\n=== Optimal Crude Slate ===\n");
    printf("%-15s %15s\n", "Crude", "Rate (bbl/day)");
    printf("------------------------------\n");
    for (i = 0; i < 3; i++) {
        if (optimal_rates[i] > 0.1) {
            printf("%-15s %15.0f\n", crudes[i].crude_name, optimal_rates[i]);
        }
    }
    printf("\nTotal Gross Refinery Margin: $%.2f/day\n", total_grm);
    printf("Annualized (350 days):      $%.2fM/year\n", total_grm * 350 / 1e6);

    /* Nelson Complexity Index */
    double nci = nelson_complexity_index(&config);
    printf("Nelson Complexity Index:    %.2f\n", nci);

    /* Build economic objective from the optimal slate */
    EconomicObjective econ_obj;
    memset(&econ_obj, 0, sizeof(econ_obj));
    econ_obj.type = ECOBJ_PROFIT_MAXIMIZE;
    econ_obj.form = ECOBJ_FORM_LINEAR;

    /* Set up profit coefficients from optimized rates */
    for (i = 0; i < 3 && i < 16; i++) {
        double delivered_cost = crudes[i].purchase_price + crudes[i].freight_cost;
        econ_obj.price_coeffs[i] = refinery_gross_margin(&crudes[i], &prices, 100000.0)
                                    + delivered_cost;
        econ_obj.cost_coeffs[i] = delivered_cost;
    }
    econ_obj.n_price_coeffs = 3;
    econ_obj.n_cost_coeffs = 3;

    printf("\n=== Economic Objective Summary ===\n");
    economic_objective_print(&econ_obj);

    return 0;
}