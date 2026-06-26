/**
 * example_apc_justification.c — APC Project Economic Justification
 *
 * Demonstrates the complete economic justification for an APC project:
 * 1. Estimate benefit from variance reduction
 * 2. Calculate NPV and IRR
 * 3. Perform break-even analysis
 * 4. Compute risk-adjusted metrics (VaR, CVaR)
 *
 * This is the standard business case template used by Honeywell,
 * AspenTech, ABB, and Yokogawa to justify APC projects to refinery
 * and petrochemical plant management.
 *
 * L6 Canonical: APC benefit estimation
 * L7 Industrial: Real project economics
 * L8 Advanced: Risk-adjusted investment analysis
 */
#include "../include/economic_objective.h"
#include "../include/production_economics.h"
#include <stdio.h>
#include <string.h>
#include <math.h>

int main(void) {
    printf("=== APC Project Economic Justification ===\n\n");

    /* ================================================
     * Part 1: Control Performance Improvement Value
     * ================================================ */

    printf("--- Part 1: Variance Reduction Benefit ---\n");

    /* Current situation: reactor temperature control has std dev of 5 degC.
     * The constraint limit is 500 degC, currently operating at 495 degC.
     * Every 1 degC closer to constraint is worth $50,000/year in throughput.
     * APC can reduce std dev from 5 to 2 degC. */

    double current_var = 25.0;     /* (5 degC)^2 */
    double target_var = 4.0;       /* (2 degC)^2 */
    double profit_per_sigma = 50000.0;  /* $/year per degC */
    double constraint_dist = 5.0;  /* 500 - 495 = 5 degC from constraint */

    double annual_benefit = control_performance_value(
        current_var, target_var, profit_per_sigma, constraint_dist);

    printf("Current std dev:    %.1f degC\n", sqrt(current_var));
    printf("Target std dev:     %.1f degC\n", sqrt(target_var));
    printf("Distance to constraint: %.1f degC\n", constraint_dist);
    printf("Marginal profit:    $%.0f/year per degC\n", profit_per_sigma);
    printf("Estimated benefit:  $%.0f/year\n\n", annual_benefit);

    /* ================================================
     * Part 2: NPV and IRR Calculation
     * ================================================ */

    printf("--- Part 2: NPV and IRR ---\n");

    double initial_investment = 1500000.0;  /* $1.5M for APC implementation */
    double discount_rate = 0.10;             /* 10% WACC */
    int project_life = 10;                   /* 10 year project life */
    double annual_cash_benefit = 450000.0;   /* After maintenance costs */

    double npv = apc_npv_calculation(initial_investment, annual_cash_benefit,
                                     discount_rate, project_life);

    /* Cash flows for IRR: year 0 = investment, years 1-10 = benefits */
    double cash_flows[11];
    cash_flows[0] = -initial_investment;
    int t;
    for (t = 1; t <= 10; t++) {
        cash_flows[t] = annual_cash_benefit;
    }

    double irr = apc_irr_calculation(cash_flows, 11, 0.15);

    printf("Initial investment: $%.0f\n", initial_investment);
    printf("Annual benefit:     $%.0f/year\n", annual_cash_benefit);
    printf("Project life:       %d years\n", project_life);
    printf("Discount rate:      %.1f%%\n", discount_rate * 100);
    printf("NPV:                 $%.0f\n", npv);
    printf("IRR:                 %.1f%%\n", irr * 100);

    if (npv > 0) {
        printf("DECISION: ACCEPT (NPV > $0)\n");
    } else {
        printf("DECISION: REJECT (NPV < $0)\n");
    }
    printf("\n");

    /* ================================================
     * Part 3: Break-Even Analysis
     * ================================================ */

    printf("--- Part 3: Break-Even Analysis ---\n");

    /* What minimum annual benefit is needed to justify the project? */
    /* Solve: -I0 + B * sum(1/(1+r)^t) = 0 */
    double pv_factor = 0.0;
    for (t = 1; t <= project_life; t++) {
        pv_factor += pow(1.0 + discount_rate, -t);
    }
    double min_benefit = initial_investment / pv_factor;

    BreakEvenAnalysis be = break_even_analyze(
        initial_investment, 200000.0, 650000.0, annual_cash_benefit);

    printf("Minimum annual benefit: $%.0f/year\n", min_benefit);
    printf("Break-even annual benefit: $%.0f/year\n", be.break_even_rate);
    printf("Current benefit: $%.0f/year\n", annual_cash_benefit);
    printf("Contribution margin: $%.0f/year\n", be.contribution_margin);

    /* Payback period */
    double cumulative = 0.0;
    int payback_year = 0;
    for (t = 1; t <= project_life; t++) {
        cumulative += annual_cash_benefit;
        if (cumulative >= initial_investment && payback_year == 0) {
            payback_year = t;
        }
    }
    printf("Simple payback: %d years\n", payback_year);
    printf("\n");

    /* ================================================
     * Part 4: Risk-Adjusted Analysis (VaR/CVaR)
     * ================================================ */

    printf("--- Part 4: Risk-Adjusted Metrics ---\n");

    /* Historical daily margin impact of improved control */
    double daily_benefits[] = {
        800, 1200, 950, 1100, 1300, 850, 1400, 1000, 900, 1500,
        750, 1100, 1250, 950, 1050, 1350, 880, 1150, 980, 1420,
        920, 1080, 1280, 860, 1120, 1320, 890, 1180, 960, 1380
    };
    int n_days = 30;

    /* Convert to daily benefit (positive = good) */
    double margins[30];
    for (t = 0; t < n_days; t++) {
        margins[t] = daily_benefits[t];
    }

    double var_95 = production_var(margins, n_days, 0.95);
    double cvar_95 = production_cvar(margins, n_days, 0.95);

    printf("Historical daily benefit data (%d days):\n", n_days);
    printf("  Mean daily benefit:   $%.0f/day\n",
           (cumulative / n_days));
    printf("  VaR (95%% confidence): $%.0f/day (worst-case benefit)\n", var_95);
    printf("  CVaR (95%%):           $%.0f/day (expected shortfall)\n", cvar_95);
    printf("\n");

    /* ================================================
     * Part 5: Production Economics Summary
     * ================================================ */

    printf("--- Part 5: Production Economics ---\n");

    double feed_rates[] = {500.0, 300.0};
    double feed_prices[] = {65.0, 50.0};
    double product_flows[] = {350.0, 200.0, 150.0};
    double product_prices[] = {95.0, 88.0, 72.0};
    double utility_usage[8] = {40, 25, 15, 8, 200, 100, 2, 1};

    UtilityCostModel util; memset(&util, 0, sizeof(util));
    util.fuel_gas_cost = 4.5;
    util.electricity_cost = 75.0;
    util.cooling_water_cost = 1.2;
    util.carbon_tax = 25.0;
    util.hp_steam_cost = 12.0;
    util.mp_steam_cost = 8.0;

    ProductionCost cost = production_cost_compute(
        feed_rates, feed_prices, 2, utility_usage, &util, 8000.0, 3500.0);

    production_cost_print(&cost);

    ProductionMargin margin = production_margin_compute(
        product_flows, product_prices, 3, &cost);

    production_margin_print(&margin);

    printf("\n=== APC Project Summary ===\n");
    printf("Project NPV:          $%.0f\n", npv);
    printf("Project IRR:          %.1f%%\n", irr * 100);
    printf("Simple payback:       %d years\n", payback_year);
    printf("VaR (95%%):            $%.0f/day\n", var_95);
    printf("Overall assessment:   %s\n", npv > 0 ? "VIABLE" : "NOT VIABLE");

    return 0;
}