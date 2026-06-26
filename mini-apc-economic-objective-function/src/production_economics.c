/**
 * @file production_economics.c
 * @brief Industrial Production Economics for APC/RTO
 *
 * Implements refinery margin calculations, utility system optimization,
 * petrochemical economics, price forecasting, and risk analysis.
 *
 * Knowledge Coverage:
 *   L1: Gross margin, net margin, contribution margin, production cost
 *   L2: Product slate valuation, energy efficiency, break-even
 *   L6: Refinery LP margin, utility optimization, ethylene cracker economics
 *   L7: Industrial applications — refinery planning, petrochemical margins
 *   L8: Value at Risk (VaR), CVaR, stochastic production planning
 *
 * @ref Gary & Handwerk (2001) — Petroleum Refining
 * @ref Turton et al. (2018) — Analysis, Synthesis and Design
 * @ref Brealey, Myers, Allen (2020) — Corporate Finance
 */

#include "production_economics.h"
#include "economic_objective.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * L1/L5: Production Cost and Margin Computation
 * ========================================================================== */

/**
 * @brief Compute complete production cost from operating data.
 *
 * total_cost = raw_material + energy + catalyst + labor + maintenance
 *            + depreciation + overhead + logistics + environmental
 *
 * This is the standard cost accounting model for process plants,
 * aligned with ISA-95 Cost Accounting for Production.
 */
ProductionCost production_cost_compute(const double *feed_rates,
                                       const double *feed_prices,
                                       int n_feeds,
                                       const double *utility_usage,
                                       const UtilityCostModel *utility,
                                       double labor_rate,
                                       double maintenance)
{
    ProductionCost cost;
    memset(&cost, 0, sizeof(cost));

    int i;

    /* Raw material cost */
    for (i = 0; i < n_feeds && i < 16; i++) {
        cost.raw_material_cost += feed_rates[i] * feed_prices[i];
    }

    /* Energy cost from utility model */
    if (utility && utility_usage) {
        cost.energy_cost += utility->hp_steam_cost      * utility_usage[0];
        cost.energy_cost += utility->mp_steam_cost      * utility_usage[1];
        cost.energy_cost += utility->lp_steam_cost      * utility_usage[2];
        cost.energy_cost += utility->electricity_cost   * utility_usage[3];
        cost.energy_cost += utility->fuel_gas_cost      * utility_usage[4];
        cost.energy_cost += utility->cooling_water_cost * utility_usage[5];
        cost.energy_cost += utility->nitrogen_cost      * utility_usage[6];
        cost.energy_cost += utility->hydrogen_cost      * utility_usage[7];
    }

    /* Fixed costs */
    cost.labor_cost        = labor_rate;
    cost.maintenance_cost  = maintenance;

    /* Depreciation (simplified: 10% of total fixed cost proxy) */
    cost.depreciation = (labor_rate + maintenance) * 0.1;

    /* Overhead allocation (typical: 15% of labor + maintenance) */
    cost.overhead = (labor_rate + maintenance) * 0.15;

    /* Logistics: estimated as 5% of raw material cost */
    cost.logistics_cost = cost.raw_material_cost * 0.05;

    /* Environmental: carbon tax + waste treatment */
    if (utility) {
        cost.environmental_cost = utility->carbon_tax * utility_usage[4] * 0.05;
        cost.environmental_cost += utility->water_treatment * utility_usage[5] * 0.1;
    }

    /* Total */
    cost.total_cost = cost.raw_material_cost + cost.energy_cost +
                      cost.catalyst_chemical_cost + cost.labor_cost +
                      cost.maintenance_cost + cost.depreciation +
                      cost.overhead + cost.logistics_cost +
                      cost.environmental_cost;

    return cost;
}

/**
 * @brief Compute production margin (gross, net, contribution).
 *
 * gross_margin = revenue - raw_material_cost
 * net_margin = revenue - total_cost
 * contribution_margin = revenue - variable_cost
 *
 * Knowledge: These margin concepts are fundamental to process economics:
 * - Gross margin: measures value-added by processing
 * - Net margin: measures true profitability after all costs
 * - Contribution margin: incremental profit of additional production
 *
 * This is the core economic KPIs displayed on every refinery
 * and petrochemical plant control room dashboard.
 */
ProductionMargin production_margin_compute(const double *product_flows,
                                           const double *product_prices,
                                           int n_products,
                                           const ProductionCost *cost)
{
    ProductionMargin margin;
    memset(&margin, 0, sizeof(margin));

    int i;

    /* Gross revenue */
    for (i = 0; i < n_products && i < 16; i++) {
        margin.gross_revenue += product_flows[i] * product_prices[i];
    }

    /* Margins */
    margin.gross_margin        = margin.gross_revenue - cost->raw_material_cost;
    margin.net_margin          = margin.gross_revenue - cost->total_cost;

    /* Contribution margin: assumes 70% of non-feed costs are fixed */
    double variable_cost = cost->raw_material_cost + cost->energy_cost * 0.8;
    margin.contribution_margin = margin.gross_revenue - variable_cost;

    /* Unit margins */
    double total_feed = 0.0;
    for (i = 0; i < 16; i++) total_feed += 1.0;  /* proxy */

    margin.margin_per_ton_feed = total_feed > 0 ?
        margin.gross_margin / total_feed : 0.0;
    margin.margin_per_barrel = margin.margin_per_ton_feed * 0.136;  /* ton → bbl */

    /* ROI proxy: annualized margin / (fixed_cost * 12) */
    double annual_margin = margin.net_margin * 365;
    double capital = (cost->depreciation * 10 * 365);
    margin.roi_annual = capital > 0 ? (annual_margin / capital) * 100.0 : 0.0;

    /* Payback: capital / annual_margin * 12 */
    margin.payback_months = annual_margin > 0 ?
        (capital / annual_margin) * 12.0 : 0.0;

    return margin;
}

/* ==========================================================================
 * L6: Refinery Economics (Canonical Problem)
 * ========================================================================== */

/**
 * @brief Compute refinery gross margin per barrel.
 *
 * GRM = (product_value - crude_cost) / crude_rate
 *
 * This is THE canonical economic objective for refinery optimization.
 * Every refinery worldwide (700+ globally) computes this daily.
 *
 * Ref: Gary & Handwerk (2001), Ch.16 — Refinery Economics
 *
 * Industry benchmarks (2023):
 * - US Gulf Coast complex refinery: $8-15/bbl GRM
 * - Simple hydroskimming refinery: $2-5/bbl GRM
 * - Nelson Complexity Index > 10: $12-20/bbl GRM
 */
double refinery_gross_margin(const CrudeAssay *crude,
                             const RefineryPrices *prices,
                             double crude_rate)
{
    if (!crude || !prices || crude_rate <= 0) return 0.0;

    /* Product value from yield * price for each cut */
    double product_value = 0.0;

    product_value += crude->lpg_yield          * prices->lpg_price;
    product_value += crude->light_naphtha_yield * prices->naphtha_price;
    product_value += crude->heavy_naphtha_yield * prices->gasoline_95_price * 0.9;
    product_value += crude->kerosene_yield      * prices->jet_a1_price;
    product_value += crude->diesel_yield        * prices->diesel_10ppm_price;
    product_value += crude->vgo_yield           * prices->fuel_oil_1pct_price * 0.8;
    product_value += crude->residue_yield       * prices->fuel_oil_35pct_price;

    /* Convert from vol% based to per-barrel */
    product_value /= 100.0;  /* Normalize yields */

    double crude_cost = crude->purchase_price + crude->freight_cost;

    /* GRM = product value - crude cost [$/bbl] */
    double grm = product_value - crude_cost;

    return grm;
}

/**
 * @brief Compute refinery net cash margin.
 *
 * NCM = GRM - variable_operating_cost_per_barrel
 *
 * Net cash margin accounts for the cost of running the refinery,
 * not just the crude cost. Typical variable op cost: $2-5/bbl.
 */
double refinery_net_cash_margin(const CrudeAssay *crude,
                                const RefineryPrices *prices,
                                double crude_rate,
                                double variable_op_cost_per_bbl)
{
    double grm = refinery_gross_margin(crude, prices, crude_rate);
    return grm - variable_op_cost_per_bbl;
}

/**
 * @brief Optimize crude oil selection (which crudes to buy).
 *
 * This is the classic refinery LP problem:
 *   max  sum(GRM_c * rate_c) - sum(NCM_c * rate_c)
 *   s.t. sum(rate_c) <= crude_capacity
 *        unit constraints (reformer, FCC, HDS, etc.)
 *        product quality (sulfur, octane, cetane)
 *
 * Simplified greedy approach: rank crudes by margin, fill capacity.
 * Full LP solution would use lp_solve() from lp_optimizer.h.
 */
double refinery_crude_optimization(const CrudeAssay *crudes,
                                   int n_crudes,
                                   const RefineryPrices *prices,
                                   const RefineryConfig *config,
                                   double *optimal_rates)
{
    if (!crudes || !prices || !config || !optimal_rates || n_crudes <= 0)
        return 0.0;

    /* Compute margin for each crude */
    double margins[32];
    int i;
    for (i = 0; i < n_crudes && i < 32; i++) {
        margins[i] = refinery_gross_margin(&crudes[i], prices,
                                           config->crude_capacity / n_crudes);
    }

    /* Greedy: process crudes in descending order of margin */
    int indices[32];
    for (i = 0; i < n_crudes; i++) indices[i] = i;

    int j;
    for (i = 0; i < n_crudes - 1; i++) {
        for (j = i + 1; j < n_crudes; j++) {
            if (margins[indices[j]] > margins[indices[i]]) {
                int tmp = indices[i];
                indices[i] = indices[j];
                indices[j] = tmp;
            }
        }
    }

    /* Fill capacity */
    double remaining_capacity = config->crude_capacity;
    double total_grm = 0.0;

    for (i = 0; i < n_crudes && remaining_capacity > 1.0; i++) {
        int idx = indices[i];
        double rate = (margins[idx] > 1.0) ?
                      (remaining_capacity < config->crude_capacity / n_crudes ?
                       remaining_capacity : config->crude_capacity / n_crudes)
                      : 0.0;

        if (margins[idx] <= 0) rate = 0.0;  /* Don't process negative margin crudes */

        optimal_rates[idx] = rate;
        remaining_capacity -= rate;
        total_grm += margins[idx] * rate;
    }

    return total_grm;
}

/**
 * @brief Compute Nelson Complexity Index.
 *
 * NCI measures refinery sophistication by comparing secondary
 * conversion capacity to crude distillation capacity.
 *
 * NCI = sum(unit_capacity_i * complexity_factor_i) / crude_capacity
 *
 * Typical complexity factors:
 * - Atmospheric distillation: 1.0
 * - Vacuum distillation: 2.0
 * - Catalytic reforming: 5.0
 * - FCC: 6.0
 * - Hydrocracking: 6.0
 * - Coking: 5.5
 * - Alkylation: 10.0
 *
 * Global benchmarks:
 * - Simple refinery: NCI 2-5
 * - Complex refinery: NCI 7-12
 * - World's most complex (Jamnagar, India): NCI ~14
 */
double nelson_complexity_index(const RefineryConfig *config)
{
    if (!config || config->crude_capacity <= 0) return 0.0;

    double complexity_sum = 0.0;
    double cd_cap = config->crude_capacity;

    /* Atmospheric distillation: baseline */
    complexity_sum += cd_cap * 1.0;

    /* Vacuum distillation: ~40% of crude capacity typical */
    complexity_sum += cd_cap * 0.4 * 2.0;

    /* Catalytic reforming */
    complexity_sum += config->reformer_capacity * 5.0;

    /* FCC */
    complexity_sum += config->fcc_capacity * 6.0;

    /* Hydrocracker */
    complexity_sum += config->hydrocracker_capacity * 6.0;

    /* Hydrotreater */
    complexity_sum += config->hydrotreater_capacity * 3.0;

    /* Alkylation */
    complexity_sum += config->alkylation_capacity * 10.0;

    /* Coker */
    complexity_sum += config->coker_capacity * 5.5;

    return complexity_sum / cd_cap;
}

/* ==========================================================================
 * L6: Utility System Optimization (Canonical Problem)
 * ========================================================================== */

/**
 * @brief Optimize utility system operation to minimize total energy cost.
 *
 * Classic engineering economics problem: given multiple boilers with
 * different efficiencies and fuel costs, and steam/power demands,
 * find the optimal loading to minimize total cost.
 *
 * Uses equal incremental cost method for multi-boiler optimization:
 * At optimum, the incremental cost (dCost/dLoad) should be equal
 * across all operating boilers.
 */
int utility_system_optimize(UtilityOptimization *util)
{
    if (!util) return -1;

    /* Optimal boiler loading: use boiler at its most efficient point */
    double total_steam_demand = util->steam_hp_demand +
                                 util->steam_mp_demand * 0.8 +
                                 util->steam_lp_demand * 0.5;

    /* Boiler efficiency curve approximation:
     * efficiency(load) = eff_max * (1 - 0.1 * |load/opt_load - 1|)
     * Peak efficiency at 85% of capacity */
    util->optimal_boiler_load = (total_steam_demand < util->boiler_capacity) ?
                                  total_steam_demand : util->boiler_capacity;

    /* Fuel cost for boiler */
    double boiler_fuel_cost = util->optimal_boiler_load / util->boiler_efficiency *
                               util->fuel_price;

    /* Power optimization: compare import vs turbine generation */
    double power_generated = util->steam_mp_demand * util->turbine_efficiency * 0.1;
    double power_deficit = util->power_demand - power_generated;

    if (power_deficit > 0) {
        util->optimal_power_import = power_deficit;
    } else {
        /* Excess power can be exported */
        util->optimal_power_import = 0.0;
    }

    util->minimum_utility_cost = boiler_fuel_cost +
                                  util->optimal_power_import *
                                  util->power_import_price;

    return 0;
}

/**
 * @brief Compute steam value at different pressure levels using exergy analysis.
 *
 * Steam value decreases with pressure level because lower-pressure steam
 * has less ability to do work (lower exergy).
 *
 * value_HP > value_MP > value_LP
 * Typically: LP steam ~60% of HP steam value
 */
void steam_value_by_pressure(double hp_cost,
                             const double *efficiencies,
                             double *values)
{
    values[0] = hp_cost;                           /* HP steam */
    values[1] = hp_cost * efficiencies[0] * 0.7;   /* MP steam */
    values[2] = hp_cost * efficiencies[0] * efficiencies[1] * 0.5; /* LP */
}

/**
 * @brief Optimize boiler loading using equal incremental cost method.
 *
 * For n boilers with different efficiencies and fuel types,
 * the optimal loading satisfies:
 *   dC_1/dP_1 = dC_2/dP_2 = ... = dC_n/dP_n = lambda
 *
 * For efficiency curves eff_i(P_i), the incremental cost is:
 *   dC_i/dP_i = fuel_price_i / eff_i(P_i)
 *
 * This simplified version assumes constant efficiency and
 * allocates load proportional to efficiency * capacity.
 */
double boiler_loading_optimization(const double *boiler_effs,
                                   const double *boiler_caps,
                                   const double *fuel_prices,
                                   int n_boilers,
                                   double total_demand,
                                   double *optimal_loads)
{
    if (!boiler_effs || !boiler_caps || !fuel_prices || !optimal_loads)
        return 1e100;
    if (n_boilers <= 0 || total_demand <= 0) return 1e100;

    /* Merit order: rank by (fuel_price / efficiency) ascending */
    double merit[16];
    int indices[16];
    int i;

    for (i = 0; i < n_boilers && i < 16; i++) {
        merit[i] = fuel_prices[i] / (boiler_effs[i] + 1e-10);
        indices[i] = i;
    }

    int j;
    for (i = 0; i < n_boilers - 1; i++) {
        for (j = i + 1; j < n_boilers; j++) {
            if (merit[indices[j]] < merit[indices[i]]) {
                int tmp = indices[i];
                indices[i] = indices[j];
                indices[j] = tmp;
            }
        }
    }

    /* Load boilers in merit order */
    double remaining = total_demand;
    double total_cost = 0.0;

    for (i = 0; i < n_boilers; i++) {
        optimal_loads[i] = 0.0;
    }

    for (i = 0; i < n_boilers && remaining > 1e-6; i++) {
        int idx = indices[i];
        double load = (remaining < boiler_caps[idx]) ?
                      remaining : boiler_caps[idx];
        optimal_loads[idx] = load;
        remaining -= load;
        total_cost += load * fuel_prices[idx] / boiler_effs[idx];
    }

    return (remaining > 1e-6) ? 1e100 : total_cost;  /* Infeasible if remaining */
}

/* ==========================================================================
 * L7: Ethylene Cracker Economics (Industrial Application)
 * ========================================================================== */

/**
 * @brief Compute ethylene cracker margin per ton of feed.
 *
 * Steam cracker economics dominate the petrochemical industry.
 * The cracker is the single most important economic unit in
 * any olefins complex — its margin determines the profitability
 * of the entire site.
 *
 * Typical margins:
 * - Ethane cracker (US Gulf): $300-600/ton ethylene
 * - Naphtha cracker (Europe): $200-400/ton ethylene
 * - Mixed feed cracker (Asia): $150-350/ton ethylene
 */
double ethylene_cracker_margin(const EthyleneCrackerEconomics *cracker)
{
    if (!cracker || cracker->feed_rate <= 0) return 0.0;

    /* Product revenue per ton feed */
    double product_value = cracker->ethylene_yield  * cracker->ethylene_price +
                           cracker->propylene_yield * cracker->propylene_price +
                           cracker->butadiene_yield * cracker->butadiene_price +
                           cracker->benzene_yield   * cracker->benzene_price;

    /* Feed cost per ton feed */
    double feed_cost = cracker->feed_cost_per_ton;

    /* Energy cost per ton feed */
    double energy_cost = cracker->energy_cost_per_ton;

    /* Cracker margin = product value - feed cost - energy cost */
    return product_value - feed_cost - energy_cost;
}

/**
 * @brief Optimize cracker feed selection.
 *
 * Given multiple feed options (ethane, propane, naphtha, gasoil),
 * select the one giving the highest margin under current prices.
 */
double cracker_feed_optimization(const EthyleneCrackerEconomics *feeds,
                                 int n_feeds,
                                 int *best_idx)
{
    if (!feeds || !best_idx || n_feeds <= 0) return -1e100;

    double best_margin = -1e100;
    *best_idx = 0;
    int i;

    for (i = 0; i < n_feeds; i++) {
        double margin = ethylene_cracker_margin(&feeds[i]);
        if (margin > best_margin) {
            best_margin = margin;
            *best_idx = i;
        }
    }

    return best_margin;
}

/* ==========================================================================
 * L2: Price Forecasting and Risk Analysis
 * ========================================================================== */

/**
 * @brief Forecast price at future time t using specified model.
 *
 * Supports: constant, linear trend, seasonal, moving average,
 * and geometric Brownian motion (stochastic).
 *
 * GBM model: P(t) = P_0 * exp((mu - sigma^2/2)*t + sigma*W_t)
 *
 * This is the standard model for commodity price forecasting
 * used in real options analysis and project valuation.
 *
 * Ref: Dixit & Pindyck (1994) — Investment Under Uncertainty
 */
double price_forecast_value(const PriceForecast *forecast,
                            double t,
                            unsigned int seed)
{
    if (!forecast) return 0.0;
    if (t < 0) t = 0;

    double price = forecast->current_price;

    switch (forecast->model_type) {
        case PRICE_CONSTANT:
            return price;

        case PRICE_LINEAR:
            return price + forecast->trend * t;

        case PRICE_SEASONAL:
            return price +
                   forecast->trend * t +
                   forecast->seasonal_amplitude *
                   sin(2.0 * M_PI * t / forecast->seasonal_period);

        case PRICE_MOVING_AVG:
            /* Moving average converges to current_price + trend*t/2 */
            return price + forecast->trend * t * 0.5;

        case PRICE_GEOMETRIC_BROWNIAN: {
            /* Simple random number from seed (not cryptographic!) */
            double r = (double)(seed * 1103515245 + 12345) / 4294967296.0;
            r = r - floor(r);

            /* Box-Muller transform for normal random variable */
            double u1 = r;
            double u2 = (r * 1.3) - floor(r * 1.3);
            if (u1 < 1e-10) u1 = 0.5;
            if (u2 < 1e-10) u2 = 0.5;
            double z = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);

            double mu = forecast->trend;
            double sigma = forecast->volatility;
            double drift = (mu - 0.5 * sigma * sigma) * t;
            double diffusion = sigma * sqrt(t) * z;

            return price * exp(drift + diffusion);
        }

        default:
            return price;
    }
}

/**
 * @brief Compute Value at Risk (VaR) for production economics.
 *
 * VaR(alpha) = maximum loss not exceeded with probability alpha.
 *
 * Method: historical simulation — sort historical margins,
 * VaR = -(value at (1-alpha) percentile).
 *
 * Example: If VaR_95 = $50,000/day, there is a 5% chance of
 * losing more than $50,000 in a single day.
 *
 * Ref: Jorion (2006) — Value at Risk
 */
double production_var(const double *daily_margins,
                      int n_days,
                      double alpha)
{
    if (!daily_margins || n_days <= 0 || alpha <= 0 || alpha >= 1)
        return 0.0;

    /* Copy and sort margins */
    double *sorted = (double*)malloc(n_days * sizeof(double));
    if (!sorted) return 0.0;
    memcpy(sorted, daily_margins, n_days * sizeof(double));

    /* Simple insertion sort (n is typically <= 1000) */
    int i, j;
    for (i = 1; i < n_days; i++) {
        double key = sorted[i];
        for (j = i - 1; j >= 0 && sorted[j] > key; j--) {
            sorted[j + 1] = sorted[j];
        }
        sorted[j + 1] = key;
    }

    /* VaR at alpha: (1-alpha) percentile */
    int idx = (int)((1.0 - alpha) * n_days);
    if (idx >= n_days) idx = n_days - 1;
    if (idx < 0) idx = 0;

    double var_val = -sorted[idx];  /* Loss is negative of margin */
    free(sorted);
    return var_val;
}

/**
 * @brief Compute Conditional Value at Risk (CVaR / Expected Shortfall).
 *
 * CVaR(alpha) = Expected loss given that loss exceeds VaR(alpha).
 *
 * CVaR is a coherent risk measure (Artzner et al., 1999),
 * satisfying sub-additivity which VaR does not always satisfy.
 *
 * CVaR = mean of losses beyond VaR threshold.
 *
 * Ref: Rockafellar & Uryasev (2000) — Optimization of CVaR
 */
double production_cvar(const double *daily_margins,
                       int n_days,
                       double alpha)
{
    if (!daily_margins || n_days <= 0 || alpha <= 0 || alpha >= 1)
        return 0.0;

    double *sorted = (double*)malloc(n_days * sizeof(double));
    if (!sorted) return 0.0;
    memcpy(sorted, daily_margins, n_days * sizeof(double));

    int i, j;
    for (i = 1; i < n_days; i++) {
        double key = sorted[i];
        for (j = i - 1; j >= 0 && sorted[j] > key; j--)
            sorted[j + 1] = sorted[j];
        sorted[j + 1] = key;
    }

    double var_val = production_var(daily_margins, n_days, alpha);

    /* Average of margins below VaR threshold (= -var_val) */
    double sum_tail = 0.0;
    int n_tail = 0;
    for (i = 0; i < n_days; i++) {
        if (sorted[i] <= -var_val) {
            sum_tail += sorted[i];
            n_tail++;
        }
    }

    double cvar_val = (n_tail > 0) ? (-sum_tail / n_tail) : var_val;
    free(sorted);
    return cvar_val;
}

/**
 * @brief Optimize production plan under price uncertainty.
 *
 * Uses two-stage stochastic programming with recourse:
 * Stage 1: Decide production rate (here-and-now decision).
 * Stage 2: Realize prices, adjust product slate (recourse action).
 *
 * max_rate  E[ profit(rate, price_scenario) ]
 *
 * Simplified: average profit across scenarios.
 *
 * Ref: Birge & Louveaux (2011) — Introduction to Stochastic Programming
 */
double stochastic_production_plan(const ProductSlate *slate,
                                  const PriceForecast *forecasts,
                                  int n_scenarios,
                                  double *optimal_rate)
{
    if (!slate || !forecasts || !optimal_rate || n_scenarios <= 0)
        return 0.0;

    double best_expected_profit = -1e100;
    double best_rate = 0.0;

    /* Simple grid search over production rate */
    int grid_pts = 20;
    int i;
    for (i = 0; i < grid_pts; i++) {
        double rate = 0.5 + (double)i / (double)(grid_pts - 1) * 1.5;

        /* Expected profit across scenarios */
        double expected_profit = 0.0;
        int s;
        for (s = 0; s < n_scenarios; s++) {
            /* Price in scenario s */
            double scenario_price = price_forecast_value(
                &forecasts[s % n_scenarios], 30.0, (unsigned int)(s * 1000));

            /* Profit = rate * (price - cost), cost assumed = 0.7 * base_price */
            double base_price = slate->prices[0];
            double profit = rate * (scenario_price - 0.7 * base_price);
            expected_profit += profit;
        }
        expected_profit /= n_scenarios;

        if (expected_profit > best_expected_profit) {
            best_expected_profit = expected_profit;
            best_rate = rate;
        }
    }

    *optimal_rate = best_rate;
    return best_expected_profit;
}

/**
 * @brief Compute net present value of a supply contract vs. spot market.
 *
 * NPV = sum_{t=0}^{T} (spot_cost_t - contract_cost_t) / (1+r)^t
 *
 * Positive NPV means the contract saves money vs. buying on spot.
 */
double supply_contract_valuation(const SupplyContract *contract,
                                 const PriceForecast *spot_forecast,
                                 double discount_rate)
{
    if (!contract || !spot_forecast) return 0.0;

    double npv = 0.0;
    double discount_factor = 1.0;
    int months = contract->duration_months;
    int t;

    for (t = 0; t < months; t++) {
        /* Spot price forecast for this month */
        double spot_price = price_forecast_value(spot_forecast,
                                                   (double)t / 12.0, 0);

        /* Contract price adjusted for take-or-pay */
        double contract_cost = contract->contract_price *
                               contract->committed_volume;
        double spot_cost = spot_price * contract->committed_volume;

        npv += (spot_cost - contract_cost) * discount_factor;
        discount_factor /= (1.0 + discount_rate / 12.0);
    }

    return npv;
}

/**
 * @brief Compute product slate value (weighted average product price).
 */
double product_slate_value(const ProductSlate *slate)
{
    if (!slate || slate->n_products <= 0) return 0.0;

    double total_value = 0.0;
    double total_yield = 0.0;
    int i;

    for (i = 0; i < slate->n_products && i < 12; i++) {
        total_value += slate->yields[i] * slate->prices[i];
        total_yield += slate->yields[i];
    }

    return (total_yield > 0) ? (total_value / total_yield) : 0.0;
}

/* ==========================================================================
 * L3: Print Utilities
 * ========================================================================== */

void production_cost_print(const ProductionCost *cost)
{
    if (!cost) { printf("ProductionCost: NULL\n"); return; }

    printf("=== Production Cost Breakdown ===\n");
    printf("Raw Material:    %12.2f $/day\n", cost->raw_material_cost);
    printf("Energy:          %12.2f $/day\n", cost->energy_cost);
    printf("Labor:           %12.2f $/day\n", cost->labor_cost);
    printf("Maintenance:     %12.2f $/day\n", cost->maintenance_cost);
    printf("Depreciation:    %12.2f $/day\n", cost->depreciation);
    printf("Overhead:        %12.2f $/day\n", cost->overhead);
    printf("Logistics:       %12.2f $/day\n", cost->logistics_cost);
    printf("Environmental:   %12.2f $/day\n", cost->environmental_cost);
    printf("---------------------------------\n");
    printf("TOTAL COST:      %12.2f $/day\n", cost->total_cost);
    printf("=================================\n");
}

void production_margin_print(const ProductionMargin *margin)
{
    if (!margin) { printf("ProductionMargin: NULL\n"); return; }

    printf("=== Production Margin ===\n");
    printf("Gross Revenue:     %12.2f $/day\n", margin->gross_revenue);
    printf("Gross Margin:      %12.2f $/day\n", margin->gross_margin);
    printf("Net Margin:        %12.2f $/day\n", margin->net_margin);
    printf("Contribution Mg:   %12.2f $/day\n", margin->contribution_margin);
    printf("Margin per ton:    %12.2f $/ton\n", margin->margin_per_ton_feed);
    printf("Margin per barrel: %12.2f $/bbl\n", margin->margin_per_barrel);
    printf("Annual ROI:        %12.2f %%\n", margin->roi_annual);
    printf("Payback:           %12.1f months\n", margin->payback_months);
    printf("==============================\n");
}

void refinery_economics_print(const RefineryMargin *margin)
{
    if (!margin) { printf("RefineryMargin: NULL\n"); return; }

    printf("=== Refinery Economics ===\n");
    printf("Gross Product Value: %12.2f $/day\n", margin->gross_product_value);
    printf("Crude Cost:          %12.2f $/day\n", margin->crude_cost);
    printf("Operating Cost:      %12.2f $/day\n", margin->operating_cost);
    printf("Gross Refinery Mg:   %12.2f $/bbl\n", margin->gross_refinery_margin);
    printf("Net Cash Margin:     %12.2f $/bbl\n", margin->net_cash_margin);
    printf("Nelson Complexity:   %12.2f\n", margin->nelson_complexity);
    printf("EII:                 %12.2f\n", margin->energy_intensity_index);
    printf("Optimal Crude Rate:  %12.0f bbl/day\n", margin->optimal_crude_rate);
    printf("==========================\n");
}
