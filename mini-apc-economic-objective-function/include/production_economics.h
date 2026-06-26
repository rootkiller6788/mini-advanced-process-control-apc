/**
 * @file production_economics.h
 * @brief Production Economics for Industrial APC/RTO
 *
 * Models for industrial production economics: refining margins,
 * utility system optimization, product blending economics, and
 * supply chain value assessment.
 *
 * Knowledge Coverage:
 *   L1 Definitions: Gross margin, net margin, conversion cost, utility cost
 *   L2 Core Concepts: Value chain, margin optimization, energy efficiency
 *   L6 Canonical Problems: Refinery LP, utility system optimization
 *   L7 Industrial Applications: Ethylene margin, refinery planning
 *
 * @ref Gary & Handwerk (2001) - Petroleum Refining: Technology and Economics
 * @ref Turton et al. (2018) - Analysis, Synthesis and Design of Chemical Processes
 * @ref ISO 50001: Energy management systems
 *
 * Nine-School Alignment:
 * - MIT 2.75: Precision Machine Design (manufacturing economics)
 * - Stanford ENGR205: Industrial process economics
 * - CMU 24-652: Engineering Economics
 * - Purdue ME 575: Manufacturing cost analysis
 */

#ifndef PRODUCTION_ECONOMICS_H
#define PRODUCTION_ECONOMICS_H

#include <stddef.h>
#include "economic_objective.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Production Cost & Margin Structures
 * ========================================================================== */

/** Production cost breakdown.
 *  Maps to ISA-95 Cost accounting for production. */
typedef struct {
    double   raw_material_cost;     /**< Feedstock + raw material [$/day] */
    double   energy_cost;           /**< Total energy cost [$/day] */
    double   catalyst_chemical_cost;/**< Catalysts and chemicals [$/day] */
    double   labor_cost;            /**< Operating labor [$/day] */
    double   maintenance_cost;      /**< Routine maintenance [$/day] */
    double   depreciation;          /**< Equipment depreciation [$/day] */
    double   overhead;              /**< Plant overhead allocation [$/day] */
    double   logistics_cost;        /**< Shipping, storage, logistics [$/day] */
    double   environmental_cost;    /**< Waste treatment, emissions [$/day] */
    double   total_cost;            /**< Sum of all costs [$/day] */
} ProductionCost;

/** Production revenue and margin.
 *  Gross Margin = Revenue - Raw Material Cost
 *  Net Margin = Revenue - Total Cost
 *  Contribution Margin = Revenue - Variable Cost */
typedef struct {
    double   gross_revenue;         /**< Total product sales [$/day] */
    double   byproduct_credit;      /**< Revenue from byproducts [$/day] */
    double   gross_margin;          /**< Revenue - feedstock cost [$/day] */
    double   net_margin;            /**< Revenue - total cost [$/day] */
    double   contribution_margin;   /**< Revenue - variable cost [$/day] */
    double   margin_per_ton_feed;   /**< Margin per ton of feed [$/ton] */
    double   margin_per_barrel;     /**< Margin per barrel (refining) [$/bbl] */
    double   roi_annual;            /**< Annualized return on investment [%] */
    double   payback_months;        /**< Investment payback period [months] */
} ProductionMargin;

/** Product slate (bundle of products from a process).
 *  Determines overall economics through yield distribution. */
typedef struct {
    char     product_names[12][32]; /**< Product names */
    double   yields[12];            /**< Yield fractions (sum to 1.0) */
    double   prices[12];            /**< Current market prices */
    double   qualities[12][4];      /**< Quality attributes per product */
    int      n_products;            /**< Number of products in slate */
    double   total_value;           /**< Weighted average product value */
} ProductSlate;

/* ==========================================================================
 * L6: Refinery Economics (Canonical Problem)
 * ========================================================================== */

/** Crude oil assay — determines product yields from a crude.
 *  Key input to refinery LP for crude selection and optimization. */
typedef struct {
    char     crude_name[32];
    double   api_gravity;           /**< API gravity */
    double   sulfur_wt_pct;         /**< Sulfur content [wt%] */
    double   tan;                   /**< Total Acid Number */
    double   purchase_price;        /**< Delivered cost [$/bbl] */
    double   freight_cost;          /**< Shipping cost [$/bbl] */
    /* TBP cut yields [vol%] */
    double   lpg_yield;             /**< LPG yield [vol%] */
    double   light_naphtha_yield;   /**< Light naphtha yield [vol%] */
    double   heavy_naphtha_yield;   /**< Heavy naphtha yield [vol%] */
    double   kerosene_yield;        /**< Kerosene/jet yield [vol%] */
    double   diesel_yield;          /**< Diesel yield [vol%] */
    double   vgo_yield;             /**< Vacuum gas oil yield [vol%] */
    double   residue_yield;         /**< Atmospheric residue yield [vol%] */
    double   total_yield;           /**< Should be 100 vol% */
} CrudeAssay;

/** Refinery product prices (market indicators).
 *  These drive the economic optimization of crude selection,
 *  cut points, and operating severity. */
typedef struct {
    double   lpg_price;             /**< [$/bbl] or [$/ton] */
    double   gasoline_95_price;     /**< [$/bbl] */
    double   gasoline_91_price;     /**< [$/bbl] */
    double   jet_a1_price;          /**< [$/bbl] */
    double   diesel_10ppm_price;    /**< [$/bbl] */
    double   diesel_500ppm_price;   /**< [$/bbl] */
    double   fuel_oil_1pct_price;   /**< [$/bbl] */
    double   fuel_oil_35pct_price;  /**< [$/bbl] */
    double   naphtha_price;         /**< [$/bbl] */
    double   asphalt_price;         /**< [$/bbl] */
    double   sulfur_price;          /**< [$/ton] */
    double   hydrogen_price;        /**< [$/ton] */
} RefineryPrices;

/** Refinery configuration — process unit capacities.
 *  Defines the feasible operating space for economic optimization. */
typedef struct {
    double   crude_capacity;        /**< Crude distillation [bbl/day] */
    double   reformer_capacity;     /**< Catalytic reforming [bbl/day] */
    double   fcc_capacity;          /**< FCC unit [bbl/day] */
    double   hydrocracker_capacity; /**< Hydrocracker [bbl/day] */
    double   hydrotreater_capacity; /**< Diesel hydrotreater [bbl/day] */
    double   alkylation_capacity;   /**< Alkylation [bbl/day] */
    double   isomerization_capacity;/**< Isomerization [bbl/day] */
    double   coker_capacity;        /**< Delayed coker [bbl/day] */
    double   hydrogen_plant_cap;    /**< H2 production [MMSCFD] */
    double   sulfur_recovery_cap;   /**< Sulfur recovery [ton/day] */
} RefineryConfig;

/** Refinery margin calculation result.
 *  The classic refinery LP problem output. */
typedef struct {
    double   gross_product_value;   /**< Sum of product values [$/day] */
    double   crude_cost;            /**< Feedstock cost [$/day] */
    double   operating_cost;        /**< Variable operating cost [$/day] */
    double   gross_refinery_margin; /**< GRM = product - crude [$/bbl] */
    double   net_cash_margin;       /**< NCM = GRM - op_cost [$/bbl] */
    double   nelson_complexity;     /**< Nelson Complexity Index */
    double   energy_intensity_index;/**< EII (energy/throughput) */
    double   optimal_crude_rate;    /**< Optimal crude throughput [bbl/day] */
    int      n_active_crudes;       /**< Number of crudes in optimal slate */
} RefineryMargin;

/* ==========================================================================
 * L7: Petrochemical Economics (Industrial Applications)
 * ========================================================================== */

/** Ethylene cracker economics.
 *  Steam cracker margin = product value - feed cost - energy cost. */
typedef struct {
    char     feed_type[32];         /**< Ethane, propane, naphtha, gasoil */
    double   feed_rate;             /**< Feed rate [ton/day] */
    double   feed_cost_per_ton;     /**< [$/ton] */
    double   ethylene_yield;        /**< [wt%] */
    double   propylene_yield;       /**< [wt%] */
    double   butadiene_yield;       /**< [wt%] */
    double   benzene_yield;         /**< [wt%] */
    double   other_yields;          /**< [wt%] */
    double   ethylene_price;        /**< [$/ton] */
    double   propylene_price;       /**< [$/ton] */
    double   butadiene_price;       /**< [$/ton] */
    double   benzene_price;         /**< [$/ton] */
    double   energy_cost_per_ton;   /**< Energy cost per ton feed [$/ton] */
    double   cracker_margin;        /**< Computed margin [$/ton feed] */
} EthyleneCrackerEconomics;

/* ==========================================================================
 * L6: Utility System Economics
 * ========================================================================== */

/** Utility system optimization model.
 *  Minimizes total utility cost subject to demand satisfaction. */
typedef struct {
    double   steam_hp_demand;       /**< HP steam demand [ton/h] */
    double   steam_mp_demand;       /**< MP steam demand [ton/h] */
    double   steam_lp_demand;       /**< LP steam demand [ton/h] */
    double   power_demand;          /**< Electric power demand [MW] */
    double   fuel_demand;           /**< Fuel demand [MMBTU/h] */

    double   boiler_capacity;       /**< Boiler max capacity [ton/h] */
    double   boiler_efficiency;     /**< Boiler efficiency [fraction] */
    double   fuel_price;            /**< Fuel price [$/MMBTU] */
    double   power_import_price;    /**< Grid power import [$/MWh] */
    double   power_export_price;    /**< Power export value [$/MWh] */

    double   turbine_capacity;      /**< Steam turbine [MW] */
    double   turbine_efficiency;    /**< Isentropic efficiency */

    double   optimal_boiler_load;   /**< Optimized boiler firing [ton/h] */
    double   optimal_power_import;  /**< Optimized power import [MW] */
    double   minimum_utility_cost;  /**< Minimum achievable cost [$/h] */
} UtilityOptimization;

/* ==========================================================================
 * L2: Price Forecasting & Contract Models
 * ========================================================================== */

/** Price forecast model types. */
typedef enum {
    PRICE_CONSTANT   = 0,           /**< Constant price assumption */
    PRICE_LINEAR     = 1,           /**< Linear trend */
    PRICE_SEASONAL   = 2,           /**< Seasonal variation */
    PRICE_MOVING_AVG = 3,           /**< Moving average */
    PRICE_GEOMETRIC_BROWNIAN = 4    /**< Stochastic price model */
} PriceModelType;

/** Price forecast specification. */
typedef struct {
    PriceModelType model_type;
    double   current_price;
    double   trend;                 /**< Linear trend slope [$/unit/day] */
    double   volatility;            /**< Price volatility (sigma) */
    double   seasonal_amplitude;    /**< Seasonal variation amplitude */
    double   seasonal_period;       /**< Seasonal period [days] */
    double   mean_reversion;        /**< Mean reversion rate */
} PriceForecast;

/** Supply contract model.
 *  Impacts economic optimization through volume commitments and
 *  take-or-pay clauses. */
typedef struct {
    char     contract_name[32];
    char     supplier_name[32];
    double   committed_volume;      /**< Minimum take [units/day] */
    double   maximum_volume;        /**< Maximum supply [units/day] */
    double   contract_price;        /**< Contract price [$/unit] */
    double   spot_price_premium;    /**< Premium over spot for flexibility */
    double   take_or_pay_pct;       /**< Minimum % of committed volume to pay */
    int      has_evergreen;         /**< Auto-renewal clause */
    int      duration_months;       /**< Remaining contract duration */
} SupplyContract;

/* ==========================================================================
 * L5: Core API - Production Economics
 * ========================================================================== */

/**
 * @brief Compute complete production cost from operating data.
 *
 * @param feed_rates    Feedstock flow rates [ton/day].
 * @param feed_prices   Feedstock unit prices [$/ton].
 * @param n_feeds       Number of feedstocks.
 * @param utility_usage Utility consumption rates.
 * @param utility       Utility cost model.
 * @param labor_rate    Total labor cost [$/day].
 * @param maintenance   Daily maintenance cost [$/day].
 * @return ProductionCost structure with all components.
 */
ProductionCost production_cost_compute(const double *feed_rates,
                                       const double *feed_prices,
                                       int n_feeds,
                                       const double *utility_usage,
                                       const UtilityCostModel *utility,
                                       double labor_rate,
                                       double maintenance);

/**
 * @brief Compute production margin.
 *
 * @param product_flows Product flow rates [ton/day].
 * @param product_prices Product unit prices [$/ton].
 * @param n_products    Number of products.
 * @param cost          Production cost (from production_cost_compute).
 * @return ProductionMargin with all margin metrics.
 */
ProductionMargin production_margin_compute(const double *product_flows,
                                           const double *product_prices,
                                           int n_products,
                                           const ProductionCost *cost);

/* ==========================================================================
 * L6: Refinery Economics API (Canonical Problem)
 * ========================================================================== */

/**
 * @brief Compute refinery gross margin per barrel.
 *
 * GRM = (sum(product_value_i) - crude_cost) / crude_throughput
 *
 * This is THE canonical objective function for refinery LP optimization.
 * Implemented since the 1950s by every refinery worldwide.
 */
double refinery_gross_margin(const CrudeAssay *crude,
                             const RefineryPrices *prices,
                             double crude_rate);

/**
 * @brief Compute refinery net cash margin.
 *
 * NCM = GRM - variable_operating_cost_per_barrel
 */
double refinery_net_cash_margin(const CrudeAssay *crude,
                                const RefineryPrices *prices,
                                double crude_rate,
                                double variable_op_cost_per_bbl);

/**
 * @brief Optimize crude slate (which crudes to buy, how much of each).
 *
 * Classic refinery LP problem:
 *   max  sum(GRM_i * rate_i)
 *   s.t. sum(rate_i) <= crude_capacity
 *        unit capacity constraints
 *        product quality constraints
 *
 * @param crudes        Available crude assays.
 * @param n_crudes      Number of crude options.
 * @param prices        Product prices.
 * @param config        Refinery configuration.
 * @param optimal_rates Output: optimal processing rate per crude.
 * @return Optimal total GRM [$/day].
 */
double refinery_crude_optimization(const CrudeAssay *crudes,
                                   int n_crudes,
                                   const RefineryPrices *prices,
                                   const RefineryConfig *config,
                                   double *optimal_rates);

/**
 * @brief Compute Nelson Complexity Index.
 *
 * NCI = sum(unit_capacity * complexity_factor) / crude_capacity
 * Standard metric for refinery sophistication and capital intensity.
 */
double nelson_complexity_index(const RefineryConfig *config);

/* ==========================================================================
 * L6: Utility Optimization API (Canonical Problem)
 * ========================================================================== */

/**
 * @brief Optimize utility system operation.
 *
 * Minimize: fuel_cost + power_import_cost - power_export_credit
 * Subject to: steam & power demand satisfaction, equipment capacities.
 *
 * Implements equal incremental cost method for multi-boiler optimization.
 *
 * @param util  Utility system specification.
 * @return 0 if optimal, -1 if infeasible.
 */
int utility_system_optimize(UtilityOptimization *util);

/**
 * @brief Compute steam value at different pressure levels.
 *
 * Uses enthalpy-based exergy analysis.
 *
 * @param hp_cost HP steam generation cost [$/ton].
 * @param efficiencies Turbine efficiencies at each level.
 * @param values Output: steam values [$/ton] for HP, MP, LP.
 */
void steam_value_by_pressure(double hp_cost,
                             const double *efficiencies,
                             double *values);

/**
 * @brief Optimize fuel mix for multiple boilers.
 *
 * Given multiple boilers with different efficiencies and fuel options,
 * find the optimal loading to minimize total fuel cost.
 *
 * @param boiler_effs      Boiler efficiencies (n_boilers).
 * @param boiler_caps      Boiler capacities (n_boilers).
 * @param fuel_prices      Fuel prices per boiler.
 * @param n_boilers        Number of boilers.
 * @param total_demand     Total steam demand.
 * @param optimal_loads    Output: optimal load per boiler.
 * @return Minimum fuel cost [$/h].
 */
double boiler_loading_optimization(const double *boiler_effs,
                                   const double *boiler_caps,
                                   const double *fuel_prices,
                                   int n_boilers,
                                   double total_demand,
                                   double *optimal_loads);

/* ==========================================================================
 * L7: Ethylene Cracker Economics API
 * ========================================================================== */

/**
 * @brief Compute ethylene cracker margin.
 *
 * Cracker margin = sum(yield_i * price_i) - feed_cost - energy_cost
 *
 * This drives the economic optimization of cracker severity and feed selection.
 */
double ethylene_cracker_margin(const EthyleneCrackerEconomics *cracker);

/**
 * @brief Optimize cracker feed selection.
 *
 * Given multiple feed options (ethane, propane, naphtha, etc.),
 * select the most economic feed based on current prices and yields.
 *
 * @param feeds    Array of feed economics.
 * @param n_feeds  Number of feed options.
 * @param best_idx Output: index of most economic feed.
 * @return Margin of best feed [$/ton].
 */
double cracker_feed_optimization(const EthyleneCrackerEconomics *feeds,
                                 int n_feeds,
                                 int *best_idx);

/* ==========================================================================
 * L2: Price Forecasting & Risk
 * ========================================================================== */

/**
 * @brief Forecast price at future time using specified model.
 *
 * @param forecast Model specification.
 * @param t        Future time [days from now].
 * @param seed     Random seed (for stochastic models, 0 for deterministic).
 * @return Forecasted price.
 */
double price_forecast_value(const PriceForecast *forecast,
                            double t,
                            unsigned int seed);

/**
 * @brief Compute Value at Risk (VaR) for production economics.
 *
 * VaR(alpha) = loss level not exceeded with probability alpha.
 * Uses historical simulation method.
 *
 * @param daily_margins Historical daily margin data.
 * @param n_days        Number of days of history.
 * @param alpha         Confidence level (e.g., 0.95 for 95% VaR).
 * @return VaR value (maximum loss at given confidence).
 */
double production_var(const double *daily_margins,
                      int n_days,
                      double alpha);

/**
 * @brief Compute Conditional Value at Risk (CVaR / Expected Shortfall).
 *
 * CVaR = expected loss given that loss exceeds VaR.
 *
 * @return CVaR value.
 */
double production_cvar(const double *daily_margins,
                       int n_days,
                       double alpha);

/**
 * @brief Optimize production plan under price uncertainty.
 *
 * Uses two-stage stochastic programming with recourse.
 * Stage 1: Decide production rate (here-and-now).
 * Stage 2: Realize price, adjust product slate (recourse).
 *
 * @return Expected profit under optimal plan.
 */
double stochastic_production_plan(const ProductSlate *slate,
                                  const PriceForecast *forecasts,
                                  int n_scenarios,
                                  double *optimal_rate);

/**
 * @brief Compute supply contract value.
 *
 * Compares contract price to expected spot price to determine
 * the economic value (or cost) of a supply agreement.
 *
 * @return Net present value of contract vs. spot.
 */
double supply_contract_valuation(const SupplyContract *contract,
                                 const PriceForecast *spot_forecast,
                                 double discount_rate);

/**
 * @brief Compute product slate value (weighted average price).
 *
 * @return Weighted average product value [$/unit].
 */
double product_slate_value(const ProductSlate *slate);

/**
 * @brief Print production cost breakdown.
 */
void production_cost_print(const ProductionCost *cost);

/**
 * @brief Print production margin analysis.
 */
void production_margin_print(const ProductionMargin *margin);

/**
 * @brief Print refinery economics summary.
 */
void refinery_economics_print(const RefineryMargin *margin);

#ifdef __cplusplus
}
#endif

#endif /* PRODUCTION_ECONOMICS_H */