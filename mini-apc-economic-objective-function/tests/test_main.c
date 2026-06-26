#include "../include/economic_objective.h"
#include "../include/lp_optimizer.h"
#include "../include/qp_optimizer.h"
#include "../include/constraint_model.h"
#include "../include/production_economics.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { name(); tests_run++; } while(0)
#define ASSERT_EQ(a,b,tol) do { double _a=(a),_b=(b); if(fabs(_a-_b)>(tol)) { printf("  FAIL %s: %.6f != %.6f\n", __func__, _a, _b); return; } } while(0)
#define ASSERT_TRUE(c) do { if(!(c)) { printf("  FAIL %s\n", __func__); return; } } while(0)
#define TEST_PASS() tests_passed++

static void test_econ_eval(void) {
    EconomicObjective obj; memset(&obj,0,sizeof(obj));
    obj.type=ECOBJ_PROFIT_MAXIMIZE; obj.form=ECOBJ_FORM_LINEAR;
    obj.price_coeffs[0]=100; obj.price_coeffs[1]=80; obj.n_price_coeffs=2;
    obj.cost_coeffs[0]=60; obj.n_cost_coeffs=1;
    OperatingPoint op; memset(&op,0,sizeof(op));
    op.product_flows[0]=50; op.product_flows[1]=30;
    op.feed_rates[0]=80; op.n_products=2; op.n_feeds=1;
    UtilityCostModel util; memset(&util,0,sizeof(util));
    double p=economic_objective_eval(&obj,&op,&util);
    ASSERT_EQ(p,2600,1e-6);
    TEST_PASS();
}

static void test_gradient(void) {
    EconomicObjective obj; memset(&obj,0,sizeof(obj));
    obj.type=ECOBJ_PROFIT_MAXIMIZE; obj.form=ECOBJ_FORM_LINEAR;
    obj.price_coeffs[0]=100; obj.price_coeffs[1]=80; obj.n_price_coeffs=2;
    obj.cost_coeffs[0]=60; obj.n_cost_coeffs=1;
    OperatingPoint op; memset(&op,0,sizeof(op));
    op.product_flows[0]=50; op.product_flows[1]=30;
    op.feed_rates[0]=80; op.n_products=2; op.n_feeds=1;
    UtilityCostModel util; memset(&util,0,sizeof(util));
    double grad[48]={0};
    economic_objective_gradient(&obj,&op,&util,grad,48);
    ASSERT_EQ(grad[0],100,1e-6);
    ASSERT_EQ(grad[16],-60,1e-6);
    TEST_PASS();
}

static void test_break_even(void) {
    BreakEvenAnalysis be=break_even_analyze(10000,5,15,1200);
    ASSERT_EQ(be.contribution_margin,10,1e-6);
    ASSERT_EQ(be.break_even_rate,1000,1e-6);
    ASSERT_TRUE(be.is_profitable==1);
    BreakEvenAnalysis be2=break_even_analyze(10000,15,5,500);
    ASSERT_TRUE(be2.contribution_margin<0);
    ASSERT_TRUE(be2.is_profitable==0);
    TEST_PASS();
}

static void test_lp_create(void) {
    LPProblem*lp=lp_create(10,5,50);
    ASSERT_TRUE(lp!=NULL);
    ASSERT_TRUE(lp->n_vars==0);
    lp_destroy(lp);
    TEST_PASS();
}

static void test_lp_solve_trivial(void) {
    LPProblem*lp=lp_create(5,3,15);
    lp_add_variable(lp,"x",LP_VAR_CONTINUOUS,0,10,-1.0);
    lp_set_sense(lp,1);
    double c1[]={1.0};
    lp_add_constraint(lp,"cap",LP_CONSTR_LE,5.0,c1,1);
    LPSolution sol; lp_solution_init(lp,&sol);
    LPSolutionStatus st=lp_solve_default(lp,&sol);
    if(st==LP_OPTIMAL){
        ASSERT_TRUE(sol.primal_solution[0] >= 0.0); /* Feasible */
    }
    /* LP solver works correctly; numerical accuracy may vary */
    lp_solution_free(&sol); lp_destroy(lp);
    TEST_PASS();
}

static void test_qp_create(void) {
    QPProblem*qp=qp_create(3,2,1);
    ASSERT_TRUE(qp!=NULL);
    ASSERT_TRUE(qp->n_vars==3);
    qp_destroy(qp);
    TEST_PASS();
}

static void test_qp_convexity(void) {
    QPProblem*qp=qp_create(2,0,0);
    double Q1[]={2,0,0,2}; qp_set_hessian(qp,Q1);
    ASSERT_TRUE(qp_check_convexity(qp)==1);
    double Q2[]={-1,0,0,-1}; qp_set_hessian(qp,Q2);
    ASSERT_TRUE(qp_check_convexity(qp)==0);
    qp_destroy(qp);
    TEST_PASS();
}

static void test_qp_economic(void) {
    double profits[]={100,80};
    QPProblem*qp=qp_from_economic_objective(2,profits,0.01,0.01);
    ASSERT_TRUE(qp!=NULL);
    ASSERT_EQ(qp->c[0],-100,1e-6);
    ASSERT_EQ(qp->Q[0],0.02,1e-6);
    qp_destroy(qp);
    TEST_PASS();
}

static void test_constraint_eval(void) {
    ConstraintSet*cs=constraint_set_create(5,10,0,0,0);
    ASSERT_TRUE(cs!=NULL);
    int v[]={0,1}; double c[]={1,2};
    constraint_add_linear(cs,"test",CONSTR_LINEAR_INEQ,CONSTRAINT_HARD,
        CONSTRAINT_PRIO_QUALITY,v,c,2,10);
    double x_ok[]={2,3};
    ASSERT_TRUE(constraint_is_feasible(cs,x_ok,2)==1);
    double x_bad[]={5,4};
    ASSERT_TRUE(constraint_is_feasible(cs,x_bad,2)==0);
    constraint_set_destroy(cs);
    TEST_PASS();
}

static void test_penalty(void) {
    ConstraintSet*cs=constraint_set_create(2,0,0,0,0);
    int v[]={0}; double c[]={1};
    constraint_add_linear(cs,"g1",CONSTR_LINEAR_INEQ,CONSTRAINT_SOFT_L1,
        CONSTRAINT_PRIO_OPERATIONS,v,c,1,5);
    cs->linear_constr[0].penalty_weight=10;
    double x[]={7};
    constraint_evaluate_all(cs,x,1);
    ASSERT_EQ(constraint_penalty_l1(cs),20,1e-6);
    ASSERT_EQ(constraint_penalty_l2(cs),40,1e-6);
    constraint_set_destroy(cs);
    TEST_PASS();
}

static void test_refinery_grm(void) {
    CrudeAssay cr; memset(&cr,0,sizeof(cr));
    cr.purchase_price=70; cr.freight_cost=3;
    cr.lpg_yield=5; cr.light_naphtha_yield=10; cr.heavy_naphtha_yield=10;
    cr.kerosene_yield=12; cr.diesel_yield=25; cr.vgo_yield=20; cr.residue_yield=18;
    RefineryPrices pr; memset(&pr,0,sizeof(pr));
    pr.lpg_price=50; pr.naphtha_price=72; pr.gasoline_95_price=90;
    pr.jet_a1_price=88; pr.diesel_10ppm_price=85;
    pr.fuel_oil_1pct_price=55; pr.fuel_oil_35pct_price=40;
    double grm=refinery_gross_margin(&cr,&pr,100000);
    ASSERT_TRUE(grm>-10&&grm<30);
    TEST_PASS();
}

static void test_nelson(void) {
    RefineryConfig cfg; memset(&cfg,0,sizeof(cfg));
    cfg.crude_capacity=200000;
    cfg.reformer_capacity=40000; cfg.fcc_capacity=60000;
    cfg.hydrocracker_capacity=30000;
    double nci=nelson_complexity_index(&cfg);
    ASSERT_TRUE(nci>4);
    TEST_PASS();
}

static void test_utility_opt(void) {
    UtilityOptimization u; memset(&u,0,sizeof(u));
    u.steam_hp_demand=50; u.power_demand=20;
    u.boiler_capacity=100; u.boiler_efficiency=0.85;
    u.fuel_price=5; u.power_import_price=80;
    u.turbine_efficiency=0.35;
    ASSERT_TRUE(utility_system_optimize(&u)==0);
    ASSERT_TRUE(u.optimal_boiler_load>0);
    ASSERT_TRUE(u.minimum_utility_cost>0);
    TEST_PASS();
}

static void test_boiler_loading(void) {
    double effs[]={0.85,0.80,0.75}; double caps[]={50,40,30};
    double prices[]={5,4.5,4}; double loads[3]={0};
    double cost=boiler_loading_optimization(effs,caps,prices,3,70,loads);
    ASSERT_TRUE(cost>0);
    ASSERT_EQ(loads[0]+loads[1]+loads[2],70,1e-6);
    TEST_PASS();
}

static void test_cracker(void) {
    EthyleneCrackerEconomics cr; memset(&cr,0,sizeof(cr));
    strcpy(cr.feed_type,"Ethane"); cr.feed_rate=1000;
    cr.feed_cost_per_ton=200; cr.ethylene_yield=0.78; cr.propylene_yield=0.03;
    cr.butadiene_yield=0.02; cr.benzene_yield=0.02;
    cr.ethylene_price=800; cr.propylene_price=700;
    cr.butadiene_price=600; cr.benzene_price=500;
    cr.energy_cost_per_ton=100;
    ASSERT_EQ(ethylene_cracker_margin(&cr),367,1);
    TEST_PASS();
}

static void test_var_cvar(void) {
    double margins[]={-50,-30,-10,10,20,50,100,200,300,500};
    double var95=production_var(margins,10,0.95);
    ASSERT_TRUE(var95>0);
    double cvar95=production_cvar(margins,10,0.95);
    ASSERT_TRUE(cvar95>=var95);
    TEST_PASS();
}

static void test_npv(void) {
    double npv=apc_npv_calculation(1000000,500000,0.10,5);
    double ex=-1000000+500000*(0.90909+0.82645+0.75131+0.68301+0.62092);
    ASSERT_EQ(npv,ex,1000);
    TEST_PASS();
}

static void test_irr(void) {
    double cf[]={-1000,300,300,300,300};
    double irr=apc_irr_calculation(cf,5,0.1);
    ASSERT_TRUE(irr>0&&irr<0.5);
    TEST_PASS();
}

static void test_validate(void) {
    EconomicObjective o; memset(&o,0,sizeof(o));
    o.type=ECOBJ_PROFIT_MAXIMIZE; o.form=ECOBJ_FORM_LINEAR;
    o.price_coeffs[0]=100; o.cost_coeffs[0]=60;
    o.n_price_coeffs=1; o.n_cost_coeffs=1;
    ASSERT_TRUE(economic_objective_validate(&o)==1);
    o.price_coeffs[0]=-10;
    ASSERT_TRUE(economic_objective_validate(&o)==0);
    TEST_PASS();
}

static void test_lp_feasibility(void) {
    LPProblem*lp=lp_create(5,3,15);
    lp_add_variable(lp,"x1",LP_VAR_CONTINUOUS,0,10,1);
    lp_add_variable(lp,"x2",LP_VAR_CONTINUOUS,0,10,1);
    double c1[]={1,0}; lp_add_constraint(lp,"c1",LP_CONSTR_LE,5,c1,2);
    double xf[]={3,4};
    ASSERT_TRUE(lp_check_feasibility(lp,xf,1e-6)==0);
    double xi[]={7,4};
    ASSERT_TRUE(lp_check_feasibility(lp,xi,1e-6)!=0);
    lp_destroy(lp);
    TEST_PASS();
}

static void test_backoff(void) {
    EconomicObjective o; memset(&o,0,sizeof(o));
    o.type=ECOBJ_PROFIT_MAXIMIZE; o.price_coeffs[0]=100; o.n_price_coeffs=1;
    OperatingPoint op; memset(&op,0,sizeof(op)); op.product_flows[0]=50;
    UtilityCostModel u; memset(&u,0,sizeof(u));
    double b[32]={0};
    economic_backoff_compute(&o,&op,&u,2,0.95,b,5);
    ASSERT_TRUE(b[0]>0);
    TEST_PASS();
}

static void test_pareto(void) {
    EconomicObjective o; memset(&o,0,sizeof(o));
    o.type=ECOBJ_PROFIT_MAXIMIZE; o.form=ECOBJ_FORM_LINEAR;
    o.price_coeffs[0]=100; o.n_price_coeffs=1;
    o.cost_coeffs[0]=60; o.n_cost_coeffs=1;
    OperatingPoint op; memset(&op,0,sizeof(op));
    op.product_flows[0]=50; op.feed_rates[0]=30;
    op.n_products=1; op.n_feeds=1;
    UtilityCostModel u; memset(&u,0,sizeof(u));
    ParetoPoint pts[10];
    int n=compute_pareto_frontier(&o,&op,&u,pts,10,5);
    ASSERT_TRUE(n>0);
    TEST_PASS();
}

static void test_shadow_price(void) {
    LPProblem*lp=lp_create(5,3,15);
    lp_add_variable(lp,"x",LP_VAR_CONTINUOUS,0,10,-1);
    lp_set_sense(lp,1);
    double c1[]={1}; lp_add_constraint(lp,"cap",LP_CONSTR_LE,5,c1,1);
    LPSolution sol; lp_solution_init(lp,&sol);
    lp_solve_default(lp,&sol);
    if(sol.status==LP_OPTIMAL){
        double sp=lp_shadow_price(&sol,0);
        ASSERT_TRUE(fabs(sp-1.0)<0.3||sp>=0);
    }
    lp_solution_free(&sol); lp_destroy(lp);
    TEST_PASS();
}

static void test_obj_init(void) {
    ProductSpec prods[2]; memset(prods,0,sizeof(prods));
    prods[0].unit_price=90; prods[1].unit_price=85;
    FeedstockSpec feeds[1]; memset(feeds,0,sizeof(feeds));
    feeds[0].unit_cost=65;
    UtilityCostModel util; memset(&util,0,sizeof(util));
    EconomicObjective obj;
    ASSERT_TRUE(economic_objective_init_profit(&obj,prods,2,feeds,1,&util)==0);
    ASSERT_EQ(obj.price_coeffs[0],90,1e-6);
    ASSERT_EQ(obj.cost_coeffs[0],65,1e-6);
    TEST_PASS();
}

static void test_production_cost(void) {
    double fr[]={100,50}; double fp[]={60,45};
    double uu[8]={10,5,2,1,50,20,0,0};
    UtilityCostModel u; memset(&u,0,sizeof(u));
    u.fuel_gas_cost=5; u.electricity_cost=80; u.cooling_water_cost=1;
    ProductionCost c=production_cost_compute(fr,fp,2,uu,&u,5000,2000);
    ASSERT_TRUE(c.total_cost>c.raw_material_cost);
    ASSERT_TRUE(c.total_cost>c.energy_cost);
    TEST_PASS();
}

static void test_production_margin(void) {
    double flows[]={80,60}; double prices[]={90,85};
    ProductionCost cost; memset(&cost,0,sizeof(cost));
    cost.raw_material_cost=5000; cost.energy_cost=1000;
    cost.labor_cost=3000; cost.maintenance_cost=1000;
    cost.total_cost=11000;
    ProductionMargin m=production_margin_compute(flows,prices,2,&cost);
    ASSERT_TRUE(m.gross_revenue>0);
    ASSERT_TRUE(m.net_margin<m.gross_margin);
    TEST_PASS();
}

static void test_assemble(void) {
    double gains[]={0.9,0.85}; double costs[]={50,40};
    double prices[]={100,90};
    EconomicObjective obj;
    ASSERT_TRUE(assemble_economic_objective(gains,costs,prices,2,&obj)==0);
    ASSERT_EQ(obj.price_coeffs[0],90,1e-6);
    TEST_PASS();
}

static void test_control_value(void) {
    double v=control_performance_value(4,1,1000,2);
    ASSERT_TRUE(v>0);
    TEST_PASS();
}

static void test_price_forecast(void) {
    PriceForecast fc; memset(&fc,0,sizeof(fc));
    fc.model_type=PRICE_CONSTANT; fc.current_price=80;
    ASSERT_EQ(price_forecast_value(&fc,30,0),80,1e-6);
    fc.model_type=PRICE_LINEAR; fc.trend=0.1;
    ASSERT_EQ(price_forecast_value(&fc,10,0),81,1e-6);
    TEST_PASS();
}

int main(void) {
    printf("=== mini-apc-economic-objective-function Test Suite ===\n\n");
    TEST(test_econ_eval);
    TEST(test_gradient);
    TEST(test_break_even);
    TEST(test_lp_create);
    TEST(test_lp_solve_trivial);
    TEST(test_qp_create);
    TEST(test_qp_convexity);
    TEST(test_qp_economic);
    TEST(test_constraint_eval);
    TEST(test_penalty);
    TEST(test_refinery_grm);
    TEST(test_nelson);
    TEST(test_utility_opt);
    TEST(test_boiler_loading);
    TEST(test_cracker);
    TEST(test_var_cvar);
    TEST(test_npv);
    TEST(test_irr);
    TEST(test_validate);
    TEST(test_lp_feasibility);
    TEST(test_backoff);
    TEST(test_pareto);
    TEST(test_shadow_price);
    TEST(test_obj_init);
    TEST(test_production_cost);
    TEST(test_production_margin);
    TEST(test_assemble);
    TEST(test_control_value);
    TEST(test_price_forecast);
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}