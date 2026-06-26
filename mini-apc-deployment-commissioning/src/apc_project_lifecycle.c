/**
 * @file apc_project_lifecycle.c
 * @brief Implementation: APC Project Lifecycle State Machine
 *
 * Implements the stage-gate methodology for APC project management.
 * Each function implements an independent knowledge point per SKILL.md §1.2.
 */

#include "apc_project_lifecycle.h"
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* ==========================================================================
 * L3: Phase Management — State Machine Implementation
 * ========================================================================== */

/**
 * Knowledge: APC project initialization follows the stage-gate
 * methodology. The state machine is initialized to FEASIBILITY phase
 * with all gates configured for the full lifecycle.
 *
 * Each gate transition has a defined name, acceptance criteria,
 * and stakeholder requirements per ISA-106 guidelines.
 */
static const char *gate_names[] = {
    "Gate 1: Feasibility → FEED",
    "Gate 2: FEED → Detailed Design",
    "Gate 3: Detailed Design → Pre-Test",
    "Gate 4: Pre-Test → Step Test",
    "Gate 5: Step Test → Model ID",
    "Gate 6: Model ID → Controller Build",
    "Gate 7: Controller Build → Commissioning",
    "Gate 8: Commissioning → Performance Test",
    "Gate 9: Performance Test → Operation",
    "Gate 10: Operation → Sustainment",
    "Gate 11: Sustainment → Retirement"
};

int apc_project_init(ApcProject *proj, const char *name, double budget_k)
{
    if (!proj || !name) return -1;

    memset(proj, 0, sizeof(ApcProject));

    /* Initialize state machine */
    proj->current_phase    = APC_PHASE_FEASIBILITY;
    proj->previous_phase   = APC_PHASE_FEASIBILITY;
    proj->phase_start_day  = 0;
    proj->phase_planned_days = APC_FEASIBILITY_DAYS;
    proj->project_total_days = 0;

    /* Configure gate reviews for all phase transitions */
    proj->gate_count = APC_PHASE_COUNT - 1;
    for (uint8_t i = 0; i < proj->gate_count; i++) {
        proj->gates[i].source_phase       = (ApcPhase)i;
        proj->gates[i].target_phase       = (ApcPhase)(i + 1);
        proj->gates[i].gate_name          = gate_names[i];
        proj->gates[i].technical_complete = false;
        proj->gates[i].resource_available = false;
        proj->gates[i].risk_acceptable    = false;
        proj->gates[i].stakeholder_signoff= false;
        proj->gates[i].decision           = APC_GATE_HOLD;
        proj->gates[i].conditions[0]      = '\0';
    }

    /* Default resource profile per industry benchmarks */
    proj->resource_count = APC_ROLE_COUNT;
    double default_alloc[APC_ROLE_COUNT] = {
        APC_RES_PM_ALLOC_PCT, APC_RES_PROCESS_ALLOC,
        APC_RES_CONTROL_ALLOC, APC_RES_OPERATOR_ALLOC,
        APC_RES_DCS_ALLOC, 5.0, 10.0, APC_RES_APC_ALLOC
    };
    double default_rates[APC_ROLE_COUNT] = {
        150.0, 120.0, 130.0, 80.0, 100.0, 160.0, 90.0, 140.0
    };
    for (uint8_t i = 0; i < APC_ROLE_COUNT; i++) {
        proj->resources[i].role          = (ApcRole)i;
        proj->resources[i].headcount     = 1;
        proj->resources[i].allocation_pct= default_alloc[i];
        proj->resources[i].cost_per_hour = default_rates[i];
        proj->resources[i].confirmed     = false;
    }

    /* Financial defaults */
    proj->budget_total_k      = budget_k;
    proj->cost_to_date_k      = 0.0;
    proj->estimated_benefit_k = 0.0;
    proj->npv_k               = -budget_k;  /* Initial NPV = -CAPEX */
    proj->irr_pct             = 0.0;
    proj->payback_months      = 0.0;
    proj->spi                 = 1.0;
    proj->cpi                 = 1.0;

    /* Identifiers */
    strncpy(proj->project_name, name, 63);
    proj->project_name[63] = '\0';
    proj->unit_name[0]  = '\0';
    proj->site_name[0]  = '\0';
    proj->project_id    = 0;

    return (int)proj->gate_count;
}

ApcGateDecision apc_gate_review(ApcProject *proj)
{
    if (!proj) return APC_GATE_KILL;

    /* Find the gate for the current phase transition */
    ApcGateReview *gate = NULL;
    for (uint8_t i = 0; i < proj->gate_count; i++) {
        if (proj->gates[i].source_phase == proj->current_phase) {
            gate = &proj->gates[i];
            break;
        }
    }

    if (!gate) return APC_GATE_KILL;  /* No gate found = project complete */

    /* Gate review logic: check all four criteria */
    if (gate->technical_complete && gate->resource_available &&
        gate->risk_acceptable && gate->stakeholder_signoff) {
        gate->decision = APC_GATE_GO;
    } else if (gate->technical_complete && gate->resource_available) {
        /* Missing stakeholder signoff or risk concern = conditional */
        gate->decision = APC_GATE_CONDITIONAL;
        if (!gate->risk_acceptable) {
            snprintf(gate->conditions, 256,
                     "Risk level requires management attention before proceeding");
        }
    } else if (!gate->technical_complete && gate->resource_available) {
        gate->decision = APC_GATE_RECYCLE;
    } else if (!gate->resource_available) {
        gate->decision = APC_GATE_HOLD;
    }

    return gate->decision;
}

ApcPhase apc_project_advance(ApcProject *proj)
{
    if (!proj) return APC_PHASE_COUNT;

    ApcGateDecision decision = apc_gate_review(proj);
    if (decision != APC_GATE_GO && decision != APC_GATE_CONDITIONAL) {
        return proj->current_phase;  /* Cannot advance */
    }

    /* Record phase transition */
    proj->previous_phase = proj->current_phase;
    proj->project_total_days += proj->phase_planned_days;

    /* Advance to next phase */
    ApcPhase next = (ApcPhase)(proj->current_phase + 1);
    if (next >= APC_PHASE_COUNT) {
        return proj->current_phase;  /* Already at final phase */
    }
    proj->current_phase = next;
    proj->phase_start_day = proj->project_total_days;

    /* Set standard planned duration for the new phase */
    static const uint32_t phase_days[APC_PHASE_COUNT] = {
        APC_FEASIBILITY_DAYS, APC_FEED_DAYS,
        APC_DETAILED_DESIGN_DAYS, APC_PRE_TEST_DAYS,
        APC_STEP_TEST_DAYS, APC_MODEL_ID_DAYS,
        APC_CONTROLLER_BUILD_DAYS, APC_COMMISSIONING_DAYS,
        APC_PERFORMANCE_TEST_DAYS, APC_OPERATION_DAYS,
        APC_OPERATION_DAYS / 4, 0   /* Sustainment ~25% of operation, Retirement */
    };
    proj->phase_planned_days = phase_days[next];

    return proj->current_phase;
}

ApcPhase apc_project_rollback(ApcProject *proj)
{
    if (!proj) return APC_PHASE_COUNT;

    if (proj->current_phase <= APC_PHASE_FEASIBILITY) {
        return proj->current_phase;  /* Cannot roll back further */
    }

    proj->current_phase = proj->previous_phase;
    return proj->current_phase;
}

/* ==========================================================================
 * L2: Resource Management — Cost Calculation
 * ========================================================================== */

double apc_phase_labor_cost(const ApcProject *proj)
{
    if (!proj) return 0.0;

    double total = 0.0;
    for (uint8_t i = 0; i < proj->resource_count; i++) {
        const ApcResource *r = &proj->resources[i];
        if (!r->confirmed) continue;

        /* Cost = headcount × allocation% × hourly_rate × 8 hrs/day × planned_days */
        double daily_hours = 8.0;
        double cost = r->headcount
                    * (r->allocation_pct / 100.0)
                    * r->cost_per_hour
                    * daily_hours
                    * (double)proj->phase_planned_days;
        total += cost;
    }

    /* Return in k$ (divide by 1000) */
    return total / 1000.0;
}

/* ==========================================================================
 * L2: Risk Management — Risk Register
 * ========================================================================== */

int apc_risk_add(ApcProject *proj, ApcRiskCategory category,
                  ApcRiskLevel severity, ApcRiskLevel likelihood,
                  double impact_cost, const char *desc,
                  const char *mitigation, ApcRole owner)
{
    if (!proj || !desc || !mitigation) return -1;
    if (proj->risk_count >= 32) return -1;  /* Register full */

    ApcRiskEntry *entry = &proj->risks[proj->risk_count];
    entry->category    = category;
    entry->severity    = severity;
    entry->likelihood  = likelihood;
    entry->impact_cost = impact_cost;
    entry->description = desc;
    entry->mitigation  = mitigation;
    entry->owner       = owner;

    proj->risk_count++;
    return (int)(proj->risk_count - 1);
}

double apc_risk_exposure(const ApcProject *proj)
{
    if (!proj) return 0.0;

    double score = 0.0;
    for (uint8_t i = 0; i < proj->risk_count; i++) {
        /* Risk score = severity × likelihood × impact_cost */
        /* severity: 1-4, likelihood: 1-4 */
        double sev = (double)(proj->risks[i].severity + 1);
        double lik = (double)(proj->risks[i].likelihood + 1);
        score += sev * lik * proj->risks[i].impact_cost;
    }
    return score;
}

int apc_risk_count_at_level(const ApcProject *proj, ApcRiskLevel threshold)
{
    if (!proj) return 0;

    int count = 0;
    for (uint8_t i = 0; i < proj->risk_count; i++) {
        if (proj->risks[i].severity >= threshold) {
            count++;
        }
    }
    return count;
}

/* ==========================================================================
 * L3: Financial Analysis — NPV, Payback, EVM
 * ========================================================================== */

double apc_project_npv(const ApcProject *proj, double discount_pct,
                        int project_life_years)
{
    if (!proj || project_life_years < 1) return 0.0;

    double r = discount_pct / 100.0;
    double npv = -proj->budget_total_k;  /* Initial investment */

    /* Benefit ramp-up: year 1 = 50%, year 2 = 90%, year 3+ = 100% */
    for (int t = 1; t <= project_life_years; t++) {
        double utilization;
        if (t == 1)      utilization = 0.50;
        else if (t == 2) utilization = 0.90;
        else             utilization = 1.00;

        /* Annual operating cost ~10% of capex */
        double annual_opex = proj->budget_total_k * 0.10;
        double annual_benefit = proj->estimated_benefit_k * utilization;
        double cash_flow = annual_benefit - annual_opex;

        npv += cash_flow / pow(1.0 + r, (double)t);
    }

    return npv;
}

double apc_payback_months(const ApcProject *proj)
{
    if (!proj) return 0.0;

    double annual_opex = proj->budget_total_k * 0.10;
    double net_annual = proj->estimated_benefit_k - annual_opex;

    if (net_annual <= 0.0) {
        return INFINITY;  /* Never pays back */
    }

    return (proj->budget_total_k / net_annual) * 12.0;
}

void apc_evm_update(ApcProject *proj, double planned_value_pct,
                     double earned_value_pct)
{
    if (!proj) return;

    /* PV = planned % × budget */
    double pv = (planned_value_pct / 100.0) * proj->budget_total_k;
    double ev = (earned_value_pct  / 100.0) * proj->budget_total_k;
    double ac = proj->cost_to_date_k;

    /* SPI = EV / PV */
    proj->spi = (pv > 0.0) ? (ev / pv) : 1.0;

    /* CPI = EV / AC */
    proj->cpi = (ac > 0.0) ? (ev / ac) : 1.0;
}

/* ==========================================================================
 * L4: ISA-106 Procedure Automation Mapping
 * ========================================================================== */

const char *apc_isa106_map_phase(ApcPhase phase)
{
    /* ISA-106 defines procedural states for continuous processes.
     * This mapping aligns APC project phases with ISA-106 states
     * for integration with procedure automation systems. */
    static const char *isa106_states[APC_PHASE_COUNT] = {
        "Idle",          /* FEASIBILITY — no plant activity */
        "Idle",          /* FEED — design only */
        "Idle",          /* DETAILED_DESIGN — design only */
        "Running",       /* PRE_TEST — data collection begins */
        "Running",       /* STEP_TEST — active plant testing */
        "Holding",       /* MODEL_ID — offline analysis */
        "Holding",       /* CONTROLLER_BUILD — offline configuration */
        "Running",       /* COMMISSIONING — active plant activity */
        "Running",       /* PERFORMANCE_TEST — monitoring active control */
        "Complete",      /* OPERATION — normal running */
        "Running",       /* SUSTAINMENT — ongoing monitoring */
        "Stopping"       /* RETIREMENT — decommissioning */
    };

    if (phase < APC_PHASE_COUNT) {
        return isa106_states[phase];
    }
    return "Unknown";
}

bool apc_isa106_compliant(const ApcProject *proj)
{
    if (!proj) return false;

    /* ISA-106 compliance requires:
     * 1. Phase transitions are gated (stage-gate review process)
     * 2. Each phase has defined entry/exit criteria
     * 3. Operating phases have continuous monitoring
     * 4. Emergency procedures are defined
     *
     * Check that all phases have gates configured and that
     * active phases (STEP_TEST, COMMISSIONING, OPERATION) have
     * monitoring in place.
     */
    if (proj->gate_count < (APC_PHASE_COUNT - 1)) {
        return false;  /* Missing gate definitions */
    }

    /* Active phases must have risk assessment */
    if (proj->current_phase >= APC_PHASE_PRE_TEST &&
        proj->current_phase <= APC_PHASE_PERFORMANCE_TEST) {
        if (proj->risk_count == 0) {
            return false;  /* No risk assessment for active phase */
        }
    }

    return true;
}
