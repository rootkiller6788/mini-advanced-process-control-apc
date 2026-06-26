/**
 * @file apc_project_lifecycle.h
 * @brief APC Project Lifecycle — Stage-Gate Methodology for Industrial APC Deployment
 *
 * Knowledge Coverage:
 *   L1 Definitions:    APC project phases, gate reviews, resource roles, risk levels
 *   L2 Core Concepts:  Stage-gate methodology for process control projects
 *   L3 Engineering:    State machine for project phase transitions, resource tracking
 *   L4 Standards:      ISA-106 Procedure Automation for Continuous Processes
 *   L6 Canonical:      Refinery APC project lifecycle template
 *
 * Curriculum Mapping:
 *   MIT 2.171 Digital Control Systems — project-based control implementation
 *   Stanford ENGR205 Process Control — industrial control project management
 *   ISA-106 — Procedure Automation for Continuous Process Operations
 *
 * Reference:
 *   Brisk, M.L. (2005) "Process Control: Engineering a Project From Conception
 *   to Commissioning", Hydrocarbon Processing.
 *
 * All functions implement independent knowledge points. No filler.
 */

#ifndef APC_PROJECT_LIFECYCLE_H
#define APC_PROJECT_LIFECYCLE_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

/* ==========================================================================
 * L1: Core Type Definitions — APC Project Lifecycle
 * ========================================================================== */

/** APC project phase enumeration.
 *  Follows industry-standard stage-gate methodology adapted for
 *  advanced process control projects in continuous process industries.
 *
 *  Knowledge: ISA-106 defines procedure models for continuous processes.
 *  APC projects map onto ISA-106 procedural model with additional phases
 *  for model identification and controller configuration.
 */
typedef enum {
    APC_PHASE_FEASIBILITY         = 0,
    APC_PHASE_FEED                = 1,
    APC_PHASE_DETAILED_DESIGN     = 2,
    APC_PHASE_PRE_TEST            = 3,
    APC_PHASE_STEP_TEST           = 4,
    APC_PHASE_MODEL_ID            = 5,
    APC_PHASE_CONTROLLER_BUILD    = 6,
    APC_PHASE_COMMISSIONING       = 7,
    APC_PHASE_PERFORMANCE_TEST    = 8,
    APC_PHASE_OPERATION           = 9,
    APC_PHASE_SUSTAINMENT         = 10,
    APC_PHASE_RETIREMENT          = 11,
    APC_PHASE_COUNT               = 12
} ApcPhase;

/** Gate review decision type. */
typedef enum {
    APC_GATE_GO          = 0,
    APC_GATE_CONDITIONAL = 1,
    APC_GATE_RECYCLE     = 2,
    APC_GATE_HOLD        = 3,
    APC_GATE_KILL        = 4
} ApcGateDecision;

/** Department/discipline role in APC project. */
typedef enum {
    APC_ROLE_PROJECT_MANAGER    = 0,
    APC_ROLE_PROCESS_ENGINEER   = 1,
    APC_ROLE_CONTROL_ENGINEER   = 2,
    APC_ROLE_OPERATOR           = 3,
    APC_ROLE_DCS_TECHNICIAN     = 4,
    APC_ROLE_PRODUCTION_MANAGER = 5,
    APC_ROLE_INSTRUMENT_TECH    = 6,
    APC_ROLE_APC_ENGINEER       = 7,
    APC_ROLE_COUNT              = 8
} ApcRole;

/** Risk severity levels for project risk register. */
typedef enum {
    APC_RISK_LOW      = 0,
    APC_RISK_MEDIUM   = 1,
    APC_RISK_HIGH     = 2,
    APC_RISK_CRITICAL = 3
} ApcRiskLevel;

/** Risk category classification. */
typedef enum {
    APC_RISK_CAT_TECHNICAL    = 0,
    APC_RISK_CAT_OPERATIONAL  = 1,
    APC_RISK_CAT_SCHEDULE     = 2,
    APC_RISK_CAT_FINANCIAL    = 3,
    APC_RISK_CAT_SAFETY       = 4,
    APC_RISK_CAT_COUNT        = 5
} ApcRiskCategory;

/* ==========================================================================
 * L2: Core Structures — Project Entities
 * ========================================================================== */

/** Gate review criteria for a single phase transition.
 *
 *  Knowledge: Stage-gate methodology (Cooper, 1990) adapted for APC.
 *  Each gate evaluates technical readiness, resource availability,
 *  risk assessment, and stakeholder alignment before proceeding.
 */
typedef struct {
    ApcPhase        source_phase;
    ApcPhase        target_phase;
    const char     *gate_name;
    bool            technical_complete;
    bool            resource_available;
    bool            risk_acceptable;
    bool            stakeholder_signoff;
    ApcGateDecision decision;
    char            conditions[256];
} ApcGateReview;

/** Risk register entry. */
typedef struct {
    ApcRiskCategory category;
    ApcRiskLevel    severity;
    ApcRiskLevel    likelihood;
    double          impact_cost;
    const char     *description;
    const char     *mitigation;
    ApcRole         owner;
} ApcRiskEntry;

/** Resource assignment. */
typedef struct {
    ApcRole  role;
    int      headcount;
    double   allocation_pct;
    double   cost_per_hour;
    bool     confirmed;
} ApcResource;

/* ==========================================================================
 * L3: Engineering Structures — Project State Machine
 * ========================================================================== */

/** APC Project — complete lifecycle state machine.
 *
 *  Knowledge: This struct encodes the full ISA-106 aligned APC project
 *  state machine. Phase transitions follow a defined gate review process.
 *  Duration tracking enables earned-value analysis and schedule variance
 *  computation.
 */
typedef struct {
    ApcPhase     current_phase;
    ApcPhase     previous_phase;
    uint32_t     phase_start_day;
    uint32_t     phase_planned_days;
    uint32_t     project_total_days;

    ApcGateReview gates[APC_PHASE_COUNT - 1];
    uint8_t       gate_count;

    ApcResource   resources[APC_ROLE_COUNT];
    uint8_t       resource_count;

    ApcRiskEntry  risks[32];
    uint8_t       risk_count;

    double        budget_total_k;
    double        cost_to_date_k;
    double        estimated_benefit_k;
    double        npv_k;
    double        irr_pct;
    double        payback_months;

    double        spi;
    double        cpi;

    char          project_name[64];
    char          unit_name[32];
    char          site_name[32];
    uint32_t      project_id;
} ApcProject;

/* ==========================================================================
 * L4: Engineering Parameters — Project Templates
 * ========================================================================== */

#define APC_FEASIBILITY_DAYS      30
#define APC_FEED_DAYS             45
#define APC_DETAILED_DESIGN_DAYS  60
#define APC_PRE_TEST_DAYS         30
#define APC_STEP_TEST_DAYS        21
#define APC_MODEL_ID_DAYS         45
#define APC_CONTROLLER_BUILD_DAYS 60
#define APC_COMMISSIONING_DAYS    30
#define APC_PERFORMANCE_TEST_DAYS 60
#define APC_OPERATION_DAYS        2555

#define APC_GATE_R2_MIN          0.70
#define APC_GATE_RMSE_MAX_PCT    5.0
#define APC_GATE_FIR_LIMIT_PCT   3.0

#define APC_RES_PM_ALLOC_PCT     25.0
#define APC_RES_PROCESS_ALLOC    35.0
#define APC_RES_CONTROL_ALLOC    40.0
#define APC_RES_APC_ALLOC        75.0
#define APC_RES_OPERATOR_ALLOC   10.0
#define APC_RES_DCS_ALLOC        15.0

/* ==========================================================================
 * L3: Core Operations — Phase Management API
 * ========================================================================== */

int apc_project_init(ApcProject *proj, const char *name, double budget_k);
ApcGateDecision apc_gate_review(ApcProject *proj);
ApcPhase apc_project_advance(ApcProject *proj);
ApcPhase apc_project_rollback(ApcProject *proj);
double apc_phase_labor_cost(const ApcProject *proj);

int apc_risk_add(ApcProject *proj, ApcRiskCategory category,
                  ApcRiskLevel severity, ApcRiskLevel likelihood,
                  double impact_cost, const char *desc,
                  const char *mitigation, ApcRole owner);
double apc_risk_exposure(const ApcProject *proj);
int apc_risk_count_at_level(const ApcProject *proj, ApcRiskLevel threshold);

double apc_project_npv(const ApcProject *proj, double discount_pct,
                        int project_life_years);
double apc_payback_months(const ApcProject *proj);
void apc_evm_update(ApcProject *proj, double planned_value_pct,
                     double earned_value_pct);

const char *apc_isa106_map_phase(ApcPhase phase);
bool apc_isa106_compliant(const ApcProject *proj);

#endif /* APC_PROJECT_LIFECYCLE_H */
