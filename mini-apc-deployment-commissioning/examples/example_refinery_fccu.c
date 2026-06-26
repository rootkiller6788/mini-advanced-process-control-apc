/**
 * @file example_refinery_fccu.c
 * @brief Example: Refinery FCCU APC Deployment Lifecycle
 *
 * Demonstrates a complete APC project lifecycle for a Fluid Catalytic
 * Cracking Unit (FCCU) — one of the most common APC applications in
 * refining. Covers:
 *   - Project phase advancement through stage-gate
 *   - Risk register management
 *   - Financial analysis (NPV, payback)
 *   - Cost estimation
 *
 * L6 Canonical Problem: Refinery FCCU APC Deployment
 * L7 Industrial Application: Refinery (Shell/ExxonMobil methodology)
 */

#include "apc_project_lifecycle.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("========================================\n");
    printf("FCCU APC Project Lifecycle Demo\n");
    printf("========================================\n\n");

    /* Initialize project */
    ApcProject proj;
    int gates = apc_project_init(&proj, "FCCU Reactor-Regenerator APC", 750.0);
    printf("Project: %s\n", proj.project_name);
    printf("Budget:  $%.0f k\n", proj.budget_total_k);
    printf("Gates:   %d phase transitions configured\n\n", gates);

    /* Set unit context */
    snprintf(proj.unit_name, 32, "FCCU-001");
    snprintf(proj.site_name, 32, "Rotterdam Refinery");

    /* Add risks */
    apc_risk_add(&proj, APC_RISK_CAT_SAFETY, APC_RISK_CRITICAL,
                  APC_RISK_LOW, 2000.0,
                  "Reactor temperature excursion during step test",
                  "Install independent high-temp trip at +20F margin",
                  APC_ROLE_PROCESS_ENGINEER);

    apc_risk_add(&proj, APC_RISK_CAT_OPERATIONAL, APC_RISK_HIGH,
                  APC_RISK_MEDIUM, 300.0,
                  "Off-spec gasoline during controller commissioning",
                  "Schedule during low-demand period; pre-position blending",
                  APC_ROLE_PRODUCTION_MANAGER);

    apc_risk_add(&proj, APC_RISK_CAT_TECHNICAL, APC_RISK_MEDIUM,
                  APC_RISK_MEDIUM, 150.0,
                  "Model mismatch due to feedstock change",
                  "Collect data across multiple feedstock slates",
                  APC_ROLE_APC_ENGINEER);

    printf("Risk Register:\n");
    printf("  Total risks:    %d\n", proj.risk_count);
    printf("  Critical:       %d\n", apc_risk_count_at_level(&proj, APC_RISK_CRITICAL));
    printf("  High severity:  %d\n", apc_risk_count_at_level(&proj, APC_RISK_HIGH));
    printf("  Risk exposure:  %.0f\n\n", apc_risk_exposure(&proj));

    /* Advance through phases with gate reviews */
    const char *phase_names[] = {
        "FEASIBILITY", "FEED", "DETAILED DESIGN", "PRE-TEST",
        "STEP TEST", "MODEL ID", "CONTROLLER BUILD", "COMMISSIONING",
        "PERFORMANCE TEST", "OPERATION", "SUSTAINMENT", "RETIREMENT"
    };

    printf("Phase Progression:\n");
    printf("  %-20s → Labor Cost (k$)\n", "Phase");
    printf("  %-20s   %s\n", "--------------------", "---------------");

    for (int p = APC_PHASE_FEASIBILITY; p < APC_PHASE_OPERATION; p++) {
        /* Confirm resources for current phase */
        for (uint8_t r = 0; r < proj.resource_count; r++) {
            proj.resources[r].confirmed = true;
        }

        double labor = apc_phase_labor_cost(&proj);
        printf("  %-20s   $%.0f k\n", phase_names[p], labor);

        /* Pass gate review */
        for (uint8_t g = 0; g < proj.gate_count; g++) {
            if (proj.gates[g].source_phase == proj.current_phase) {
                proj.gates[g].technical_complete  = true;
                proj.gates[g].resource_available  = true;
                proj.gates[g].risk_acceptable     = true;
                proj.gates[g].stakeholder_signoff = true;

                ApcGateDecision d = apc_gate_review(&proj);
                printf("    Gate %d decision: %s\n", g + 1,
                       d == APC_GATE_GO ? "GO" :
                       d == APC_GATE_CONDITIONAL ? "CONDITIONAL" : "OTHER");
                break;
            }
        }

        apc_project_advance(&proj);
    }

    /* Financial analysis */
    proj.estimated_benefit_k = 2500.0;  /* $2.5M/yr benefit from FCCU APC */
    double npv = apc_project_npv(&proj, 10.0, 7);
    double payback = apc_payback_months(&proj);

    printf("\nFinancial Summary:\n");
    printf("  Annual benefit:   $%.0f k/yr\n", proj.estimated_benefit_k);
    printf("  NPV (10%%, 7yr):  $%.0f k\n", npv);
    printf("  Payback period:   %.1f months\n", payback);

    /* ISA-106 compliance check */
    printf("\nISA-106 Compliance: %s\n",
           apc_isa106_compliant(&proj) ? "COMPLIANT" : "NON-COMPLIANT");
    printf("  Current phase ISA-106 mapping: %s\n",
           apc_isa106_map_phase(proj.current_phase));

    /* EVM update */
    apc_evm_update(&proj, 65.0, 60.0);
    printf("\nEarned Value:\n");
    printf("  SPI: %.2f  (Schedule Performance Index)\n", proj.spi);
    printf("  CPI: %.2f  (Cost Performance Index)\n", proj.cpi);

    printf("\n========================================\n");
    printf("FCCU APC Project Lifecycle Complete\n");
    printf("========================================\n");

    return 0;
}