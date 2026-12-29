"""Track one SF3B1 activation mark on the shared U4-released cohort.

Q9UQ88. Human experiments in PMID 36104565 support N-terminal
threonine phosphorylation of SF3B1 and association with U5 and U6.
Use threonine for this substrate despite the generic serine reaction
in the input. PMID 42034640 supports a CDK11:cyclin L:SAP30BP complex.
Assign activity to a supplied CDK11A-containing nuclear fraction without
distinguishing a paralog preference. The mark is a particle attribute.
U2-associated SF3B1 is implicit within the activation cohort, distinct
from the free SF3b used in DDX42-assisted assembly.

Assume a licensing window after U4 release and before KIN17 capture.
Unresolved ordering within the B to Bact transition is not inferred.
At matched pre-B compare 0.1 vs 1 U enzyme. Follow KIN17 and CWC22
occupancy. Include phosphate on marked SF3B1 until buffered reset
at U5/U6 recovery. Unmarked exits recycle without marker recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_u46 as particles
from runs.contributions.l04_prespliceosome import waiting
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Sf3b1Activation(Component):
    source = (
        "PMID 36104565. Assume one effective phosphate with 2/T transfer "
        "at unit partners to match recovery. Rapid nucleotide exchange. "
        "Each mark departs at the particle recovery hazard."
    )
    kinase: Stock = reads_amount(U)
    cohort: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * kinase * atp * waiting.of(cohort, marked),
        per_cycle=[move(1, atp, adp), form(1, marked)], publish_extent=True,
    )
    reset = cycle(rate=particles.recovery.recovery * marked,
                  per_cycle=[move(1, marked, pi)], publish_extent=True)


active = cell.stock(nucleus, "active_cdk11a_cyclin_l_sap30bp", U)
marked = cell.stock(nucleus, "sf3b1_p_u5_u6", U)
route = Sf3b1Activation(kinase=active, cohort=particles.activated, marked=marked,
                        atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Effective nuclear assembly of active complexes."),
    degradation(active, 0.1 / T, source="Borrow 10 T lifetime of nuclear SNRNP200."),
)
start: dict[Stock, Quantity] = {active: 1 * U, marked: 0 * U}
