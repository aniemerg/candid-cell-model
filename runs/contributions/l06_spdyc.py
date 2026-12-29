"""Q5MJ68 SPDYC (Speedy/Ringo C). A cyclin-unrelated activator that takes free CDK2.

PMID 15611625 (Cheng et al. 2005, Cell Cycle; mammalian cells and
Xenopus oocytes): Speedy/Ringo A and C bind Cdc2 and Cdk2, all three
Speedy/Ringo proteins bind and activate CDKs in vivo, and point
mutations in the conserved Speedy/Ringo box abolish CDK binding.
Speedy/Ringo C is expressed in testis and in tissues that become
polyploid. PMID 20605920 (Mouron et al. 2010, J Cell Sci; human cells):
RINGO C is needed to sustain the spindle-assembly checkpoint and
associates with Aurora B. That mitotic role is not modeled.

Physical interaction, measured: one SPDYC occupies one free CDK2
(l04_cdk2). What follows from occupancy alone is competition. CDK2 on
SPDYC is not available to cyclin E1, E2 or A2, to CDKN3 or to free
kinase turnover.

Change in activity, measured as kinase activation but not for a named
cellular substrate: the SPDYC-CDK2 pair is treated as an active kinase
toward the masked RB pool that cyclin E1-CDK2 already acts on. RB as
its substrate is an assumption, as is the half-scale rate. Set the
activity to zero for the binding-only reading. No statement is made
about inhibitor resistance or activating-loop phosphorylation.

Location: UniProt lists cytoplasm, while the only free CDK2 pool here
is nuclear. The stock is the SPDYC that reaches that pool. Import is
not resolved. CDK1 has no free pool in this cell, so the Cdc2 side is
left out.

Off without SPDYC, which starts at zero. Compare cyclin E1-CDK2
assembly and RB release at matched CDK2 across SPDYC with the pair
activity at zero and at its default. The pair counts one SPDYC and one
CDK2. One ATP per RB event.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_e2f as e, l10_exchange as energy
from runs.contributions.l04_cdk2 import CyclinBinding, cdk2, inactive_rb
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SpeedyBinding(CyclinBinding):
    source = (
        "PMID 15611625, Speedy/Ringo C binding to Cdk2 through the "
        "Speedy/Ringo box. No affinity measured. Borrow the cyclin E1 "
        "1/(U T) association and 0.5/T release so that SPDYC and the "
        "cyclins split free CDK2 by supply alone."
    )


class SpeedyKinase(Component):
    source = (
        "PMID 15611625 for CDK activation in vivo. Substrate and rate "
        "assumed: the l04_cdk2 RB step at half its 1/(U U T) scale, one "
        "ATP per event, enzyme retained. The masked RB policy stays "
        "with l04_cdk2."
    )
    enzyme: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    phosphorylate = cycle(
        rate=activity * enzyme * atp * masked,
        per_cycle=[spend(1, masked), spend(1, atp), form(1, exposed), form(1, refractory), form(1, adp)],
        publish_extent=True,
    )


speedy, pair = states = tuple(cell.stock(nucleus, name, U) for name in ("nuclear_spdyc", "spdyc_cdk2"))
parts: tuple[Component, ...] = (
    SpeedyBinding(kinase=cdk2, cyclin=speedy, active=pair).named("l06_spdyc_cdk2_binding"),
    SpeedyKinase(enzyme=pair, masked=e.masked, exposed=e.active, refractory=inactive_rb,
                 atp=energy.atp_c, adp=energy.adp_c).named("l06_spdyc_cdk2_rb"),
    Access(pool=speedy).named("l06_nuclear_spdyc_access"),
    synthesis(speedy, 0 * U / T, source="Optional SPDYC supply, testis or polyploid tissue. No Translation makes it."),
    degradation(speedy, 0.1 / T, source="Assumed 10 T free lifetime, as for free CDK2. Bound form protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
