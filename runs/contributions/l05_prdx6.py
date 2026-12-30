"""P30041 RHEA:62632, PMIDs 10893423 and 9497358. Select the
cytosolic peroxide reduction branch. PMID 16401067 supports a
PRDX6-GST pi complex. Model a transient encounter with GSH-loaded
GSTP1 by effective mass action, then release glutathionylated PRDX6
for a second thiol transfer. Assume rapid GSTP1 monomer exchange.
Water and protons buffered. Exclude lysosomal phospholipase activity.

Compare cytosolic GSR demand at fixed peroxide with varied GSTP1.
Each completed cycle removes one H2O2, oxidizes two GSH to one GSSG
and restores PRDX6. Count one glutathione in each mixed disulfide.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l06_gsr import gsh, gssg
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeroxideCycle(Component):
    source = "Assume 1 T per step at unit reactants, short exposure and protected redox intermediates."
    active: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    sulfenic: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    reduction = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(rate=oxidation * active * peroxide,
                    per_cycle=[move(1, active, sulfenic), spend(1, peroxide)], publish_extent=True)
    couple = cycle(rate=exchange * transferase * sulfenic * thiol,
                   per_cycle=[move(1, sulfenic, mixed), spend(1, thiol)])
    recover = cycle(rate=reduction * mixed * thiol,
                    per_cycle=[move(1, mixed, active), spend(1, thiol), form(1, disulfide)], publish_extent=True)


active, sulfenic, mixed, gst = states = tuple(
    cell.stock(cytosol, name, U) for name in ("reduced_prdx6", "prdx6_soh", "prdx6_ssg", "available_gstp1")
)
parts: tuple[Component, ...] = (
    PeroxideCycle(active=active, peroxide=cytosolic, sulfenic=sulfenic, transferase=gst,
                  mixed=mixed, thiol=gsh, disulfide=gssg),
    Access(pool=active).named("reduced_prdx6_access"),
    *(synthesis(s, 0 * U / T, source="Optional cytosolic cohort.") for s in (active, gst)),
    *(degradation(s, 0.05 / T, source="Assume 20 T lifetime. Hepatocyte PRDX6 393 and 466 h "
                  "(PMID 29449567) lack hours/T or redox resolution.") for s in (active, gst)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# GSTP1 (UniProt P09211, RHEA:16437) supplies the cytosol pool read by PeroxideCycle.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "GSTP1", gst, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
