"""Supply one additional U8-bound precursor cohort, distinct from the
processome output. Vary DDX51 and follow TEX10 and uL15 demands.
Each delivered rRNA set retains its 28S equivalent and releases one U8.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_processome import remainder
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class U8Displacement(Component):
    source = (
        "Q8N8A6 RHEA:13065. PMC2876670 reports Ddx51-dependent U8 "
        "displacement and 28S end maturation in mouse fibroblasts. "
        "Extrapolate to an optional human nuclear cohort without inferring "
        "direct unwinding. Pool other finishing steps into productive "
        "release, reading one unresolved large-subunit precursor per U8. "
        "Assume one effective ATP per completion, rapid nucleocytosolic "
        "exchange as for NOL9, and one T delay at unit ATP and active "
        "enzyme. Water, spacer fragments and other cofactors implicit."
    )
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    displace = cycle(rate=activity * enzyme * occupied * atp,
                     per_cycle=[move(1, occupied, processed), form(1, released),
                                move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(nucleus, "active_ddx51", U)
occupied = cell.stock(nucleus, "u8_bound_large_rrna_sets", U)
u8 = cell.stock(nucleus, "released_u8_snorna", U)
processing = U8Displacement(enzyme=active, occupied=occupied, released=u8, processed=remainder,
                            atp=atp_c, adp=adp_c, pi=phosphate_c)
# DDX51 (UniProt Q8N8A6, RHEA:13065) supplies the nucleus pool read by U8Displacement.
# Fold the cytosolic chain before nuclear entry. Assume one available site per mature chain,
# with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_ddx51 = measured_lifetime("DDX51", active)
expression_birth = expression_sources.supply(
    "DDX51", life_ddx51.arrival, life_ddx51.input(0.1 * U / T, 0.1 / T),
    source='Assume 1 U steady active nuclear pool.',
    route="nuclear_folding", existing_message=True,
)
loss = life_ddx51.retire(0.1 / T, source="Borrow GTPBP4 lifetime of 10 T.")
parts: tuple[Component, ...] = (processing, *expression_birth.parts, loss)
start: dict[Stock, Quantity] = {active: 1 * U, occupied: 0 * U, u8: 0 * U}
start.update(expression_birth.start)
parts = (*parts, *life_ddx51.acquisition)
start.update(life_ddx51.start)
