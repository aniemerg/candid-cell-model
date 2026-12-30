"""P31948 doi:10.1038/s41586-021-04252-1. Human GR loading
complex contains one HOP, an HSP90 dimer, a client-carrying Hsp70
and a scaffolding Hsp70. Use HSPA8 for both roles. Begin with the
ADP-bound GR complex from DNAJC7, competing with spontaneous exchange.
The downstream l12_dnajc7 pass retains the effective HSP90 ATP cost
and implicit p23 maturation. Keep the reserved response element.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import delivery_sources
from runs.contributions.l12_dnajc7 import early, late, hspa8, empty, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HopReload(Component):
    source = (
        "Assume scaffold HSPA8 hydrolyzes one ATP during assembly. "
        "Both HSPA8 retain ADP until release. Use unit-input 1 T "
        "delivery and 2 T scaffold escape. Treat client transfer as "
        "committed after capture, with 1 T residence."
    )
    hop: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    hsc: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=binding * hop * dimer,
                 per_cycle=[move(1, hop, scaffold), spend(1, dimer)])
    unbind = cycle(rate=escape * scaffold,
                   per_cycle=[move(1, scaffold, hop), form(1, dimer)])
    engage = cycle(rate=capture * scaffold * client * hsc * atp,
                   per_cycle=[move(1, scaffold, loaded), spend(1, client), spend(1, hsc),
                              spend(1, atp), form(1, pi)])
    pass_on = cycle(rate=transfer * loaded,
                    per_cycle=[move(1, loaded, late), form(1, hop), form(2, hsc), form(2, adp)],
                    publish_extent=True)


hop, scaffold, loaded = (
    cell.stock(cytosol, name, U) for name in (
        "available_stip1", "stip1_hsp90aa1_dimer", "stip1_hsp90_two_hspa8_adp_gr",
    )
)
parts: tuple[Component, ...] = (
    HopReload(hop=hop, dimer=empty, scaffold=scaffold, hsc=hspa8, client=early,
              loaded=loaded, late=late, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=early).named("hspa8_gr_access"),
    Access(pool=hop).named("free_stip1_access"),
    Access(pool=scaffold).named("stip1_dimer_access"),
    synthesis(hop, 0 * U / T, source="Optional HOP pulse without liver copy scaling."),
    degradation(hop, 0.05 / T, source="Borrow DNAJC7 free lifetime."),
)
# Compare cortisol capture and CDK4 release at fixed DNAJC7. Count
# two HSP90AA1 per scaffold and loaded, two HSPA8 and ADP per loaded.
start: dict[Stock, Quantity] = {hop: 0 * U, scaffold: 0 * U, loaded: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_stip1 = measured_lifetime("STIP1", hop)
parts = life_stip1.renew(parts)
start.update(life_stip1.start)


# Human STIP1 (UniProtKB P31948, GO:0005829 cytosol, TAS) supplies HopReload.
# Human HOP (STIP1) bridges HSP70 and HSP90 in chaperone assemblies. Consider free cytosolic
# HOP before participation in a loading complex. DOI 10.1038/s41586-021-04252-1.
# Supply one available HOP chain, leaving HSP70 and HSP90 as distinct partners. Assume one
# cytosolic maturation delay before use.
# Supply the lifetime owner's arrival pool. Its renewal still chooses any early loss and
# stabilization.
# Human Protein Atlas hepatocytes, ENSG00000168439, 33.3 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 543/400 T from the UniProt chain length. Select STIP1 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "STIP1", life_stip1.arrival, location="cytosol", route="fold",
    resident=True, residues=543, ncpm=33.3, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
