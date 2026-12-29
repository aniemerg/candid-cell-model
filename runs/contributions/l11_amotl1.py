"""Hold total initial AMOTL1 fixed, vary active alpha2 AMPK and
compare ZO-2 co-entry and PDLIM7 capture. Count both held states in
YAP and AMOTL1 totals. Marked free and bound each hold one phosphate.
Protection affects scaffold lifetime alone, keeping affinity fixed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pdlim7 import yap
from runs.contributions.l05_gamma1 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionStability(Component):
    source = (
        "OmniPath P54646-Q8IY63 PMID 25373897 AMPK phosphorylation "
        "of S793 stabilizes AMOTL1. Select the alpha2-beta2-gamma1 "
        "trimer without assigning isoform specificity. doi:10.1038/"
        "onc.2011.216 AMOTL1 binding opposes ZO-2-assisted YAP entry. "
        "Assume mutually exclusive capture and protection while bound. "
        "Borrow ZO-2 encounter and 2 T residence. Unit kinase rate, "
        "5 T effective phosphatase delay and 2/T access are illustrative. "
        "Assume only unmarked scaffold turns over on this short pulse. "
        "No hepatocyte PRKAA2 total to active trimer conversion."
    )
    kinase: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    stable: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(basal, capacity=limit * basal, grant=proportional)
    choice = share(marked, capacity=limit * marked, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.2 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * basal * atp,
                 per_cycle=[move(1, basal, marked), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=removal * marked, per_cycle=[move(1, marked, basal), form(1, pi)])
    bind = cycle(rate=binding * basal * cargo, per_cycle=[move(1, basal, bound), spend(1, cargo)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, basal), form(1, cargo)])
    retain = cycle(rate=binding * marked * cargo,
                   per_cycle=[move(1, marked, stable), spend(1, cargo)])
    detach = cycle(rate=release * stable, per_cycle=[move(1, stable, marked), form(1, cargo)])


basal, marked, bound, stable = (
    cell.stock(cytosol, name, U) for name in (
        "available_amotl1", "amotl1_ps793", "amotl1_yap", "amotl1_ps793_yap",
    )
)
parts: tuple[Component, ...] = (
    JunctionStability(kinase=active, basal=basal, marked=marked, cargo=yap,
                      bound=bound, stable=stable, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(basal, 0 * U / T, source="Optional junctional scaffold pulse."),
    degradation(basal, 0.1 / T, source="Assume 10 T free lifetime, five YAP residences."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (basal, marked, bound, stable)}
