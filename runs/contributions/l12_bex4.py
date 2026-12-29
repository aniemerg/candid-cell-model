"""Mol Cell S1097276503000388: human SIRT2 removes tubulin K40ac
using NAD+. PMID 27512957 supports BEX4 association and inhibition
in cells. Use reversible sequestration as a limiting hypothesis.
Restrict to cytosolic SIRT2 outside the l02_sirt2 mitotic nuclear
pulse, with no nuclear NAD consumption or automatic cell-cycle change.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_atat1 import marked
from runs.contributions.l12_krit_tracks import sites
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_nnmt import nicotinamide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TubulinErasure(Component):
    source = (
        "Assume one inhibitory BEX4 per accessible SIRT2, 1 T encounter "
        "at unit partners and 2 T residence. Borrow H4 unit-input "
        "turnover of 0.5/T for accessible lattice sites. Ignore buried "
        "sites and keep tubulin nucleotide states unchanged. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    mask = cycle(rate=capture * enzyme * partner,
                 per_cycle=[move(1, enzyme, occupied), spend(1, partner)])
    unmask = cycle(rate=off * occupied,
                   per_cycle=[move(1, occupied, enzyme), form(1, partner)])
    erase = cycle(rate=activity * enzyme * modified * donor,
                  per_cycle=[move(1, modified, bare), spend(1, donor),
                             form(1, released), form(1, product)], publish_extent=True)


active = cell.stock(cytosol, "cytosolic_active_sirt2", U)
bex4 = cell.stock(cytosol, "available_bex4", U)
bound = cell.stock(cytosol, "bex4_sirt2", U)
acetyl_adpr = cell.stock(cytosol, "o_acetyl_adp_ribose", U)
parts: tuple[Component, ...] = (
    TubulinErasure(enzyme=active, partner=bex4, occupied=bound, modified=marked, bare=sites,
                   donor=nad, released=nicotinamide, product=acetyl_adpr),
    synthesis(active, 0 * U / T, source="Optional cytosolic SIRT2 cohort."),
    degradation(active, 0.1 / T, source="Borrow free nuclear SIRT2 lifetime of 10 T."),
)
# Compare lattice K40ac and nicotinamide supply at equal SIRT2 and
# varying BEX4. Count bound in both totals and one acetyl per product.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, bex4, bound, acetyl_adpr)}
