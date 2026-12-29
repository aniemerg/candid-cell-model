"""Q96D21. PMID 19255495 detected Rhes interactions with G beta
1/2/3 in yeast two-hybrid assays. Test competition in a striatal
cohort dominated by these isoforms, assuming the binding surface
remains accessible in beta-gamma but is masked in the trimer.
Nucleotide selectivity and competition are hypotheses.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RhesPulse(Component):
    source = (
        "Supply membrane Rhes with GTP already bound. One intact dimer "
        "per Rhes. Borrow l12_rac3 encounter, release and free GTPase "
        "reset rates. Hold the GDP form during this pulse. The existing "
        "l12_adrb2 allocation limits free dimer use by all partners."
    )
    loaded: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(loaded, capacity=limit * loaded, grant=proportional)
    bind = cycle(rate=on * loaded * dimer,
                 per_cycle=[move(1, loaded, complexed), spend(1, dimer)], publish_extent=True)
    release = cycle(rate=off * complexed,
                    per_cycle=[move(1, complexed, loaded), form(1, dimer)])
    hydrolyze = cycle(rate=reset * loaded,
                      per_cycle=[move(1, loaded, resting), form(1, pi)])


loaded = cell.stock(cytosol, "inner_leaflet_rhes_gtp", U)
complexed = cell.stock(cytosol, "rhes_gtp_beta_gamma", U)
resting = cell.stock(cytosol, "inner_leaflet_rhes_gdp", U)
parts: tuple[Component, ...] = (
    RhesPulse(loaded=loaded, dimer=partner, complexed=complexed, resting=resting, pi=phosphate_c),
)
# Compare Go and Gs reassembly at equal dimer input. Include complexed
# in both the beta-gamma and GTP-loaded Rhes balances.
start: dict[Stock, Quantity] = {loaded: 0 * U, complexed: 0 * U, resting: 0 * U}
