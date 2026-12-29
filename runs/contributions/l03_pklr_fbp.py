"""P30613 PKLR liver isoform: fructose 1,6-bisphosphate switches sites on.

Complex Portal CPX-3094 (human table line 2486, ECO:0000353): four
PKLR P30613-2 chains with beta-D-fructose 1,6-bisphosphate of
unresolved copy number. PMID 23270483, human liver enzyme. The
allosteric ligand is the cofactor that sets how much of the tetramer
is in its high-affinity form. l10_pyruvate counts catalytic sites
after implicit tetramer assembly and gives them a single linear
response to phosphoenolpyruvate, with no ligand term.

Here a site binds one bisphosphate from the cytosolic pool of
l10_fbp2 and the bound site works with a steeper phosphoenolpyruvate
response. This is the feed-forward link of glycolysis. A rise in the
bisphosphate from PFK pulls phosphoenolpyruvate through to pyruvate
and ATP, and the bound ligand is withheld from aldolase and FBP2.
Sites without ligand keep the l10_pyruvate law. Phosphorylation by
PKA and inhibition by alanine and ATP are not included. No abundance
or half-life estimate was supplied for PKLR.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_fbp2 import fbp
from runs.contributions.l10_pyruvate import active, pep, pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LigandedPyruvateKinase(Component):
    source = (
        "Assumed. One ligand per site with a 1 U midpoint and a mean "
        "1 T residence. Bound sites turn over at 3/T with 1 U midpoints "
        "for phosphoenolpyruvate and ADP. At unit substrates that is "
        "0.75 U/T per U against 0.3 for unbound sites, and a fivefold "
        "steeper dilute response. The human enzyme shows this kind of "
        "activation, a lower S0.5 at similar Vmax. The factor is not "
        "fitted. Bound sites are spared the loss on free sites."
    )
    sites: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(3 / T, nonnegative=True)
    bind = cycle(rate=on * sites * ligand,
                 per_cycle=[move(1, sites, loaded), spend(1, ligand)], publish_extent=True)
    release = cycle(rate=off * loaded,
                    per_cycle=[move(1, loaded, sites), form(1, ligand)])
    transfer = cycle(
        rate=turnover * loaded * donor / (1 * U + donor) * adp / (1 * U + adp),
        per_cycle=[spend(1, donor), spend(1, adp), form(1, product), form(1, atp)],
        publish_extent=True,
    )


loaded = cell.stock(cytosol, "fbp_bound_pklr_sites", U)
parts: tuple[Component, ...] = (
    LigandedPyruvateKinase(sites=active, ligand=fbp, loaded=loaded, donor=pep, product=pyruvate,
                           adp=adp_c, atp=atp_c).named("l03_pklr_fbp_activation"),
)
# Illustrative. At fixed phosphoenolpyruvate raise PFK output and
# compare pyruvate, ATP and the bisphosphate left for aldolase.
# Free plus bound sites is total PKLR. Bound ligand counts in the
# hexose bisphosphate balance.
start: dict[Stock, Quantity] = {loaded: 0 * U}
