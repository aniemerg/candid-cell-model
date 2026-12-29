"""PMC4194121, K403 acetylation impairs G6PD dimer formation and
SIRT2 restores competence. PMID 27711253, cultured human cell lines,
supports HSPB1 enhancement of SIRT2-G6PD association. Transfer the
direction as a conditional cytosolic hypothesis. Resolve assembly of
folded subunits, without assigning direct folding catalysis to HSPB1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_bex4 import active, acetyl_adpr, nad, nicotinamide
from runs.contributions.l12_mk5 import site
from runs.contributions.l10_pgls import g6pd
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class G6pdRecovery(Component):
    source = (
        "Treat free HSPB1 sites as rapidly exchanging chaperone capacity. "
        "Assume a 1 U midpoint and up to twofold SIRT2 enhancement "
        "relative to the lattice unit-input reference. Assume 1 T "
        "association per competent monomer at 1 U. Count active enzyme "
        "in catalytic subunit equivalents with existing supply and loss. "
        "No mapping from hepatocyte HSPB1 half-lives to this pulse."
    )
    chaperone: Stock = reads_amount(U)
    sirt: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    association = parameter(0.5 / (U * T), nonnegative=True)
    boost = parameter(1, nonnegative=True)
    _gain = 1 + boost * chaperone / (1 * U + chaperone)
    erase = cycle(rate=activity * sirt * donor * modified * _gain,
                  per_cycle=[move(1, modified, competent), spend(1, donor),
                             form(1, released), form(1, product)], publish_extent=True)
    pair = cycle(rate=association * competent * competent,
                 per_cycle=[move(2, competent, assembled)], publish_extent=True)


modified = cell.stock(cytosol, "g6pd_k403ac_monomer", U)
competent = cell.stock(cytosol, "g6pd_dimer_ready_monomer", U)
parts: tuple[Component, ...] = (
    G6pdRecovery(chaperone=site, sirt=active, modified=modified, competent=competent,
                 assembled=g6pd, donor=nad, released=nicotinamide, product=acetyl_adpr),
)
# Vary free HSPB1 at matched acetylated input and compare NADPH formation.
# Count modified + competent + active, adjusting for l10_pgls supply and loss.
start: dict[Stock, Quantity] = {modified: 0 * U, competent: 0 * U}
