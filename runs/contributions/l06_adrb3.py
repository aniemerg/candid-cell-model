"""P13945. Compare noradrenaline available to alpha receptors
and Gs exchange through beta2 with or without a beta3 surface
cohort. Count one amine while bound. GTP for GDP exchange frees
one beta-gamma pair. Existing GTPase and cyclase read Gs directly.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_glp1r import GlpReceptor, gs, partner, gtp, gdp
from runs.contributions.l08_net import external
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaThree(GlpReceptor):
    source = (
        "UniProt P13945 PMID 10188996, 2570461, 8641219. Select "
        "the Gs-coupled adipocyte context with noradrenaline in the "
        "ligand port, no concurrent Gi coupling assumed. For a short "
        "closed receptor pulse borrow GLP1R 1/(U T) capture and 1/T "
        "release, beta2 exchange 1/(U² T). No measured affinity or "
        "selectivity for Gs over Gi inferred."
    )


surface = cell.stock(cytosol, "surface_adrb3", U)
occupied = cell.stock(cytosol, "noradrenaline_adrb3", U)
parts: tuple[Component, ...] = (
    BetaThree(peptide=external, receptor=surface, bound=occupied, trimer=gs.trimer,
              active=gs.active, partner=partner, gtp=gtp, gdp=gdp),
)
start: dict[Stock, Quantity] = {surface: 0 * U, occupied: 0 * U}
