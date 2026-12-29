"""Compare equal holo-transferrin and DNER pulses with or without
supplemental AP2M1 during AP2 assembly. Follow NADPH use and TFRC
return. Count selected and internal with TFRC, transferrin and one
ferric pair. Selected retains the DNER route's four pit constituents.
Bound substrate competes with lumped TFRC uptake, with no extra iron
input. Limit to neuronal DNM1-positive cells.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_tfr2 import bound1, returning1
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dner import DnerSorting
from runs.contributions.l11_dnm1 import active, detached
from runs.contributions.l11_gapvd1 import free
from runs.contributions.l11_steap3 import ferric
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuSelection(DnerSorting):
    source = (
        "Q96CW1 PMID 8918456 mu2 signal recognition, PMC2172830 "
        "AP2-sensitive transferrin uptake. Select one loaded TFRC "
        "binding site per AP2 in an EPN3 pit. Assume same effective "
        "affinity and neuronal DNM1 scission as DNER. Keep prior "
        "unresolved entry for the remaining surface cohort. Human "
        "hepatocyte AP2M1 half-lives 81.814/77.273 h (PMID 29449567 "
        "Data 2 row 253) do not set neuronal AP2 residence in T."
    )


class EndosomalIronRelease(Component):
    source = (
        "Borrow the l01_tfr2 1 T unloading scale, here separating "
        "acid-assisted iron release from STEAP3 reduction and DMT1 "
        "transport. Assume buffered lumen acidity, apo ligand retained."
    )
    loaded: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    unload = cycle(rate=release * loaded, per_cycle=[move(1, loaded, apo), form(1, pair)],
                   publish_extent=True)


selected = cell.stock(cytosol, "ap2_epn3_tfrc_diferric", U)
internal = cell.stock(cytosol, "neuronal_endosomal_tfrc_diferric", U)
parts: tuple[Component, ...] = (
    Access(pool=selected).named("ap2_tfrc_selection_access"),
    MuSelection(receptor=bound1, site=competent, bound=selected, early=internal, adaptor=free,
                coat=detached, dynamin=active, donor=gtp, spent=gdp, pi=phosphate_c),
    EndosomalIronRelease(loaded=internal, apo=returning1, pair=ferric),
)
start: dict[Stock, Quantity] = {selected: 0 * U, internal: 0 * U}
