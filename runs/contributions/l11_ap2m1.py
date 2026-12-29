"""Compare equal holo-transferrin and DNER pulses with or without
supplemental AP2M1 during AP2 assembly. Follow NADPH use and TFRC
return. Count selected and internal with TFRC, transferrin and one
ferric pair. Selected retains the DNER route's four pit constituents.
Bound substrate competes with lumped TFRC uptake, with no extra iron
input. Limit to neuronal DNM1-positive cells. Iron release now draws
six shared recycling-endosome protons per ferric pair, so compare it
with NHE6, ClC-5 and PCFT use of the same acid as the V-ATPase varies.
That dependence is implemented without execution and is not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_tfr2 import bound1, returning1
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dner import DnerSorting
from runs.contributions.l11_dnm1 import active, detached
from runs.contributions.l11_gapvd1 import free
from runs.contributions.l11_nhe6 import protons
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


# Lumen protons taken up per two-Fe pair released. Borrowed: about three protons are
# released per ferric ion bound to transferrin in vitro (Gelb and Harris, PMID 7362264,
# value as widely cited, abstract not available), reversed here for release. Assumed to
# hold in the endosome. Replace with a measured net uptake at endosomal pH.
PROTONS_PER_PAIR = 6


class EndosomalIronRelease(Component):
    source = (
        "Borrow the l01_tfr2 1 T unloading scale, here separating "
        "acid-assisted iron release from STEAP3 reduction and DMT1 "
        "transport. R-HSA-917841: the V-ATPase acidifies the Tf:TfR1 "
        "endosome, with catalyst subunits ATP6AP1, ATP6V0A1/2/4, "
        "ATP6V0B and ATP6V0D1 among others. Replace the earlier "
        "buffered acidity by the shared recycling-endosome protons "
        "that l09_atp6v0e1 pumps, read with the 1 U half scale used by "
        "l08_folr1 and no pH inference. Six protons leave the lumen "
        "per pair with the returning apo ligand, which carries them "
        "out of the modeled boundary. Without lumen acid no iron is "
        "released and the loaded receptor waits. Apo ligand retained. "
        "Pump amount, supply and loss stay with l09_atp6v0e1. "
        "Hepatocyte copies (PMID 35579278 EV2 Tab3: ATP6AP1 2.02e5 row "
        "5878, ATP6V0A2 2.34e4 row 10344) and half-lives (PMID "
        "29449567 Data 2: ATP6V0A1 48 and 49.603 h row 434, ATP6V0D1 "
        "50.368 and 46.464 h row 437) have no endosomal fraction, "
        "copies/U or hours/T mapping, so none is set from them."
    )
    loaded: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    unload = cycle(rate=release * loaded * acid / (1 * U + acid),
                   per_cycle=[move(1, loaded, apo), form(1, pair), spend(PROTONS_PER_PAIR, acid)],
                   publish_extent=True)


selected = cell.stock(cytosol, "ap2_epn3_tfrc_diferric", U)
internal = cell.stock(cytosol, "neuronal_endosomal_tfrc_diferric", U)
parts: tuple[Component, ...] = (
    Access(pool=selected).named("ap2_tfrc_selection_access"),
    MuSelection(receptor=bound1, site=competent, bound=selected, early=internal, adaptor=free,
                coat=detached, dynamin=active, donor=gtp, spent=gdp, pi=phosphate_c),
    EndosomalIronRelease(loaded=internal, apo=returning1, pair=ferric, acid=protons),
)
start: dict[Stock, Quantity] = {selected: 0 * U, internal: 0 * U}
