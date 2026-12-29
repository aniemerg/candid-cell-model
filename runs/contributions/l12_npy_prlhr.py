"""P01303 on P49683. NPY occupies PRLHR and blocks the PrRP response.

PMID 15885496 (Lagerström et al., Genomics 2005;85:688-703) carries this
signed edge and resolves it: the PRLH receptors share an ancestor with
the neuropeptide Y receptors, and in cells expressing PRLHR1 neuropeptide
Y at micromolar concentration bound the receptor and completely
inhibited the PRLH-evoked response. That is the negative effect, and it
is occupancy of the receptor by a non-cognate peptide, not an effect on
PRLHR abundance or on PrRP itself. The paper gives no IC50 or affinity,
and the activity was shown in a transfected cell system at a high
concentration; no in vivo effect is reported and PRLHR2 was not tested.
A signed edge on its own would fix none of that.

What is built on. Surface PRLHR is already here, trafficked through
TULP3 and IFT-A in l01_prlhr, and l12_prlh binds PrRP20 to it with Gq
coupling while l12_prlh_gi takes the Gi arm from the same bound
receptor. The NPY aliquot is here too, declared in l05_npy4r and
released from dense-core granules in l11_npy, where it is shared by the
Y1, Y2 and Y4 routes. This module lets one NPY occupy one surface PRLHR
reversibly, with no G protein coupling of its own, which is what
"bound and completely inhibited the PRLH-evoked response" supports.

What changes for a downstream partner of PRLHR. An occupied receptor is
out of surface_prlhr, so PrRP20 captures fewer of them in l12_prlh, and
both the Gq ternary there and the Gi1 exchange of l12_prlh_gi fall; the
NPY held here is also unavailable to Y1 in l05_npy1r, to Y2 in
l12_npy2r and l11_npy, and to Y4 in l05_npy4r, so raising PRLHR lowers
the Y-receptor exchange at fixed peptide.

Values. Measured in the source: that NPY binds PRLHR1 and abolishes the
PRLH response, and that it does so at micromolar concentration. Not in
it: any affinity, rate or occupancy. Assumed: 0.1/(U T) association, a
tenth of the unit encounter this cell uses for cognate peptide-receptor
pairs including PrRP20 and the Y ligands, and a 1 T residence. That
tenfold weakening is a placeholder for the gap between a micromolar
effect and the nanomolar potency of the cognate ligand; U is not a
concentration in this cell, so the real ratio cannot be represented and
this is the first value to replace once a measured constant exists.
Also assumed: one NPY per receptor, no coupling from the occupied form,
and that the occupancy is competitive only through the shared receptor
pool rather than through an allosteric term. The hepatocyte total of
1.17e+04 copies/cell for P01303 (PMID 35579278 EV2 Tab3 row 3000) is a
whole-cell count in a tissue that is not the source's system and does
not set the extracellular aliquot, so it is not converted.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_prlhr import surface
from runs.contributions.l05_npy4r import npy
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AntagonistOccupancy(Component):
    """One NPY on one surface PRLHR, with no coupling from that state."""
    source = (
        "PMID 15885496: micromolar NPY bound PRLHR1 and completely "
        "inhibited the PRLH-evoked response in expressing cells. "
        "Direction only; no affinity or rate is reported. Assume "
        "0.1/(U T) association, a tenth of the unit encounter used for "
        "the cognate peptides here, standing for the micromolar effect, "
        "and a 1 T residence. One peptide per receptor, both partners "
        "retained in the complex and returned on release."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    binding = parameter(0.1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * ligand * receptor,
                 per_cycle=[move(1, receptor, occupied), spend(1, ligand)], publish_extent=True)
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, receptor), form(1, ligand)])


occupied = cell.stock(cytosol, "npy_prlhr", U)
parts: tuple[Component, ...] = (
    AntagonistOccupancy(ligand=npy, receptor=surface,
                        occupied=occupied).named("l12_npy_prlhr_occupancy"),
    Access(pool=occupied).named("l12_npy_prlhr_access"),
)
# surface_prlhr keeps its one policy, surface_prlhr_access in l12_prlh,
# and the NPY aliquot keeps npy_receptor_choice in l11_npy; neither is
# duplicated. The occupied form counts once toward NPY and once toward
# PRLHR and couples to no G protein.
# Compare PrRP20-bound receptor, Gi1 exchange and Y2 exchange across NPY
# input at fixed PrRP20 and surface PRLHR.
start: dict[Stock, Quantity] = {occupied: 0 * U}
