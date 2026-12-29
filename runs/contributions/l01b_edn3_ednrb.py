"""P14138 on P24530. ET-3 occupies the same EDNRB sites as ET-1, on the
same terms, so the two endothelins compete for one receptor pool.

The step. EDNRB's defining property is that it does not distinguish the
endothelin isopeptides: ET-1, ET-2 and ET-3 are equipotent agonists at
it, while EDNRA binds ET-1 and ET-2 far more tightly than ET-3. That is
what the record's Guide to Pharmacology source records for this pair,
and it is the reason an ET-3 edge exists for EDNRB and not for EDNRA.
The four cited records were not re-read here, so no binding constant is
taken from them; the measurement is carried as the equality itself, by
giving this arm the same association and escape parameters as the ET-1
arm of l05_ednrb rather than new ones. Concentrations do not map to U,
so an absolute affinity could not be used in any case.

What changes for a downstream partner. l05_ednrb owns surface EDNRB and
its allocation, and reads occupancy as a saturating input to the PKA
branch that marks CREB1 at S133, which l05_mitf and l06_creb1 then
follow. Two things change. Occupancy of the one receptor pool is now
split: ET-3 supplied alongside ET-1 lowers et1_ednrb, so the ET-1 route
and the l11_et1_clearance uptake that reads it both fall. And the ET-3
state drives the same CREB branch, since ET-3 is a full agonist here.
Both ligands are held in their occupied states and returned on escape.

l11_ece2 supplies mature ET-1 from big ET-1. No big ET-3 processing is
represented, so ET-3 enters as a boundary pulse with no turnover owner,
as other extracellular ligands in this cell do, and is zero in the
reference cell. Implemented here, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_creb1 as creb
from runs.contributions.l04_gpkow import nuclear
from runs.contributions.l05_ednrb import EtBinding, EtCrebResponse, receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell

outside = cell.stock(cytosol, "outside_et3", U)
occupied = cell.stock(cytosol, "et3_ednrb", U)
parts: tuple[Component, ...] = (
    # Equal affinity encoded as equal rates: the association scale and the
    # 1/T escape of the ET-1 arm, unchanged.
    EtBinding(factor=outside, vacant=receptor, bound=occupied,
              off=1 / T).named("l01b_et3_ednrb_binding"),
    # The same response law applied to the other occupied state. Assumed:
    # the two states saturate independently, so a cell holding both
    # ligands is given a larger joint response than one saturating pool
    # would give. Replaceable by a pooled occupancy term in l05_ednrb,
    # which owns that branch.
    EtCrebResponse(occupied=occupied, kinase=nuclear, free=creb.free, marked=creb.marked,
                   atp=creb.atp_c, adp=creb.adp_c).named("l01b_et3_ednrb_creb"),
)
# Compare et1_ednrb, et3_ednrb, marked CREB1 and MITF transcript supply
# at a fixed EDNRB pulse as ET-3 is titrated against the ECE2-supplied
# ET-1. Each occupied state holds one ligand and one receptor.
start: dict[Stock, Quantity] = {outside: 0 * U, occupied: 0 * U}
