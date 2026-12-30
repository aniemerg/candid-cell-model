"""O95202 RHEA:72199. Human LETM1 reconstitution PMID 24344246
supports electroneutral 1 Ca/2 H exchange. Proteoliposome uptake
Km 27 micromolar and Vmax 21 pmol/s/microgram (UniProt O95202).
These characterize transport into liposomes. Do not assign absolute
mitochondrial capacity from protein mass or infer physiological direction.
Use the shared IMS pool supplied by VDAC pores.

GP-O95202-0006851. PMID 19797662 (Jiang 2009, abstract read; Drosophila
RNAi screen with mammalian follow-up, knockdown, overexpression and
liposome reconstitution of the purified protein) established LETM1 as
the mitochondrial Ca/H antiporter, that is, coupled exchange and not a
calcium channel. The proton leg was buffered here, so calcium could
leave the matrix at no cost to the membrane. It now moves the shared
proton-motive equivalents of l10_respiration, two per calcium, the
stoichiometry of the PMID 24344246 reconstitution.

So calcium efflux dissipates drive that ATP synthase, the MCU of
l03_uniporter and the carriers of l03_slc25a3 and l03_ant1 also use,
and calcium uptake on this carrier returns it. Another component sees
matrix calcium cycling and ATP output become coupled, through a pool
whose split l03_uniporter already shares.

Limit: the equivalents stand for the whole proton-motive force, so
with that pool empty this law stalls efflux, while a real antiporter
could still run down the calcium gradient alone. Calcium and the
gradient both start empty, so the default cell is unchanged. The
marked form in l03_letm1_pink1 and ZnT9 in l03_slc30a9 use the same
law and now carry the same proton leg. Implemented, not executed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_uniporter import matrix_calcium, calcium
from runs.contributions.l03_slc8b1 import transport as other
from runs.contributions.l10_respiration import gradient
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LetmExchange(Component):
    source = (
        "For the illustrative saturation scale let 1 U free Ca correspond "
        "to 27 micromolar on both faces with equal effective volumes. "
        "Assume symmetric intrinsic Ca affinity. Share SLC8B1's buffered "
        "outer/inner proton activity ratio. Normalize the outward weight "
        "to unity at the reference ratio of two. Choose 0.5/T per "
        "carrier so outward flux at one U matrix Ca and no outside Ca "
        "matches GHITM. No inferred potassium flux. Each exchange moves "
        "two protons the other way, charged to the shared drive "
        "equivalents: two spent on release, two formed on uptake. The "
        "buffered proton activity ratio above still sets the direction; "
        "the equivalents are the cost, not the driver."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    half = parameter(1 * U, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    _exit = inside * other.outer_h * other.outer_h * 0.25
    _entry = outside * 0.25
    _common = turnover * carrier / (half + _exit + _entry)
    release = cycle(rate=_common * _exit,
                    per_cycle=[move(1, inside, outside), spend(2, drive)], publish_extent=True)
    uptake = cycle(rate=_common * _entry,
                   per_cycle=[move(1, outside, inside), form(2, drive)], publish_extent=True)


active = cell.stock(matrix, "active_inner_membrane_letm1", U)
transport = LetmExchange(carrier=active, inside=matrix_calcium, outside=calcium, drive=gradient)
parts: tuple[Component, ...] = (
    transport,
    synthesis(active, 0.1 * U / T, source="Balance a unit competent membrane cohort."),
    degradation(active, 0.1 / T, source="Borrow GHITM 10 T residence."),
    # Retirement here and Thr192 marking in l03_letm1_pink1 both draw.
    Access(pool=active).named("active_letm1_access"),
)
# At fixed MCU loading vary turnover and compare SERCA access.
# Before allocation zero net at outside Ca = H ratio squared times
# matrix Ca. H entry is twice release minus twice uptake, now drive.
start: dict[Stock, Quantity] = {active: 1 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_letm1 = measured_lifetime("LETM1", active)
parts = life_letm1.renew(parts)
start.update(life_letm1.start)
