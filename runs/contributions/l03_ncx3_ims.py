"""RE-8949703. NCX3 pulls calcium back out of the intermembrane space.

Reactome R-HSA-8949703 in mitochondrial calcium ion transport has
SLC8A3 (NCX3) exchange cytosolic sodium for calcium of the
mitochondrial intermembrane space, with SLC8A3 as the catalyst group.
The event was read from the queue record; the entry's own references
were not.

This cell already has NCX3 at the cell surface in l08_ncx3, with the
sodium inactivation of its B variants, and the intermembrane calcium
pool of l03_uniporter, filled from the cytosol through the VDAC route
of l03_vdac_ca and drawn down by the MCU and its MICU-regulated
variants. Nothing took calcium back out of that space, so the pool
could only fill or be imported.

Here a cohort of NCX3 facing the intermembrane space runs the same 3:1
exchange as the surface exchanger of l11_ncx1: three cytosolic sodium
in for one intermembrane calcium out to the cytosolic pool, with the
reverse cycle at the same tenfold bias.

Another component sees the two sides of the outer membrane move
oppositely. Calcium pulled back lowers what MCU, MICU3 and the EMRE-
regulated channel can take into the matrix, so less drive is spent on
uptake and the matrix dehydrogenases and LETM1 exchange see less
calcium, while the cytosolic pool that SERCA, the surface NCX and
calmodulin-dependent steps use rises. The sodium carried in is sodium
the Na/K pump of l10_nak must pump out again.

The carrier cohort starts empty and has no supply of its own, so the
default cell is unchanged: the comparison is to place NCX3 on this
membrane. The event's localization of the exchanger to a mitochondrial
membrane is taken as given; no insertion route, regulatory occupancy or
sodium inactivation is modeled here, unlike the surface cohort.
Both ion totals are preserved. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cardiac import calcium as cytosolic
from runs.contributions.l03_uniporter import calcium as ims
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_ncx1 import SodiumCalciumExchange
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ImsSodiumCalciumExchange(SodiumCalciumExchange):
    source = (
        "Reactome R-HSA-8949703 for the exchanger, the compartments and "
        "the direction; no rate is given there. Borrow the 3:1 cycle, "
        "the flux coefficient and the tenfold reverse bias of l11_ncx1, "
        "so this cohort and the surface one differ only in which "
        "calcium pool they face. Cytosolic sodium is the inside pool "
        "here, as at the surface, since both faces of the outer "
        "membrane sit in the cytosol's own sodium."
    )


active = cell.stock(matrix, "outer_membrane_ncx3", U)
parts: tuple[Component, ...] = (
    ImsSodiumCalciumExchange(active=active, na_in=sodium_in, na_out=sodium_out,
                             ca_in=ims, ca_out=cytosolic).named("l03b_ncx3_ims_exchange"),
    Access(pool=active).named("l03b_outer_membrane_ncx3_access"),
    synthesis(active, 0 * U / T, source="Optional cohort of exchanger on this membrane, without replenishment."),
    degradation(active, 0.1 / T, source="Borrow the 10 T membrane lifetime of the surface exchanger in l11_ncx1."),
)
# Intermembrane and cytosolic calcium and both sodium pools keep their
# owners' policies in l03_vdac_ca, l01_cardiac and l10_nak.
# Illustrative: load the intermembrane space from the cytosol and
# compare matrix calcium uptake with and without this cohort.
start: dict[Stock, Quantity] = {active: 0 * U}
