"""MAR03777. Follow the equation's isoleucine rather than the leucine
heading. At equal LAT3 input vary BCAT1 and compare IARS1 charging
and matrix ACADSB substrate. A C6 backbone exchanges one amino group
with the C5 pair. BCKDH subsequently gives C5 thioester plus CO2.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_ile_dbt import keto as matrix_kmv
from runs.contributions.l06_iars1 import ile
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_bcat1 import LeucineTransamination, active, keto, glutamate
from runs.contributions.l10_bcat_val import KetoisovalerateEntry
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IsoleucineTransamination(LeucineTransamination):
    source = (
        "P54687, L-isoleucine to (3S)-3-methyl-2-oxopentanoate. "
        "Borrow dilute BCAT1 symmetric 0.5/(U² T) for this substrate. "
        "Restrict total branched-chain substrate load below saturation."
    )


class KetoacidEntry(KetoisovalerateEntry):
    source = (
        "PMC5054205 human mitochondrial reconstruction supports BCKDH "
        "product assignment. Assume net entry into an oxidative sink "
        "with the KIV transit estimate 1/T, transporter unspecified."
    )


kmv = cell.stock(cytosol, "s_3_methyl_2_oxopentanoate", U)
parts: tuple[Component, ...] = (
    IsoleucineTransamination(active=active, leu=ile, oxoglutarate=keto, kic=kmv, glu=glutamate),
    KetoacidEntry(outside=kmv, inside=matrix_kmv),
    Access(pool=kmv).named("cytosolic_kmv_access"),
    Access(pool=ile).named("cytosolic_isoleucine_access"),
)
start: dict[Stock, Quantity] = {kmv: 0 * U}
