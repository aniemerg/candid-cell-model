"""UPB-O60749-Q9UNH7. SNX2 pairs with SNX6 as a second sorting unit.

PMID 19619496 (Wassmer et al. 2009, Dev Cell 17:110-22; mammalian
cells): the membrane-bound retromer subcomplex exists in four
variants, each one of SNX1 or SNX2 with one of SNX5 or SNX6, and
SNX5 and SNX6 bind p150glued for dynein transport. PMID 17101778
(Rojas et al. 2007, Mol Cell Biol; endogenous proteins in HeLa
cells): SNX1 and SNX2 are interchangeable, and either one is enough
for retrieval of the mannose 6-phosphate receptor to the Golgi while
loss of both blocks it. No affinity or rate is taken from either.

Free SNX2 and the free SNX6 of l01_snx6 form a reversible unit that
packages the same held cargo and uses the same dynein, dynactin, ATP
and track as the SNX1:SNX6 unit of l12_dctn1. So SNX2 competes with
SNX1 for SNX6, with SNX5 units for cargo and motors, and keeps
return to the Golgi running when SNX1 is absent. SNX2 starts at zero
and existing behavior is unchanged until it is supplied.

Assumed: SNX2:SNX6 behaves like SNX1:SNX6 in every rate, the SNX2
homodimer and the SNX2:SNX5 variant are left out, and BACE1
diversion (l01b_bace1_snx6) and the WASH bridge (l11_dnajc13) stay
on SNX1:SNX6 units only. Hepatocyte totals near 188000 SNX2 and
52100 SNX6 copies per cell (PMID 35579278) and SNX6 half-lives of
124 and 133 h (PMID 29449567) are whole-cell values and set no local
amount or residence. Each unit, carrier and traveling state holds
one SNX2 and one SNX6. Add both carrier states to cargo and VPS26B
totals. Only traveling holds dynein and dynactin.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l12_dctn1 as route
from runs.contributions.l01_snx6 import EndosomalHeterodimer, six
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Snx2Return(route.EndosomeReturn):
    source = (
        "PMIDs 19619496 and 17101778. Rates assumed equal to the "
        "SNX1:SNX6 route: 1 T packaging at unit inputs, 2 T carrier "
        "residence, unit motor loading and one ATP per trip at 1 U "
        "track midpoint."
    )


two, unit, carrier, traveling = states = tuple(cell.stock(cytosol, label, U) for label in (
    "endosomal_free_snx2", "endosomal_snx2_snx6_units", "snx2_snx6_vps26b_cargo",
    "snx2_snx6_vps26b_dynein_dynactin",
))
parts: tuple[Component, ...] = (
    # Unit breakup and cargo packaging both draw on the assembled unit.
    Access(pool=unit).named("l01b_snx2_snx6_unit_access"),
    # SNX6 here and SNX32 in l11_snx2_snx32 both pair with free SNX2.
    Access(pool=two).named("endosomal_snx2_access"),
    EndosomalHeterodimer(receptor=two, sites=six, occupied=unit).named("l01b_snx2_snx6_pair"),
    Snx2Return(selected=route.held, nexin=unit, carrier=carrier, motor=route.dynein,
               scaffold=route.dynactin, traveling=traveling, lattice=route.polymer,
               coat=route.free, ready=route.mobile, atp=route.atp_c, adp=route.adp_c,
               pi=route.phosphate_c).named("l01b_snx2_snx6_return"),
)
# Compare combined Golgi return with SNX1 at zero and SNX2 supplied,
# and SNX1:SNX6 units as SNX2 rises at fixed SNX6.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
