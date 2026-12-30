"""At fixed IMP supply, increasing GMPS returns XMP to GUK1 and GMPR
while competing with CTPS2 for glutamine. Transfer one amide nitrogen
per purine, retaining both purine skeletons as GMP and AMP. PPi feeds
PPA1. Assume Mg replete, water and protons buffered.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_upb1 import ammonium
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l12_impdh1 import xmp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class XmpAmination(Component):
    source = (
        "P49915 RHEA:11680, PMID 8089153. Borrow human apparent Km "
        "4.9, 270 and 340 micromolar for XMP, ATP and glutamine "
        "(PMID 6698284). Assume local 100 micromolar/U. Approximate "
        "independent saturation below ATP inhibition, omitting cooperative "
        "XMP binding. Assume maximum 1/T "
        "per active site like cytosolic GMPR1."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    ammonia: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km_xmp = parameter(0.049 * U, within=(0.001, 1000))
    km_atp = parameter(2.7 * U, within=(0.001, 1000))
    km_gln = parameter(3.4 * U, within=(0.001, 1000))
    # MAR04453 RHEA:18302. PMID 6698284 human fibroblast GMPS
    # accepts ammonium with lower efficiency. Use a provisional
    # tenfold larger apparent midpoint at equal turnover. Only sites
    # lacking channeled nitrogen accept free ammonia. Count one N
    # from the shared GLUL pool with no glutamate release.
    km_n = parameter(34 * U, within=(0.001, 1000))
    _available = turnover * enzyme * acceptor / (km_xmp + acceptor) * atp / (km_atp + atp)
    direct = cycle(
        rate=_available * km_gln / (km_gln + donor) * ammonia / (km_n + ammonia),
        per_cycle=[move(1, acceptor, product), spend(1, ammonia),
                   move(1, atp, amp), form(1, ppi)], publish_extent=True,
    )
    aminate = cycle(
        rate=_available * donor / (km_gln + donor),
        per_cycle=[move(1, acceptor, product), move(1, donor, acid),
                   move(1, atp, amp), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_gmps", U)
route = XmpAmination(enzyme=active, acceptor=xmp, donor=glutamine, product=gmp,
                     acid=glutamate, atp=atp_c, amp=amp, ppi=ppi, ammonia=ammonium)
# GMPS forms a 2-chain enzyme. Mature GMPS counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
gmps_assembly = homomer(
    "GMPS", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P49915 (GMPS), RHEA:11680. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free GMPS chains for the assembly route.
expression_birth = expression_sources.supply(
    "GMPS", gmps_assembly.chain, 0.05 * U / T,
    source='Assume balanced supply at 1 U.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    Access(pool=xmp).named("gmps_xmp_access"),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow illustrative 20 T GMPR1 lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
start.update(expression_birth.start)
parts = (*parts, *gmps_assembly.parts)
start.update(gmps_assembly.start)
