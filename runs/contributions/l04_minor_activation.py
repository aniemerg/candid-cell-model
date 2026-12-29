"""Carry the minor RNA cohort through ATP-dependent priming and excision.

R03 CPX-26509 (physical evidence ECO:0000353) identifies activated minor
spliceosomes. Human cryo-EM PDB 7DVQ, chain x (PMID 33509932), resolves
DHX16 there. Borrow the order of PRP2-dependent catalytic priming before
branching from human major spliceosomes (doi:10.1038/s41586-023-06049-w).
Its transfer to the minor route is an assumption. Neither the structure
nor the packet measures the fraction that proceeds to exon ligation.

Reuse the active nuclear DHX16 inventory and its existing supply and loss.
As for major priming, assume rapid nuclear exchange with cytosolic ATP,
one effective ATP per productive transition and unit-pool priming on a
1 T scale. Q92620 and human minor C/C* structures in Bai et al.
doi:10.15302/vita.2026.06.0042 support PRP16 (DHX38) on minor C.
Separate branching from ATP-dependent rearrangement before ligation.
Borrow one ATP per productive rearrangement and the 1 T delay at
unit ATP and DHX38 from l12_dhx38. Compare 0.1 and 1 U shared
DHX38, counting branched RNA before joined product enters WMM.
R-HSA-75082. Bai et al. place MMTAG2 on minor C, supporting
branch stabilization. Assume one MMTAG2 per primed particle before
5-prime cleavage and hold it until DHX38 remodeling. Compare 0.1 and
1 U MMTAG2 at fixed primed input. Count positioned and branched in
the MMTAG2 total. Preserve a 0.5 T branching delay at unit factor
by assuming two 0.25 T steps. One U12 intron per RNA. The cleaved
first exon remains associated. No separate ATP for cleavage.
Assume 0.5 T for ligation.
R-HSA-75079. Count one PRP16 on minor C in the Bai structure.
Assume 0.5 T each for capture and remodeling at unit pools. Count
loaded in the RNA, MMTAG2 and DHX38 balances. Only free DHX38
turns over or services the major route. Compare major rearrangement
with and without minor capture. Assume a 2/T free-pool spending cap
as for minor tri-snRNP.
R-HSA-75083. Bai et al. identify WDR25 and FAM204A orienting
the U12 duplex for 3-prime splice-site docking. Count one of each
per docked particle, released on ligation. Compare 0.1 and 1 U
WDR25 with matched FAM204A and follow joined RNA reaching CPSF6.
Include docked in both protein and RNA balances. Assume a 0.5 T
docking interval at unit factors. The second transesterification
uses no extra ATP. Each RNA becomes one joined product and one intron
equivalent. The two counters do not represent equal nucleotide masses.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_minor_preb as minor, l04_priming as major, l10_exchange as energy
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dhx38 import dhx38
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class MinorActivation(Component):
    source = "CPX-26509 and PDB 7DVQ. Assume all successfully primed substrates can finish."
    activated: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    # PMID 33509932. RBM48:ARMC7 binds the U6atac cap in the
    # activated human particle. Account for occupancy at the common
    # primed stage (also reached by CRIPT). No extra U6atac debit.
    # Assume one dimer through excision. Include capped, positioned,
    # branched, loaded, ready and docked in the dimer balance.
    reader: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    mmtag2: Stock = reads_amount(U)
    positioned: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(helicase, capacity=ceiling * helicase, grant=proportional)
    phosphate: Stock = reads_amount(U)
    branched: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    wdr25: Stock = reads_amount(U)
    fam204a: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    intron: Stock = reads_amount(U)
    remodeling = parameter(1 / (U * U * T), nonnegative=True)
    stabilize = parameter(4 / (U * T), nonnegative=True)
    branching = parameter(4 / T, nonnegative=True)
    capture = parameter(2 / (U * T), nonnegative=True)
    exchange = parameter(2 / (U * T), nonnegative=True)
    positioning = parameter(2 / (U * U * T), nonnegative=True)
    completion = parameter(2 / T, nonnegative=True)
    prime = cycle(
        rate=remodeling * enzyme * activated * atp,
        per_cycle=[spend(1, activated), spend(1, atp), form(1, adp), form(1, competent), form(1, phosphate)],
        publish_extent=True,
    )
    # Borrow MMTAG2 unit encounter timing for cap stabilization.
    protect = cycle(rate=stabilize * competent * reader,
                    per_cycle=[spend(1, competent), spend(1, reader), form(1, capped)])
    engage = cycle(
        rate=stabilize * capped * mmtag2,
        per_cycle=[spend(1, capped), spend(1, mmtag2), form(1, positioned)],
    )
    branch = flow(source=positioned, target=branched, rate=branching * positioned, publish_total=True)
    load = cycle(
        rate=capture * helicase * branched,
        per_cycle=[spend(1, branched), spend(1, helicase), form(1, loaded)],
    )
    remodel = cycle(
        rate=exchange * loaded * atp,
        per_cycle=[spend(1, loaded), form(1, helicase), spend(1, atp), form(1, ready), form(1, mmtag2),
                   form(1, adp), form(1, phosphate)], publish_extent=True,
    )
    dock = cycle(
        rate=positioning * ready * wdr25 * fam204a,
        per_cycle=[spend(1, ready), spend(1, wdr25), spend(1, fam204a), form(1, docked)],
        publish_extent=True,
    )
    excise = cycle(
        rate=completion * docked,
        per_cycle=[spend(1, docked), form(1, joined), form(1, intron),
                   form(1, reader), form(1, wdr25), form(1, fam204a)],
        publish_extent=True,
    )


rbm48 = cell.stock(nucleus, "available_rbm48", U)
armc7 = cell.stock(nucleus, "available_armc7", U)
reader = cell.stock(nucleus, "rbm48_armc7", U)
capped = cell.stock(nucleus, "minor_rbm48_armc7_primed", U)
competent = cell.stock(nucleus, "minor_primed_rna", U)
mmtag2 = cell.stock(nucleus, "available_mmtag2", U)
positioned = cell.stock(nucleus, "mmtag2_minor_branch_ready", U)
branched = cell.stock(nucleus, "minor_c_branched_rna", U)
loaded = cell.stock(nucleus, "minor_c_dhx38_bound", U)
ready = cell.stock(nucleus, "minor_c_star_rna", U)
wdr25 = cell.stock(nucleus, "available_wdr25", U)
fam204a = cell.stock(nucleus, "available_fam204a", U)
docked = cell.stock(nucleus, "minor_wdr25_fam204a_docked", U)
joined = cell.stock(nucleus, "minor_joined_rna", U)
intron = cell.stock(nucleus, "minor_intron_lariat", U)
activation = MinorActivation(
    activated=minor.activated, enzyme=major.dhx16, atp=energy.atp_c, adp=energy.adp_c,
    helicase=dhx38, loaded=loaded, phosphate=phosphate_c, branched=branched, ready=ready,
    wdr25=wdr25, fam204a=fam204a, docked=docked,
    reader=reader, capped=capped, mmtag2=mmtag2, positioned=positioned,
    competent=competent, joined=joined, intron=intron,
)
parts: tuple[Component, ...] = (
    activation,
    Access(pool=reader).named("u6atac_reader_access"),
    CapPartner(cap=rbm48, partner=armc7, occupied=reader).named("rbm48_armc7_pair"),
)
# No prior products in the tracked background cohort.
start: dict[Stock, Quantity] = {
    competent: 0 * U, branched: 0 * U, ready: 0 * U, joined: 0 * U, intron: 0 * U,
    mmtag2: 1 * U, positioned: 0 * U, loaded: 0 * U,
    wdr25: 1 * U, fam204a: 1 * U, docked: 0 * U,
}
# Match MMTAG2 starting capacity. Compare replacing the preformed
# dimer by free proteins at limited ARMC7 for joined RNA and CPSF use.
start.update({rbm48: 0 * U, armc7: 0 * U, reader: 1 * U, capped: 0 * U})
