"""P09622 DLD as one matrix pool shared by lipoyl-arm complexes.

CPX-2216 mitochondrial 2-oxoisovalerate dehydrogenase (Complex Portal
human table line 2104, ECO:0005547): DLD x12 with FAD x12, DBT P11182
x24, BCKDHA P12694 x12 and BCKDHB P21953 x12. Thiamine diphosphate
and lipoyl copy numbers are unresolved in that record. PMID 3593587,
PMID 10745006, PMID 17329260, R-HSA-70019.

Before this file the E3 step of l03_bckdha ran without any DLD term
and two other complexes each made their own DLD. Here FAD-loaded DLD
has one free pool, one supply and one loss. It docks on resting BCKDH
units and exchanges with the glycine cleavage and oxoadipate cohorts.
Docked DLD drives reoxidation of reduced DBT arms, so leucine, valine,
isoleucine and 2-oxobutanoate oxidation and NADH formation all see a
DLD shortage, and the three complexes compete for the free pool.
OGDH docks DLD from this pool through KGD4 in l03_kgd4. New PDC
cores in l03_pdhx take theirs from it too. Pre-existing PDC units
still absorb their E3.

Measured context, primary human hepatocytes, not mapped to U. Niu et
al. PMID 35579278 EV2 Tab3: DLD 2.34e6 copies per cell (row 3334),
BCKDHB 7.51e5 (row 3787). At 12 BCKDHB and 12 DLD per complex, full
assembly of every BCKDHB would hold 7.51e5 DLD, about a third of the
total. On that count E1 beta rather than DLD bounds the number of
complexes, before PDH and OGDH demand. Compartment and active fraction
are unknown. Mathieson et al. PMID 29449567 Data 2 row 1256: DLD
half-lives 140.724 and 137.991 h in non-dividing hepatocytes, gene
level, used below at the local 10 min/T clock.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bckdha import dld as bckdh_dld
from runs.contributions.l03_dhtkd1 import dld as oadh_dld
from runs.contributions.l03_gldc import dld as gcs_dld
from runs.contributions.l05_dbt import active as bckdh
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DldDocking(Component):
    source = (
        "Assumed. DLD binds the DBT core reversibly. Resting units "
        "recruit at 1 U/T for unit free DLD and unit resting BCKDH, and "
        "docked DLD leaves after a mean 1 T. Units in mid-cycle keep "
        "what is docked. Occupancy is taken as far below the six "
        "dimers per core of CPX-2216, so no site limit is applied."
    )
    free: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=on * free * core, per_cycle=[move(1, free, docked)], publish_extent=True)
    undock = cycle(rate=off * docked, per_cycle=[move(1, docked, free)])


class DldExchange(Component):
    source = (
        "Assumed first-order partition of DLD between the free pool and "
        "one complex cohort, equal at rest, mean 1 T each way. Absorbs "
        "the partner sites, which are not counted."
    )
    free: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    on = parameter(1 / T, nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=on * free, per_cycle=[move(1, free, docked)])
    undock = cycle(rate=off * docked, per_cycle=[move(1, docked, free)])


free = cell.stock(matrix, "free_fad_dld", U)
loss = 0.693147 / (139.358 * 6 * T)
parts: tuple[Component, ...] = (
    DldDocking(free=free, core=bckdh, docked=bckdh_dld).named("l03_dld_bckdh_docking"),
    DldExchange(free=free, docked=gcs_dld).named("l03_dld_gcs_exchange"),
    DldExchange(free=free, docked=oadh_dld).named("l03_dld_oadh_exchange"),
    Access(pool=free).named("l03_free_dld_access"),
    # One supply and one loss for all DLD counted here. Loss acts on the
    # free pool only. The rate balances 1 U free DLD. No Translation makes DLD.
    synthesis(free, loss * (1 * U), source="Balance unit free DLD at the hepatocyte half-life proxy."),
    degradation(free, loss, source="Hepatocyte DLD half-life proxy above."),
)
# Illustrative. Lower DLD supply or raise glycine cleavage demand and
# compare reduced DBT arms, resting BCKDH and NADH from branched chains.
# Free plus the three docked cohorts and the OGDH cohort docked in
# l03_kgd4 is total DLD outside PDC units. l03_pdhx moves one unit
# into each new PDC core set.
start: dict[Stock, Quantity] = {free: 1 * U}
