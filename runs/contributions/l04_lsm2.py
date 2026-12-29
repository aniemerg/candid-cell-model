"""Q9Y333, PMID 10523320 and PMCID PMC7491322. Resolve supplemental
LSM2 allocation between LSM1-7 for cytosolic decay and LSM2-8 for
nuclear U6. PMID 22615807 describes fungal Lsm2/3 and
Lsm5/6/7 assembly intermediates. Transfer this grouping to human
rings. Count LSM4 plus a trimer as a matched allotment without
assuming a stable tetramer. Assume assembly and
transport coupled for the nuclear route. Count completed nuclear U6
as available for SART3. Hold rings stable through recycling, including
temporary displacement during splicing. Preassembled stocks unchanged.

Compare 0.1 and 1 U LSM8 at matched supplemental LSM2 and LSM1 for
U4 pairing and ALDH2 decapping. The sum of assembly extents depletes
LSM2:LSM3 and LSM4–7 sets equally. Include free and paired
LSM3 before incorporation. One U6 RNA per nuclear particle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_dcp2 as decay, l04_u46 as splice
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class LsmAllocation(Component):
    source = "Assume equal 1 T unit-pool assembly and 1 T U6 capture as for SMN substrates."
    shared: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    eighth: Stock = reads_amount(U)
    cyt_ring: Stock = reads_amount(U)
    nuclear_ring: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    decay_ring = cycle(
        rate=assembly * shared * partners * first,
        per_cycle=[spend(1, shared), spend(1, partners), spend(1, first), form(1, cyt_ring)],
        publish_extent=True,
    )
    splice_ring = cycle(
        rate=assembly * shared * partners * eighth,
        per_cycle=[spend(1, shared), spend(1, partners), spend(1, eighth), form(1, nuclear_ring)],
        publish_extent=True,
    )
    bind = cycle(rate=binding * nuclear_ring * rna,
                 per_cycle=[spend(1, nuclear_ring), move(1, rna, particle)])


first, shared, partners, eighth = (
    cell.stock(cytosol, name, U) for name in
    ("available_lsm1", "available_lsm2", "lsm4_through_7_sets", "available_lsm8")
)
third = cell.stock(cytosol, "available_lsm3", U)
pair = cell.stock(cytosol, "lsm2_lsm3", U)
ring = cell.stock(nucleus, "free_lsm2_8", U)
rna = cell.stock(nucleus, "lsm_eligible_u6", U)
parts: tuple[Component, ...] = (
    # Assume 1 T capture at unit partner and 2 T reversible residence.
    CapPartner(cap=shared, partner=third, occupied=pair, association=1 / (U * T)).named("lsm2_lsm3_pair"),
    Access(pool=pair).named("lsm2_allocation"),
    Access(pool=partners).named("lsm4_7_allocation"),
    LsmAllocation(shared=pair, partners=partners, first=first, eighth=eighth,
                  cyt_ring=decay.lsm, nuclear_ring=ring, rna=rna, particle=splice.u6),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (first, shared, partners, eighth, ring, rna)}
start.update({third: 1 * U, pair: 0 * U})
