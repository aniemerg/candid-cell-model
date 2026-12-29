"""Q9BTL3, PMIDs 22099306 and 27422871. Human RAM stabilizes the
donor-binding configuration. Borrow a fivefold in vitro stimulation
(PMC3898117) as a relative rate only. Retain the existing supply of
preassembled complexes. Resolve a supplemental free nuclear RNMT pulse,
allowing weaker activity before RAM binding. Track only stable assembly
over this interval. T77 regulation acts on assembled complexes.

Compare matched extra RNMT with 0 and 1 U available RAM. Count RNMT
and RAM in ordinary and T77 complexes after assembly, with existing
turnover. Count one SAM to SAH per cap and follow CMTR1 and DXO.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l01_rnmt as cap
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RamActivation(Component):
    source = "Assume one RAM per RNMT, 1 T assembly at unit inputs as for CBC."
    enzyme: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * enzyme * partner,
                     per_cycle=[spend(1, enzyme), spend(1, partner), form(1, assembled)])


free = cell.stock(nucleus, "unpaired_rnmt", U)
ram = cell.stock(nucleus, "free_ramac", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("unpaired_rnmt_access"),
    RamActivation(enzyme=free, partner=ram, assembled=cap.active),
    cap.CapZeroFormation(enzyme=free, donor=cap.sam, spent=cap.sah, substrate=cap.precursor,
                         product=cap.cap0, activity=0.05 / (U * U * T)).named("unpaired_rnmt_capping"),
    synthesis(free, 0 * U / T, source="Supplemental pulse only. Basal synthesis enters assembled pool."),
    degradation(free, 0.1 / T, source="Assume same 10 T lifetime as assembled RNMT."),
)
start: dict[Stock, Quantity] = {free: 0 * U, ram: 0 * U}
