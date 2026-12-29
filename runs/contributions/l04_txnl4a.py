"""Human 20S U5 structures doi:10.1038/s41594-024-01250-5.
CD2BP2 recruits DIM1 (TXNL4A) and its contacts conflict with
the final DIM1:PRPF8 interface. Assume an optional CD2BP2-bearing
U5 with PRPF6 already present. DIM1 transfer to PRPF8 and CD2BP2
release coincide with U4/U6 joining. SART3 returns and the same
SANS transport follows. Allocate DIM1 to the recycling cohort,
ignoring later local displacement.

Compare DIM1 pulses at matched supplemented U5 for U4/U6 available
to the original TSSC4 route and U5 left for minor assembly. Count
DIM1 free, held or incorporated. CD2BP2 remains with waiting and
held U5 until released once per new particle.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_tssc4 as entry
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class DimTransfer(entry.AssistedJoining):
    source = "Borrow unassisted major joining at 2/(U T), with rapid chaperone release."


dim, waiting, held, released = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "free_txnl4a", "cd2bp2_u5", "cd2bp2_u5_dim1", "released_cd2bp2",
    )
)
parts: tuple[Component, ...] = (
    # Assume 0.5 T unit recruitment and 2 T residence as for TSSC4.
    CapPartner(cap=waiting, partner=dim, occupied=held).named("dim1_u5_binding"),
    Access(pool=held).named("dim1_u5_access"),
    DimTransfer(held=held, partner=entry.major.pair, factor=released,
                chaperone=entry.major.sart3, assembled=entry.major.retained, loading=2 / (U * T)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
