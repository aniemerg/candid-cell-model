"""PDB 8RC0 and PMC5460035. Human U5 association with PRPF8
supports a U5-40K allotment, with one SNRNP40 on an otherwise
prepared U5 before CD2BP2 and DIM1. Assume that order and stable
40K incorporation. The incoming PRPF8-bearing particle contains
PRPF6 and lacks all three tracked partners. Reuse CD2BP2 released
upon major joining. No direct 40K to CD2BP2 contact inferred.

Compare matched CD2BP2, DIM1 and U5 precursor pulses with and
without 40K for SART3 return. Count one 40K in core, CD2BP2-bound
states and each completed tri-particle. Count CD2BP2 across free,
waiting and DIM1-loaded states.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_txnl4a as dim, l04_sf3b1 as assembly
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class FortyKLoading(assembly.Sf3bCompletion):
    source = "Assume 1 T unit capture as for SF3b subunits."


forty, precursor, core = (
    cell.stock(nucleus, name, U) for name in
    ("free_snrnp40", "u5_before_40k_cd2bp2_dim1", "u5_40k_before_cd2bp2_dim1")
)
parts: tuple[Component, ...] = (
    FortyKLoading(core=precursor, cargo=forty, product=core),
    # Borrow DIM1 unit recruitment in 0.5 T and 2 T residence.
    CapPartner(cap=core, partner=dim.released, occupied=dim.waiting).named("cd2bp2_u5_binding"),
    Access(pool=dim.waiting).named("cd2bp2_u5_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (forty, precursor, core)}
