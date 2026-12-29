"""P04632. CPX-2674 and PMC3444232 refs 37–39 support the
small subunit in stabilization of both conventional calpains.
Model an extra finite assembly pulse beside preformed dimers,
one regulatory chain per catalytic chain. Count CAPNS1 through
resting and active dimers until intact turnover. Compare paxillin
and talin cuts at fixed calcium as CAPN1 competes for CAPNS1.
Hepatocyte 121.97 and 112.577 h (PMID 29449567) cannot calibrate
unassembled subunit loss or convert T into hours.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_capn1 import resting
from runs.contributions.l09_calpain import inactive
from runs.contributions.l09_spop import Assembly
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CalpainPairing(Assembly):
    source = (
        "Assume irreversible 1:1 pairing over the pulse with "
        "identical 1/(U T) capture. Existing calcium gates and "
        "idle turnover act only after assembly."
    )


small, one, two = states = tuple(cell.stock(cytosol, name, U) for name in (
    "unpaired_capns1", "unpaired_capn1", "unpaired_capn2",
))
parts: tuple[Component, ...] = (
    CalpainPairing(core=one, adaptor=small, active=resting).named("pair_mu_calpain"),
    CalpainPairing(core=two, adaptor=small, active=inactive).named("pair_m_calpain"),
    Access(pool=small).named("unpaired_capns1_access"),
    *(Access(pool=s).named(f"unpaired_capn{i}_access") for i, s in enumerate((one, two), 1)),
    *(degradation(s, 0.5 / T, source="Assume 2 T unpaired lifetime versus 10 T in idle dimer.")
      for s in (one, two)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
