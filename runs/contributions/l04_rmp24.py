"""Resolve RMP24 before final RPP40 loading on the MRP branch.

Q32NC0 GO:0000172. Metazoan particle analysis (PMID 40867056)
identifies RMP24 and RMP64 as MRP-specific constitutive components,
absent from RNase P. Use the existing MRP partner set as the loaded
intermediate. Assume one RMP24 equivalent can dissociate only after
RPP40 departs. Keep RMP64 and catalytic RNA in the remaining scaffold.
The assembly order and stoichiometry are illustrative. The original
two units of MRP scaffold start occupied, one in each existing pool.

Use the 1 T exchange scale and 4/T access ceiling from l04_rpp40.
Free RMP24 alone renews on the same slower scale as free RPP40.
An RMP24 supply change therefore affects new assembly with a delay,
leaving loaded MRP intact until it enters the existing reuse cycle.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions import l04_rpp40 as shared
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RMP24Loading(shared.RibonucleaseAssembly):
    source = "Q32NC0. Join RMP24 to the scaffold before shared RPP40 is recruited."


class RMP24Access(shared.SubunitAccess):
    source = "Share free RMP24 across assembly and retirement, and loaded sets across exchange."


free = cell.stock(nucleus, "free_rmp24", U)
scaffold = cell.stock(nucleus, "mrp_without_rmp24_or_rpp40", U)
loading = RMP24Loading(free=free, partners=scaffold, active=shared.mrp_partners)
parts: tuple[Component, ...] = (
    loading,
    RMP24Access(free=free).named("rmp24_access"),
    RMP24Access(free=shared.mrp_partners).named("mrp_intermediate_access"),
    synthesis(free, 0.1 * U / T, source="Assume effective RMP24 production and import."),
    degradation(free, 0.1 / T, source="Assume loss only for free RMP24."),
)
# One spare RMP24, no extra empty scaffold beyond the original MRP accounting.
start: dict[Stock, Quantity] = {free: 1 * U, scaffold: 0 * U}


# RMP24 (UniProt Q32NC0) supplies the nucleus pool read by RMP24Loading.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "RMP24", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
