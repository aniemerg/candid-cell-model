"""TBX5 stabilizes NKX2-5 occupancy in the cardiac NPPA branch.

P52952, PDB 5FLV and PMC4769693 support cooperative promoter binding
by the two DNA-binding domains. Transfer the Nppa arrangement to a
permissive human cardiac context. Model both binding orders. Resolve
only joint transcriptional activation as for GATA4 with NKX2-5.
Assume the finite productive footprint excludes CAMTA2 or GATA4
coactivation while paired, without inferring physical incompatibility.

Vary a closed TBX5 pulse with and without NKX2-5 at fixed NPPA sites.
A singly occupied site can withhold a template from GATA4. Joint
binding feeds the same message, corin substrate and mature ANP for
NPR1. Include both states in site and TBX5 counts and the joint state
in NKX2-5. No new independent transcription weight.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l01_camta2 import bound, factor
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_hand2 import CofactorCapture, NppaOutput, vacant, message
from runs.nuclear_inventory import cell, nucleus


class TbxSite(PromoterBinding):
    source = "Match NKX2-5 single-site encounter 1/(U T) and loss 0.5/T."


class CardiacPairing(CofactorCapture):
    source = (
        "5FLV. Assume 1/(U T) capture and half the single-site loss "
        "hazard for either partner to represent positive cooperativity. "
        "Symmetric routes preserve equal equilibrium weights by either order."
    )


tbx, single, joint = states = tuple(cell.stock(nucleus, key, U) for key in (
    "available_tbx5", "nppa_tbx5", "nppa_nkx2_5_tbx5",
))
parts: tuple[Component, ...] = (
    TbxSite(free=tbx, vacant=vacant, bound=single, opened=ac.opened, closed=ac.closed),
    CardiacPairing(partner=tbx, scaffold=bound, joint=joint, off=0.25 / T).named("nppa_add_tbx5"),
    CardiacPairing(partner=factor, scaffold=single, joint=joint, off=0.25 / T).named("nppa_tbx5_add_nkx"),
    *(RemodelerAccess(pool=s).named(f"nppa_tbx_access_{i}") for i, s in enumerate(states)),
    NppaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=joint, message=message).named("tbx5_nppa_output"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
