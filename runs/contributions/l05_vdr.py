"""P11473 PMID 28698609 ligand-dependent VDR-RXR assembly.
Endotext NBK278935 describes binding to all three RXR isoforms.
Restrict to the RXRB pool shared by THRB and RARB. Assume ligand
binding precedes productive pairing. Resolve nuclear access as a
finite input of free calcitriol and a receptor cohort already present
in the nucleus. No change of VDR synthesis inferred on this pulse.

Compare T3-THRB completion and RARB autoregulation at fixed RXRB.
Count one ligand and one receptor in both binary and ternary states.
RXRB dissociates before ligand release. No transcription by VDR
without a resolved response element.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_tacc1 import rxrb
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class VitaminDContact(MatrixContact):
    source = (
        "Borrow THRB association scale of 1/(U T) for both contacts. "
        "Assume 2 T residence and no other retinoid requirement."
    )


receptor, calcitriol, occupied, paired = states = tuple(
    cell.stock(nucleus, key, U) for key in (
        "free_vdr", "calcitriol", "calcitriol_vdr", "calcitriol_vdr_rxrb",
    )
)
parts: tuple[Component, ...] = (
    VitaminDContact(receptor=receptor, matrix=calcitriol, bound=occupied).named("vdr_ligation"),
    VitaminDContact(receptor=occupied, matrix=rxrb, bound=paired).named("vdr_rxrb_pair"),
    Access(pool=occupied).named("calcitriol_vdr_access"),
    # Ligation here and PIAS4 marking in l10_vdr_sumo2 both draw on free VDR.
    Access(pool=receptor).named("free_vdr_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
