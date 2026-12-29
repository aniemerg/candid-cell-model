"""PMC1456805, BMP2:BMPR1A:ActRII ectodomain structure.
A BMP2 dimer already holding two ALK3 chains may recruit either
the existing BMPR2 pair or an ACVR2A pair. Apply l07_bmp2_assembly
retention after priming to both outcomes. Neither ACVR2A delivery
to the surface nor mixed type II pairs are inferred.

At fixed mature BMP2 and BMP7 vary free ACVR2A. Compare BMP7
access to ALK2 and dual SMAD1 marking by competent BMP2 units.
Count one ligand dimer, two ALK3 and one ACVR2A pair while poised.
After commitment count captured chains and two phosphates by
priming extent as their receptor units pool and exchange ligands.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_bmp7_acvr2a import free
from runs.contributions.l07_bmp2_assembly import double, bound, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ActRiiPriming(Component):
    source = "Borrow BMPR2 priming at 1/T with unit ATP and one effective phosphate per ALK3."
    poised: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U*T), nonnegative=True)
    prime = cycle(rate=activity * poised * atp,
                  per_cycle=[move(1, poised, active), move(2, atp, adp)], publish_extent=True)


poised = cell.stock(cytosol, "bmp2_alk3_acvr2a_unprimed", U)
parts: tuple[Component, ...] = (
    # Match BMPR2 encounter and escape pending full-length receptor affinities.
    SkaPairing(first=double, second=free, pair=poised, off=1/T).named("bmp2_actrii_dock"),
    Access(pool=poised).named("bmp2_actrii_access"),
    ActRiiPriming(poised=poised, active=bound, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {poised: 0 * U}
