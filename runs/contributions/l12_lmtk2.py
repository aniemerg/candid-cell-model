"""PMID 22220831 and PMC11550312. CDK5 activated by CDK5R1/p35
phosphorylates cytosol-facing LMTK2 Ser1418, promoting PP1C Thr320
phosphorylation. Resolve the inducible fraction only. Use PPP1CA as
the accessible free isoform. Assume the inhibited form is unavailable
for productive holoenzyme assembly until reset. No attack on occupied
complexes. Effective phosphatases and buffered water for both resets.

Compare SHOC2 recruitment at varying membrane LMTK2 and fixed CDK5.
One ATP per transfer. Count each mark until reset. Include inhibited
in the PPP1CA balance and both states in the closed LMTK2 pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_dcx import kinase
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LmtkRelay(Component):
    source = __doc__
    cdk: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Match l12_wave1 unit encounters and 4 T recovery. Retain both
    # kinases during catalysis, assuming negligible docking delays.
    prime = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    activate = cycle(rate=prime * cdk * resting * atp, publish_extent=True,
                     per_cycle=[move(1, resting, marked), move(1, atp, adp)])
    inhibit = cycle(rate=transfer * marked * catalytic * atp, publish_extent=True,
                    per_cycle=[move(1, catalytic, inhibited), move(1, atp, adp)])
    relax = cycle(rate=reset * marked, per_cycle=[move(1, marked, resting), form(1, pi)])
    recover = cycle(rate=reset * inhibited, per_cycle=[move(1, inhibited, catalytic), form(1, pi)])


resting = cell.stock(cytosol, "membrane_lmtk2", U)
marked = cell.stock(cytosol, "lmtk2_pser1418", U)
inhibited = cell.stock(cytosol, "ppp1ca_pthr320", U)
parts: tuple[Component, ...] = (
    LmtkRelay(cdk=kinase, resting=resting, marked=marked, catalytic=ppp1ca,
              inhibited=inhibited, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (resting, marked, inhibited)}
