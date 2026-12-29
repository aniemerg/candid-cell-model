"""CLOCK-dependent BHLHE41 and reciprocal DEC promoter competition.

R-HSA-5663105. PMID 14672706 supports DEC2 suppression at DEC1
and reduced Dec2 expression with DEC1. PMID 25248482 summarizes
competition with CLOCK:BMAL1. Assume reciprocal competition by
homodimers, equal affinities and no simultaneous binding. Treat the
phosphorylation-competent CLOCK pair as in l07_dec1.

Reserve 0.001 U per responsive promoter. Compare absent and supplied
BHLHE41 sites at equal dimer input and follow BHLHE40 occupancy,
message and free CLOCK. Each promoter can retain at most one pair.
Include every bound repressor as two chains of its own paralog.
Decay, rapid export and import use the same scales as DEC1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l07_dec1 as one, transcription as tx, translation as tr
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


vacant, active, blocked, chain, dimer, by_one, on_one = (
    cell.stock(nucleus, "bhlhe41_" + key, U)
    for key in ("vacant", "clock_bmal1", "dec2_blocked", "chain", "homodimer",
                "dec1_blocked", "at_bhlhe40")
)
message, inactive, engaged = (
    cell.stock(cytosol, "bhlhe41_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (vacant, active, blocked, chain, dimer, by_one, on_one, message, inactive, engaged)
}
parts: tuple[Component, ...] = (
    *(one.DecBinding(free=x, vacant=y, bound=z, opened=ac.opened, closed=ac.closed)
      .named(f"dec2_binding_{i}") for i, (x, y, z) in enumerate((
          (one.clock_bmal1, vacant, active), (dimer, vacant, blocked),
          (one.dimer, vacant, by_one), (dimer, one.vacant, on_one),
      ))),
    one.DecOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=active, message=message).named("dec2_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("dec2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_dec2"),
    one.DecPairing(chain=chain, dimer=dimer).named("dec2_pairing"),
    *(RemodelerAccess(pool=s).named(f"dec2_access_{i}") for i, s in enumerate((chain, dimer, vacant))),
    pt.degradation(chain, 0.25 / T, source="Borrow DEC1 4 T mean free lifetime."),
)
