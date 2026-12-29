"""Read out H3.3-primed MYOG sites in a permissive muscle context.

R-HSA-9943614 and PMID 22569126. Require subsequent MyoD engagement
for productive output on the H3.3-dependent branch. Other myogenic
signals implicit in an optional association parameter. PMID 8065355
supports E47 as one myogenin partner. PMID 16731620 reports myomiR
induction and upstream myogenin/MyoD occupancy. Assume either factor
can direct MIR206 transcription with one shared effective footprint.

At equal MYOG and MIR206 weights (0.001 U each), dimer and E47,
compare two HIRA-loaded pulses. Follow MYOG export, ribosome use,
E47 availability and MIR206 processing. Count active plus primed
as deposited H3.3, and include active in MyoD totals. Count each
free and retained heterodimer toward both E47 and myogenin. Release
restores the original marked site. No duplicated deposition or
new MIR206 promoter. Rapid nuclear import after translation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l05_mir206 as mir, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_e47 import chain
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_myog import primed
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class MyogenicSite(PromoterBinding):
    source = "PMIDs 22569126 and 16731620. Borrow MyoD 1/(U T) permissive capture and 2 T dwell."


class MyogenicOutput(MNTTemplate):
    source = "Assume one productive message per completion at the existing MIR206 scale."


class MyogenicPair(NucleosomeContact):
    source = "PMID 8065355. Borrow E47 heterodimer exchange 1/(U T) and 0.5/T."


active, protein, pair, retained = (
    cell.stock(nucleus, key, U) for key in (
        "myog_h33_myod", "free_myogenin", "myogenin_e47", "mir206_myogenin_e47",
    )
)
message, inactive, engaged = (
    cell.stock(cytosol, "myog_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (active, protein, pair, retained, message, inactive, engaged)
}
activation = MyogenicSite(free=mir.myod, vacant=primed, bound=active,
                          opened=ac.opened, closed=ac.closed, association=0 / (U * T)).named("myog_activation")
parts: tuple[Component, ...] = (
    activation,
    MyogenicSite(free=pair, vacant=mir.vacant, bound=retained,
                 opened=ac.opened, closed=ac.closed).named("myogenin_mir206"),
    *(MyogenicOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=x, message=y).named(name)
      for x, y, name in ((active, message, "myog_tx"), (retained, mir.primary, "myogenin_mir206_tx"))),
    tr.MessageDecay(message=message, inactive=inactive).named("myog_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_myog"),
    MyogenicPair(reader=protein, free=chain, bound=pair),
    *(RemodelerAccess(pool=s).named(f"myogenin_access_{i}")
      for i, s in enumerate((protein, pair, mir.vacant))),
    pt.degradation(protein, 0.1 / T, source="Borrow free SOX10 10 T nuclear factor lifetime."),
)
