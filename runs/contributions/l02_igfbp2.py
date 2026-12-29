"""P18065. Reversible extracellular retention of released IGF1.

PMID 19081843 supports carrier binding. PMID 8895319 reports
IGF-enhanced IGFBP2 binding to heparin and fibroblast matrix.
Select an accessible surface heparan sulfate cohort as a proxy,
with one shared patch per original chain as in l05_hpse. No claim
of specific dependence on 6-O sulfate. Require release before
editing, shedding or receptor capture. Neglect binding by unloaded
carrier and omit simultaneous ALS or receptor contacts.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l08_sulf1 import original
from runs.contributions.l11_syt10 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LocalIGFBinding(ProteoglycanRetention):
    source = "Assume IGFBP5 1/(U T) encounter and 4 T residence, also for matrix docking."


class IGFPartition(Component):
    source = "Allow two loaded carrier pools per T across matrix docking and ligand release."
    loaded: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(loaded, capacity=ceiling * loaded, grant=proportional)


carrier, loaded, retained = states = tuple(cell.stock(cytosol, name, U) for name in (
    "outside_igfbp2", "outside_igf1_igfbp2", "surface_hs_igfbp2_igf1",
))
parts: tuple[Component, ...] = (
    IGFPartition(loaded=loaded),
    LocalIGFBinding(core=carrier, partner=released, bound=loaded).named("igfbp2_capture"),
    LocalIGFBinding(core=loaded, partner=original, bound=retained).named("igfbp2_retention"),
)
# Compare IGF1R occupancy and FGF2 capture across closed carrier
# pulses. Add loaded + retained to ligand totals, retained to HS.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
