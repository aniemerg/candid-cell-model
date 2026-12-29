"""R-HSA-9925719, P0DPK3 and PMIDs 29856954/29856955.

Use a signal-bearing NOTCH2NLB transcript. Reuse targeted precursor
translation, SEC61 and signal peptidase as for preproGIP. Resolve
reduced availability of same-cell DLL1 by temporary association with
its precursor. Retention before delivery is a localization hypothesis
for the observed change in accessible ligand. No trans activation of
the cell by its own DLL1. Compare MIB2 tagging and dynamin use after
release at equal DLL1 translation.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l05_preprogip as sp, l06_dll1 as delta, translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_vapa import PseudogeneCapture
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DllRetention(PseudogeneCapture):
    source = (
        "Assume one processed NOTCH2NLB per accessible DLL1 precursor. "
        "Use only the 1/(U T) binding and 1/T release law. The loaded "
        "port denotes free intracellular protein."
    )


class LocalExit(Component):
    source = "Lump subsequent trafficking and secretion over 2 T as for DLL1 surface delivery."
    protein: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    deliver = flow(source=protein, target=outside, rate=transit * protein, publish_total=True)


message, inactive, engaged, targeted, occupied, signal, processed, held, outside = (
    cell.stock(cytosol, "notch2nlb_" + key, U) for key in (
        "message", "short_tail", "engaged", "targeted", "sec61", "signal_peptide",
        "processed", "dll1_precursor", "extracellular",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("notch2nlb_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=targeted).named("translate_notch2nlb"),
    sp.GipSignalRemoval(cargo=targeted, channel=sp.site, occupied=occupied, enzyme=sp.active,
                        processed=processed, signal=signal).named("notch2nlb_signal_removal"),
    DllRetention(loaded=processed, target=delta.precursor, held=held),
    Access(pool=processed).named("notch2nlb_access"),
    LocalExit(protein=processed, outside=outside),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    message, inactive, engaged, targeted, occupied, signal, processed, held, outside,
)}
