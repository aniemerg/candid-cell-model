"""A neuronal CLOCK output competes for ER delivery of precursor chains.

R-HSA-5663165 and S0092867400809599. Transfer mouse SCN and E-box
reporter evidence to a conditional AVP-expressing neuron. Select the
BMAL1 S90 and CLOCK T451/T461 competent fraction of the existing dimer.
No further phosphate transfer. Resolve positive occupancy only, with
PER feedback on the shared free dimer implicit. Use P01185 precursor
architecture and stop at signal-cleaved proprotein. Do not equate this
intracellular chain with mature ligand supplied to renal V2 receptors.

Compare 0 and 0.001 U responsive promoter from residual Pol II weight
at equal dimer. Follow SIRT1 site capture, shared ribosome use and
Sec61 occupancy. Each footprint holds one dimer. Count one chain in
targeted, bound and cleaved forms. Each cleavage returns one channel
and one signal fragment. Assume rapid targeting and stable ER products.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr, l05_preprogip as er
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_clock import clock_bmal1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class AvpSite(PromoterBinding):
    source = "R-HSA-5663165. Borrow accessible site binding 1/(U T) and 2 T residence."


class AvpOutput(MNTTemplate):
    source = "S0092867400809599. Assume rapid processing and export per productive completion."


class AvpTransit(er.GipSignalRemoval):
    source = "P01185. Borrow preproGIP Sec61 1/(U T) loading and SPC 1/T with 1 U midpoint."


vacant = cell.stock(nucleus, "avp_clock_site", U)
bound = cell.stock(nucleus, "avp_clock_bmal1", U)
message, inactive, engaged, cargo, occupied, signal, processed = (
    cell.stock(cytosol, "avp_" + key, U) for key in (
        "mrna", "inactive_mrna", "ribosomes", "targeted_precursor", "sec61", "signal", "er_proprotein",
    )
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (vacant, bound, message, inactive, engaged, cargo, occupied, signal, processed)
}
parts: tuple[Component, ...] = (
    AvpSite(free=clock_bmal1, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    AvpOutput(productive=ac.productive, actb=tx.actb_available,
              aldh2=tx.aldh2_available, available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("avp_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_preproavp"),
    AvpTransit(cargo=cargo, channel=er.site, occupied=occupied, enzyme=er.active,
               processed=processed, signal=signal),
)
