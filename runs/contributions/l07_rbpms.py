"""An RBPMS-sensitive fraction of transcription after SMAD2 activation.

Q93062 IDA 593948–9, PMID 17099224. In human cell reporter assays the
RBPMS effect required TGF-beta signaling and SMAD4. Use a 3TP-like
reporter weight as the supported target, without assigning that effect
to an endogenous gene. Model the observed increased nuclear accumulation
as increased net import of the shared SMAD2–SMAD4 pool. This effective
approximation omits a possible earlier effect on phosphorylation. RBPMS
is not assumed to bind DNA or remain in the imported complex.

Compare an equal active TGFBR1 pulse with or without 1 U cytosolic RBPMS.
Nuclear and promoter-bound forms retain SMAD4 and both phosphates on
SMAD2. No new ATP is charged for those marks. Export returns intact pairs.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_mnt, l04_nkx28, l10_tgfbr1 as signal, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SmadPartition(Component):
    source = (
        "PMID 17099224. Assume balanced 2 T mean residence in either compartment "
        "and a twofold import increment at 1 U RBPMS in the dilute regime."
    )
    factor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    entry = parameter(0.5 / T, nonnegative=True)
    gain = parameter(1 / U, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=available, target=imported, rate=entry * available * (1 + gain * factor))
    leave = flow(source=imported, target=available, rate=exit_rate * imported)


class ReporterBinding(l04_nkx28.PromoterBinding):
    source = "Assume permissive DNA-binding partners and AFP-like chromatin gating."


class ReporterOutput(l04_mnt.MNTTemplate):
    source = "PMID 17099224. Model responsive output within 0.001 U background weight."


rbpms = cell.stock(cytosol, "available_rbpms", U)
imported = cell.stock(nucleus, "nuclear_smad2_smad4", U)
vacant = cell.stock(nucleus, "smad_reporter_vacant", U)
occupied = cell.stock(nucleus, "smad_reporter_bound", U)
message = cell.stock(nucleus, "smad_reporter_rna", U)
start: dict[Stock, Quantity] = {
    rbpms: 0 * U, imported: 0 * U, vacant: 0.001 * U, occupied: 0 * U, message: 0 * U,
}
transport = SmadPartition(factor=rbpms, available=signal.bound, imported=imported)
binding = ReporterBinding(
    free=imported, vacant=vacant, bound=occupied, opened=ac.opened, closed=ac.closed,
)
output = ReporterOutput(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=occupied, message=message,
)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=signal.bound).named("smad2_pair_access"),
    RemodelerAccess(pool=imported).named("nuclear_smad2_pair_access"), transport, binding, output,
)
