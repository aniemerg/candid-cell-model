"""P54198. Vogt et al., JBC S0021925824021057, support ASF1A
delivery of H3.3-H4 dimers to HIRA-UBN1 and release during DNA
engagement. Treat the supplied HIRA sets as CABIN1-competent.
Retain dimer accounting as in l07_daxx. Lump tetramer pairing and
DNA engagement into commitment to the existing delivery pool.
Recycle ASF1A at that boundary. No claim of release before DNA binding.

At fixed soluble H3.3-H4 and H3.1-H4 vary HIRA. Capture competes
with DAXX for the former and with the CAF-1 branch for ASF1A.
Count one ASF1A and one variant dimer in transit. HIRA receives
that same dimer before direct or CHD2-assisted deposition returns
one K9 position. Only the existing free ASF1A route turns over.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_asf1a import free
from runs.contributions.l07_daxx import variant, hira, hira_bound
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class AsfVariant(NucleosomeContact):
    source = "Borrow ASF1A-H3.1 1/(U T) capture. Assume reversible 2 T dwell without HIRA."


class HiraTransfer(Component):
    source = "Borrow 1/(U T) CAF-1 handoff. Assume one available HIRA binding unit per dimer."
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    recipient: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    commit = cycle(rate=transfer * loaded * recipient,
                   per_cycle=[move(1, loaded, free), move(1, recipient, cargo)], publish_extent=True)


transit = cell.stock(nucleus, "asf1a_h33_h4", U)
parts: tuple[Component, ...] = (
    AsfVariant(reader=free, free=variant, bound=transit),
    HiraTransfer(loaded=transit, free=free, recipient=hira, cargo=hira_bound),
    RemodelerAccess(pool=transit).named("asf1a_variant_access"),
    RemodelerAccess(pool=hira).named("free_hira_cargo_access"),
)
start: dict[Stock, Quantity] = {transit: 0 * U}
