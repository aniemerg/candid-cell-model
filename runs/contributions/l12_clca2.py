"""PMID 29758025. Human CLCA2 associates with ORAI1 and STIM1
and enhances store-operated calcium entry. Test longer open residence
as one explanation. Keep per-channel flux unchanged. Chloride moves
via existing calcium-sensitive ANO1, with no new chloride pathway.

In the l01_efhb pulse compare equal ORAI1 and depleted stores with
and without surface CLCA2. Follow SERCA uptake and ANO1 flux. Sum
both open states in current and channel totals. Each protected unit
holds one ORAI1 hexamer, one STIM1 set, one EFHB set and one CLCA2
contact. Bath calcium lost equals cytosolic gain for this flow.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_efhb import bath, calcium, conducting
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StoreContact(BAF45Binding):
    source = (
        "Assume one effective contact per open channel. Borrow 1/(U T) "
        "association and 2 T residence from STIM1 assembly. Require "
        "release before closure. Hold surface CLCA2 supply fixed."
    )


class RetainedEntry(Component):
    source = "Use l01_efhb passage 0.15/(U T) for the occupied subset with fixed inward drive."
    held: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    passage = parameter(0.15 / (U * T), nonnegative=True)
    admit = flow(source=outside, target=cyt, rate=passage * held * outside, publish_total=True)


surface = cell.stock(cytosol, "clca2_surface_contacts", U)
protected = cell.stock(cytosol, "clca2_stim1_efhb_orai1", U)
parts: tuple[Component, ...] = (
    Access(pool=conducting).named("open_orai1_access"),
    StoreContact(scaffold=conducting, partner=surface, assembled=protected),
    RetainedEntry(held=protected, outside=bath, cyt=calcium),
)
start: dict[Stock, Quantity] = {surface: 0 * U, protected: 0 * U}
