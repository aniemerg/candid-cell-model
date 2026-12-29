"""PMID 32621609, human cells. CASC3 supports persistent EJC
communication with cytoplasmic NMD. Represent an eligible post-
termination RNA retaining an EJC before UPF3B arrives. Assume
release of CASC3 on handoff to the existing selected state. Only
this additional route withholds RNA from initiation while waiting.
No new nuclear assembly requirement or independent cap loss.

At matched UPF3B and RNA compare reader occupancy and surveillance
handoff across CASC3 pulses. Retained carries one CASC3, one reader
and one message. Failed retention restores translation eligibility.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l10_upf3b as selection
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PersistentJunction(Component):
    source = "Borrow unit-input UPF3B capture and assume 2 T for unassisted release."
    factor: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    upf: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * message * factor * reader,
                 per_cycle=[move(1, message, retained), spend(1, reader), spend(1, factor)])
    escape = cycle(rate=release * retained,
                   per_cycle=[move(1, retained, message), form(1, reader), form(1, factor)])
    handoff = cycle(rate=transfer * retained * upf,
                    per_cycle=[move(1, retained, selected), spend(1, upf), form(1, factor)],
                    publish_extent=True)


factor = cell.stock(cytosol, "available_casc3", U)
retained = cell.stock(cytosol, "casc3_ejc_candidate", U)
parts: tuple[Component, ...] = (
    Access(pool=retained).named("casc3_ejc_access"),
    Access(pool=selection.upf3b).named("casc3_upf3b_access"),
    PersistentJunction(factor=factor, reader=selection.ejc.free, message=selection.message,
                       retained=retained, upf=selection.upf3b, selected=selection.bound),
)
start: dict[Stock, Quantity] = {factor: 0.5 * U, retained: 0 * U}
