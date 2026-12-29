"""MAR02786, P33121 RHEA:33652. Mouse heart membrane data
(PMC4513998) support ACSL1 use of linoleate and outer mitochondrial
localization. Assume cytosol-facing activation for the human cell.
Account for matrix delivery separately through carnitine exchange.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_linoleate import c18
from runs.contributions.l05_pnpla2 import ligase, atp_c, amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oleoyl import ReversiblePair, carrier, carnitine, coa, cpt1, cpt2, cyt_coa, inner
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class LongAcidActivation(Component):
    source = (
        "Borrow palmitate dilute coefficient from l05_pnpla2. "
        "Assume low combined occupancy and buffered Mg. No mouse "
        "substrate preference assigned to human ACSL1."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    k = parameter(1 / (U * U * U * T), nonnegative=True)
    activate = cycle(rate=k * enzyme * acid * free * atp,
                     per_cycle=[spend(1, acid), move(1, free, acyl), move(1, atp, amp),
                                form(1, ppi)], publish_extent=True)


acid = cell.stock(cytosol, "linoleate", U)
acyl = cell.stock(cytosol, "linoleoyl_coa", U)
outer = cell.stock(cytosol, "linoleoylcarnitine", U)
ester = cell.stock(matrix, "linoleoylcarnitine", U)
parts: tuple[Component, ...] = (
    LongAcidActivation(enzyme=ligase, acid=acid, free=cyt_coa, acyl=acyl, atp=atp_c, amp=amp, ppi=ppi),
    ReversiblePair(sites=cpt1, left=acyl, cosubstrate=carnitine,
                   right=outer, coproduct=cyt_coa).named("cpt1_linoleoyl"),
    ReversiblePair(sites=carrier, left=outer, cosubstrate=inner,
                   right=ester, coproduct=carnitine).named("cact_linoleoyl"),
    ReversiblePair(sites=cpt2, left=ester, cosubstrate=coa,
                   right=c18, coproduct=inner).named("cpt2_linoleoyl"),
    Access(pool=outer).named("outer_linoleoylcarnitine_access"),
    Access(pool=ester).named("matrix_linoleoylcarnitine_access"),
    Access(pool=c18).named("matrix_linoleoyl_coa_access"),
)
# Net delivery returns cytosolic CoA and spends matrix CoA plus
# one cytosolic ATP to AMP and PPi before VLCAD entry.
start: dict[Stock, Quantity] = {s: 0 * U for s in (acid, acyl, outer, ester)}
