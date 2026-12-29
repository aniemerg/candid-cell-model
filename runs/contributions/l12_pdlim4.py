"""P50479 isoform 1, PMID 19307596. RIL preferentially recognizes
active Src, facilitates PTPL1 action and releases inactive Src. Use
human SRC Tyr419 numbering. Assume access to the same active adhesion
FAK/SRC units as CBLC. Keep both proteins together and assume loss
of the activation phosphate prevents further paxillin marking over
the pulse. Buffer water and assume transient phosphatase visits.

Vary RIL with fixed MET drive and compare CBLC tagging and downstream
paxillin. Bound and inactive both retain one FAK/SRC unit. Bound alone
also holds RIL. Each inactivation releases one phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cadm4 import ptpn13
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_met_pxn import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SrcInactivation(Component):
    source = __doc__
    ril: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Match CBLC reference capture, escape and commitment at unit inputs.
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * ril * active, per_cycle=[move(1, active, held), spend(1, ril)])
    escape = cycle(rate=off * held, per_cycle=[move(1, held, active), form(1, ril)])
    reset = cycle(rate=activity * held * phosphatase, publish_extent=True,
                  per_cycle=[move(1, held, inactive), form(1, ril), form(1, pi)])


ril = cell.stock(cytosol, "available_pdlim4_isoform1", U)
held = cell.stock(cytosol, "pdlim4_fak_src", U)
inactive = cell.stock(cytosol, "fak_src_dephosphorylated_y419", U)
parts: tuple[Component, ...] = (
    SrcInactivation(ril=ril, active=enzyme, held=held, phosphatase=ptpn13, inactive=inactive, pi=phosphate_c),
    Access(pool=held).named("pdlim4_src_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ril, held, inactive)}
