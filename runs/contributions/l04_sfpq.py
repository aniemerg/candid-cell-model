"""R-HSA-8849463 and PMID 19439179. Human cell-line work supports
BRK association, C-terminal SFPQ tyrosine phosphorylation and
redistribution. Borrow binding and localization direction for a
conditional nuclear cohort only. Restrict to the first effective
transfer, with one phosphate retained and remaining sites unresolved.
Assume that mark permits cytosolic redistribution. No downstream
signaling effect assigned. Other complex members implicit.

Compare equal nuclear PTK6 and Sam68 with and without eligible SFPQ
for Sam68 commitment and CD44 delivery. Include docked in both
protein balances and cytosolic plus nuclear marked in phosphate
accounting. No nuclear return over the short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l04_slm1 as prior
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SfpqMark(prior.Slm1Mark):
    source = "Assume the SLM1 transfer scale of 1 T at unit ATP."


class SfpqRedistribution(Component):
    source = "Assume 2 T redistribution after phosphorylation, slower than unit ATP transfer."
    nuclear: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    exchange = parameter(0.5 / T, nonnegative=True)
    shift = flow(source=nuclear, target=distal, rate=exchange * nuclear, publish_total=True)


free = cell.stock(nucleus, "available_sfpq", U)
docked = cell.stock(nucleus, "ptk6_sfpq", U)
marked = cell.stock(nucleus, "sfpq_py", U)
distal = cell.stock(cytosol, "redistributed_sfpq_py", U)
parts: tuple[Component, ...] = (
    # Match 2/(U T) SLM1 docking and 0.5/T release.
    CapPartner(cap=free, partner=prior.shared.kinase, occupied=docked).named("ptk6_sfpq_capture"),
    Access(pool=docked).named("ptk6_sfpq_access"),
    SfpqMark(bound=docked, marked=marked, kinase=prior.shared.kinase, atp=prior.atp_c, adp=prior.adp_c),
    SfpqRedistribution(nuclear=marked, distal=distal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, docked, marked, distal)}
