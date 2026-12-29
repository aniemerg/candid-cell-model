"""Weak NICD1 coactivation by MAML3 at the shared HES1 template.

Q96JK9, PMC135662. Mammalian HES1 reporter and ankyrin binding
assays distinguish poor MAML3 response to NOTCH1 from stronger
coactivators. Lump both effects in a smaller productive increment.
No endogenous fold change inferred. At fixed NICD1 and MAML2 compare a
MAML3 pulse with none, following HES1 translation and self-occupancy.
The weak coactivator may displace a stronger one. Count free and bound
ternaries once each in NICD1, RBPJ and MAML3 and only bound in promoter
balance. Reuse MAML2 export and decay without a second processing sink.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, reads_amount
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l07_maml2 as m
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class WeakHesInduction(Component):
    source = "Assume one fifth the MAML2 increment over vacant promoter weight."
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    produce = flow(source=external("implicit_nucleotides"), target=rna,
                   rate=1.2 * ac.elongation.turnover * productive * ac.recruitable.of(bound, opened, closed)
                   / (actb + aldh2 + 1 * U), publish_total=True)


maml, assembled, bound = (
    cell.stock(nucleus, key, U) for key in ("available_maml3", "nicd1_rbpj_maml3", "hes1_nicd1_rbpj_maml3")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (maml, assembled, bound)}
parts: tuple[Component, ...] = (
    pt.synthesis(maml, 0 * U / T, source="Conditional nuclear MAML3 input."),
    pt.degradation(maml, 0.1 / T, source="Assume 10 T unbound lifetime."),
    # Borrow MAML2 assembly kinetics to isolate reporter response.
    m.MamlSwitch(domain=m.n.domain, factor=m.n.rbpj, partner=maml, assembled=assembled,
                 eligible=m.n.eligible).named("maml3_recruitment"),
    m.HesContact(scaffold=m.hes.empty, partner=assembled, assembled=bound).named("hes1_maml3"),
    WeakHesInduction(bound=bound, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                     actb=m.tx.actb_available, aldh2=m.tx.aldh2_available, rna=m.hes.rna),
    *(RemodelerAccess(pool=s).named(f"maml3_access_{i}") for i, s in enumerate((maml, assembled))),
)
