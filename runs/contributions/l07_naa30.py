"""Route incoming UBE2M through NatC before NEDD8 loading.

PMID 37891180, human cell data implicate NatC in UBE2M protection
from UBR4-KCMF1. Track the acetylated cohort used by l09_dcun1d5.
Assume unprocessed molecules do not contribute to this competent pool.
Previously mature E2 returns directly after transfer without another
acetyl-CoA debit. With less NatC, precursor loss competes more effectively
with delivery to l09_ube2m.charge. This is an illustrative timing model.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, external, flow,
    form, move, parameter, reads_amount, reads_flow, spend,
)
from runs.contributions import l09_ube2m as e2
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import Synthesis, degradation, synthesis

supply, = (p for p in e2.parts if isinstance(p, Synthesis) and p.protein.key == e2.free.key)


class NascentE2(Component):
    source = "Redirect the full existing E2 supply in U/T upstream of maturation."
    delivery: Flow = reads_flow(U / T)
    precursor: Stock = reads_amount(U)
    redirect = control(target=delivery, replace=delivery.baseline * 0)
    birth = flow(source=external("implicit_protein_supply"), target=precursor,
                 rate=supply.rate, publish_total=True)


class NatCTransfer(Component):
    source = (
        "Q147X3, PMID 19398576 and 37891180. Borrow RHEA:50520 donor "
        "stoichiometry, proton buffered. Borrow NAA80 illustrative 1/T "
        "at unit enzyme and donor, lumping ribosome proximity."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    mature = cycle(rate=k * enzyme * precursor * acetyl,
                   per_cycle=[move(1, precursor, product), spend(1, acetyl), form(1, spent)],
                   publish_extent=True)


natc = cell.stock(cytosol, "active_naa30_natc", U)
nascent = cell.stock(cytosol, "nascent_ube2m", U)
parts: tuple[Component, ...] = (
    NascentE2(delivery=supply.produce, precursor=nascent),
    NatCTransfer(enzyme=natc, precursor=nascent, acetyl=donor, product=e2.free, spent=coa),
    RemodelerAccess(pool=nascent).named("nascent_ube2m_access"),
    degradation(nascent, 0.5 / T, source="Assume UBR-mediated loss fivefold faster than mature free E2."),
    synthesis(natc, 0.05 * U / T, source="Effective assembly with NAA35 and NAA38 at NAA80 supply scale."),
    degradation(natc, 0.05 / T, source="Borrow NAA80 20 T active lifetime."),
)
start: dict[Stock, Quantity] = {natc: 1 * U, nascent: 0 * U}
