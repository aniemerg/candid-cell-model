"""Q63HR2 RHEA:10684. Compare PIP3 available to ARAP2 at matched
insulin and IRS1 with or without TNS2. One IRS1 in each state, one
phosphate in each marked state and one PI3K in the docked state.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share,
)
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_insr import active as receptor
from runs.contributions.l06_tek import path, pip3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_pdgfra import EffectorBinding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InsulinDockingSite(Component):
    source = (
        "PMID 23401856, muscle cell work supports IRS1 Y612 as a TNS2 "
        "substrate. Consider early phosphorylation cycles before IRS1 "
        "turnover. Assume p85 shields the bound site and other IRS1 sites "
        "are unavailable. Borrow PDGFRA docking and TEK lipid activity. "
        "Assume unit marking and removal hazards at unit inputs. Buffer "
        "water and proton. TNS2 amount includes membrane recruitment."
    )
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    marking = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(marked, capacity=ceiling * marked, grant=proportional)
    kinase_access = share(available, capacity=ceiling * available, grant=proportional)
    mark = cycle(rate=marking * kinase * bare * atp,
                 per_cycle=[move(1, bare, marked), move(1, atp, adp)])
    erase = cycle(rate=removal * phosphatase * marked,
                  per_cycle=[move(1, marked, bare), form(1, pi)], publish_extent=True)
    signal = cycle(rate=path.conversion * bound * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


active, bare, marked, bound = (
    cell.stock(cytosol, name, U) for name in (
        "membrane_active_tns2", "irs1_available", "irs1_py612", "irs1_py612_pi3k",
    )
)
parts: tuple[Component, ...] = (
    InsulinDockingSite(kinase=receptor, phosphatase=active, bare=bare, marked=marked,
                       available=free, bound=bound, lipid=pip2, product=pip3,
                       atp=atp_c, adp=adp_c, pi=phosphate_c),
    EffectorBinding(site=marked, free=free, bound=bound).named("irs1_pi3k"),
    synthesis(active, 0 * U / T, source="Optional initial TNS2 pulse."),
    degradation(active, 0.1 / T, source="Assume ten unit-input removal intervals."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, bare, marked, bound)}
