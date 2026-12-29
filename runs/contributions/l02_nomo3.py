"""Build optional new BOS sets at the cytosolic ER boundary.

R03 CPX-8021 and CPX-8023 rosters share Q969V3 and Q9BVK8. Count
one functional amount of each partner, not molecular ratios (all zero
markers unresolved). Existing NOMO1 capacity is already assembled and
not part of this pulse. No inference about other endogenous isoforms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l02_bos as bos, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BosAssembly(Component):
    source = (
        "PMC2924024, Nicalin/NOMO/TMEM147 association and stabilization in "
        "human cells. Assume both variants require the same two partners. "
        "Collapse assembly order into irreversible completion over 4 T "
        "with implicit PAT and GEL. Symmetric 1 U/T at unit inputs "
        "isolates partner availability without claiming a preference."
    )
    nicalin: Stock = reads_amount(U)
    tmem: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    k1 = parameter(1 / (U * U * T), nonnegative=True)
    k3 = parameter(1 / (U * U * T), nonnegative=True)
    make_one = cycle(
        rate=k1 * nicalin * tmem * one,
        per_cycle=[spend(1, nicalin), spend(1, tmem), spend(1, one), form(1, first)],
        publish_extent=True,
    )
    make_three = cycle(
        rate=k3 * nicalin * tmem * three,
        per_cycle=[spend(1, nicalin), spend(1, tmem), spend(1, three), form(1, third)],
        publish_extent=True,
    )


class NomoThreeDocking(Component):
    source = (
        "CPX-8023 Description (inferred). Borrow l02_bos recruitment and "
        "completion in arbitrary units from the NOMO1 route. Both use "
        "its existing targeted ribosome allocation. Count attempts only."
    )
    targeted: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=recruitment * targeted * available,
                    per_cycle=[spend(1, targeted), spend(1, available), form(1, docked)])
    complete = cycle(rate=turnover * docked,
                     per_cycle=[spend(1, docked), form(1, available), form(1, free)],
                     publish_extent=True)


nicalin = cell.stock(cytosol, "er_free_nicalin", U)
tmem = cell.stock(cytosol, "er_free_tmem147", U)
one = cell.stock(cytosol, "er_free_nomo1", U)
three = cell.stock(cytosol, "er_free_nomo3", U)
available = cell.stock(cytosol, "er_ready_bos_8023", U)
docked = cell.stock(cytosol, "er_bos_8023_ribosomes", U)
assembly = BosAssembly(nicalin=nicalin, tmem=tmem, one=one, three=three,
                       first=bos.available, third=available)
routing = NomoThreeDocking(targeted=bos.targeted, available=available, docked=docked, free=tr.free)
parts: tuple[Component, ...] = (assembly, routing)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nicalin, tmem, one, three, available, docked)}
