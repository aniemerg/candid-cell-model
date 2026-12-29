"""Q15543, Q15544, PMID 9695952 and doi:10.7554/eLife.30395.
Human TAF11:TAF13 histone-fold partners bind TBP. Follow assembly
of one pair with an available TBP equivalent and recruitment to a
matched inventory of other TFIID components excluding TAF2/7.
The order is illustrative. No premature TBP binding to DNA.
The downstream TAF2 and TAF7 route completes nuclear delivery.

At fixed TBP and other components compare equal TAF11 with low and
unit TAF13 RNA for free ribosomes, TAF2 commitment and TAF1 activity.
Count pair, ternary and downstream commitments in both TAF totals.
One TBP remains incorporated until active complex retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l04_taf27 as later, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class TbpPlacement(Component):
    source = "Assume 1 T placement at unit partners, as for TFIID completion."
    module: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=association * module * partners,
                 per_cycle=[move(1, partners, product), spend(1, module)], publish_extent=True)


def taf_supply(name):
    """Match the 4 T message lifetime and unit-rate synthesis of TAF2 and TAF7."""
    message, inactive, busy, protein = (
        cell.stock(cytosol, name + suffix, U)
        for suffix in ("_message", "_inactive", "_ribosomes", "_assembly_ready")
    )
    rules = (
        tr.MessageDecay(message=message, inactive=inactive).named(name + "_decay"),
        tr.Translation(message=message, free=tr.free, engaged=busy, product=protein).named("translate_" + name),
        Access(pool=protein).named(name + "_assembly_access"),
        degradation(protein, 0.05 / T, source="Borrow TFIID 20 T lifetime."),
    )
    return protein, rules, {s: 0 * U for s in (message, inactive, busy, protein)}


eleven, left, initial_left = taf_supply("taf11")
thirteen, right, initial_right = taf_supply("taf13")
pair, tbp, ternary, rest = (
    cell.stock(cytosol, name, U) for name in (
        "taf11_taf13", "available_tbp", "taf11_taf13_tbp", "tfiid_sets_without_tbp_taf2_7_11_13",
    )
)
parts: tuple[Component, ...] = (
    *left, *right,
    Access(pool=pair).named("taf11_13_access"),
    Access(pool=ternary).named("taf11_13_tbp_access"),
    # Assume 1 T unit capture and 2 T residence for either association.
    CapPartner(cap=eleven, partner=thirteen, occupied=pair, association=1 / (U * T)).named("taf11_13_pair"),
    CapPartner(cap=pair, partner=tbp, occupied=ternary, association=1 / (U * T)).named("taf11_13_tbp"),
    TbpPlacement(module=ternary, partners=rest, product=later.partial),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, tbp, ternary, rest)}
start.update(initial_left)
start.update(initial_right)
