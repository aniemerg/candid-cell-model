"""PMID 19641227. Blom7 alpha binds PRPF19 and promotes splicing
in HeLa nuclear extracts. Test the authors' proposed recruitment
role at the existing NTC addition step. Specific B-act stage,
one KHDC4 per tetramer and immediate release are assumptions.
No specific alternative splice site inferred.

At fixed B-act III input vary nuclear Blom7 for B-act IV and
DHX16 release. Count KHDC4 free or docked. Include one PRPF19
tetramer in docked and each committed particle until ILS recycling.
Both routes consume the same single SYF2 allotment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_priming as stage
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class AssistedNtc(Component):
    source = "Assume 0.25 T unit-partner assembly versus 0.5 T unassisted to represent facilitation."
    docked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    fourth: Stock = reads_amount(U)
    syf2: Stock = reads_amount(U)
    capture = parameter(4 / (U * U * T), nonnegative=True)
    commit = cycle(rate=capture * third * docked * syf2,
                   per_cycle=[move(1, third, fourth), move(1, docked, released), spend(1, syf2)],
                   publish_extent=True)


free = cell.stock(nucleus, "khdc4_blom7_alpha", U)
held = cell.stock(nucleus, "blom7_prpf19_complex", U)
parts: tuple[Component, ...] = (
    # Borrow 0.5 T unit capture and 2 T residence from SART3-scale assembly.
    CapPartner(cap=stage.tetramer, partner=free, occupied=held).named("blom7_capture"),
    *(Access(pool=s, ceiling=5 / T).named("blom7_access_" + key) for key, s in (
        ("ntc", stage.tetramer), ("bound", held), ("syf2", stage.syf2), ("third", stage.late),
    )),
    AssistedNtc(docked=held, released=free, third=stage.late, fourth=stage.fourth, syf2=stage.syf2),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
