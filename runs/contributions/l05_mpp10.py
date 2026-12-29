"""O00566 Q96G21, PMID 12655004. Human MPP10 binds ribosome
biogenesis factors IMP3 and IMP4 directly. Resolve the nuclear
trimer, assuming IMP4 loads first in this pulse and nucleolar
accumulation is rapid. Distinguish IMP3 from IGF2BP3. Recruit
only to a U3-bearing precursor in the early processing pathway.

Supply a 47S-bound set awaiting this trimer in place of the same
amount of l05_rrp36.waiting. At fixed IMP4 vary MPP10 and follow
RRP36 usage and A1 cleavage. Count one each from complete trimer
through processome reuse and one IMP4 and MPP10 in the pair.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_rrp36 import waiting
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Mpp10Recruitment(Component):
    source = "Assume 1 T per assembly step at unit inputs. Match RRP36 recruitment for trimer capture."
    mpp10: Stock = reads_amount(U)
    imp4: Stock = reads_amount(U)
    imp3: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(4 / (U * T), nonnegative=True)
    pair_up = cycle(rate=binding * mpp10 * imp4,
                    per_cycle=[spend(1, mpp10), spend(1, imp4), form(1, pair)])
    finish = cycle(rate=binding * pair * imp3, per_cycle=[move(1, pair, trimer), spend(1, imp3)])
    load = cycle(rate=recruitment * trimer * partial,
                 per_cycle=[move(1, partial, assembled), spend(1, trimer)], publish_extent=True)


mpp10, imp3, imp4, pair, trimer, partial = (cell.stock(nucleus, name, U) for name in (
    "free_mphosph10", "free_u3_imp3", "free_u3_imp4", "mpp10_imp4", "mpp10_imp3_imp4",
    "precursor_waiting_for_mpp10_rrp36",
))
parts: tuple[Component, ...] = (
    Mpp10Recruitment(mpp10=mpp10, imp4=imp4, imp3=imp3, pair=pair, trimer=trimer,
                     partial=partial, assembled=waiting),
    *(rule for s, name in ((mpp10, "mpp10"), (imp3, "u3_imp3"), (imp4, "u3_imp4")) for rule in (
        Access(pool=s).named(name + "_access"),
        synthesis(s, 0 * U / T, source="Optional nuclear subunit arrival."),
        degradation(s, 0.1 / T, source="Borrow RRP36 10 T free lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mpp10, imp3, imp4, pair, trimer, partial)}
