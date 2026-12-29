"""Supply assembled coats to the same NPHP5 and Rabin8 branches.

Compare entry under BBS9-limited and balanced pulses with preassembled
waiting coats initially absent. Count each BBS2 in free, paired, core, newly assembled, LZTFL1-bound,
waiting, Rabin8-bound, ciliary or receptor-bound material. Existing
trafficking returns empty coats intact. Upstream chaperone processing
is complete on input, with no new protein supply over this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoatAssembly(Component):
    source = (
        "R-HSA-5624125. PMID 22500027 supports BBS7:BBS2 followed by "
        "BBS9 capture. PMID 24026985 includes BBIP1 in the complete coat. "
        "Assume one copy each and represent BBS1/4/5/8/18 as matched "
        "remaining inputs, without implying a stable pentamer. Ignore "
        "dissociation and use the NPHP5 unit encounter scale of 1 T "
        "for each stage at unit partners."
    )
    two: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    nine: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    stabilize = parameter(1 / (U * T), nonnegative=True)
    complete = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * two * seven,
                 per_cycle=[spend(1, two), spend(1, seven), form(1, pair)])
    recruit = cycle(rate=stabilize * pair * nine,
                    per_cycle=[spend(1, pair), spend(1, nine), form(1, core)])
    finish = cycle(rate=complete * core * complement,
                   per_cycle=[spend(1, core), spend(1, complement), form(1, coat)], publish_extent=True)


two, seven, nine, pair, core, complement = (
    cell.stock(cytosol, name, U) for name in (
        "folded_bbs2", "folded_bbs7", "free_bbs9", "bbs2_bbs7",
        "bbs2_bbs7_bbs9", "bbs1_4_5_8_18_sets",
    )
)
assembled = cell.stock(cytosol, "assembled_bbsome_before_gate", U)
route = CoatAssembly(two=two, seven=seven, nine=nine, pair=pair, core=core,
                     complement=complement, coat=assembled)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (two, seven, nine, pair, core, complement, assembled)}
