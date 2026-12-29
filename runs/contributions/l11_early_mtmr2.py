"""Early lipid branching before Rab7 maturation.

With equal MTMR2 pulses compare PI3P available for SARA and PI5P
delivered to PIP4Ks. Count one lipid per intermediate, one ATP
per 5-phosphorylation and one Pi liberated per 3-hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l03_mtmr6 import kinase, bis, five, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_inpp4a import product, gtp
from runs.contributions.l11_inpp5f import cleared as base
from runs.contributions.l11_mtmr2 import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlyBranch(Component):
    source = (
        "R-HSA-1676105. PMID 21372139 implicates Ser58 state in MTMR2 "
        "early endosome targeting in cultured cells. Assume reversible "
        "redistribution of competent enzyme at 0.5/T each way absorbing "
        "phosphoregulation, protected while recruited. Assume free "
        "endosomal PIKfyve rapidly samples both membranes at l03_mtmr6 "
        "activity. Borrow l11_mtmr2 competing substrate rates without "
        "MTMR5, l11_inpp4a Rab7 maturation for surviving lipids. Water buffered."
    )
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    late_pair: Stock = reads_amount(U)
    late_remaining: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    arrival = parameter(0.5 / T, nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    add = parameter(1 / (U * U * T), nonnegative=True)
    remove = parameter(1 / T, nonnegative=True)
    mature = parameter(1 / (U * T), nonnegative=True)
    recruit = flow(source=mobile, target=local, rate=arrival * mobile)
    return_enzyme = flow(source=local, target=mobile, rate=departure * local)
    write = cycle(rate=add * writer * mono * donor,
                  per_cycle=[move(1, mono, pair), move(1, donor, released)])
    _hazard = remove * local / (mono + pair + 1 * U)
    erase = cycle(rate=_hazard * pair, per_cycle=[move(1, pair, remaining), form(1, pi)],
                  publish_extent=True)
    strip = cycle(rate=_hazard * mono, per_cycle=[move(1, mono, base), form(1, pi)])
    carry_pair = flow(source=pair, target=late_pair, rate=mature * rab * pair)
    carry_five = flow(source=remaining, target=late_remaining, rate=mature * rab * remaining)


local, pair, remaining = (cell.stock(cytosol, "early_endosomal_" + name, U)
                                for name in ("mtmr2", "pi35p2", "pi5p"))
parts: tuple[Component, ...] = (
    Access(pool=enzyme).named("mobile_mtmr2_access"),
    # Early PI(3,5)P2 is drawn here and by assembled FIG4 in l11_early_fig4.
    Access(pool=pair).named("early_endosomal_pi35p2_access"),
    EarlyBranch(mobile=enzyme, local=local, writer=kinase, mono=product, pair=pair,
                remaining=remaining, base=base, late_pair=bis, late_remaining=five,
                rab=gtp, donor=atp_c, released=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (local, pair, remaining)}

