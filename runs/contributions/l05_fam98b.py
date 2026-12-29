"""Q52LJ0 (TSLIG3B/FAM98B), PMID 21311021 and PMC8668186 Fig 1B.
Human CGI-99 and FAM98B form a heterodimer. Couple that pair to
DDX1 and RTCB recruitment without a stable isolated trimer. ASW
can be omitted for core assembly. Count one each in this subset.
No ATP cost for DDX1 binding alone. Leave ligation and renewal
with the existing RTCB model.

Replace pre-grouped scaffold input with equal DDX1 and CGI-99
and vary FAM98B. Compare Mn capture and TSEN product ligation.
The pair retains both partners. Each new apo unit and all later
states retain four chains through holoenzyme retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_rtcb_assembly import rtcb, apo
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class LigaseCore(Component):
    source = "Borrow 1 T unit-input assembly and assume 2 T free heterodimer residence."
    fam: Stock = reads_amount(U)
    cgi: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=on * fam * cgi, per_cycle=[spend(1, fam), spend(1, cgi), form(1, pair)])
    split = cycle(rate=off * pair, per_cycle=[spend(1, pair), form(1, fam), form(1, cgi)])
    finish = cycle(rate=assembly * pair * helicase * ligase,
                   per_cycle=[spend(1, pair), spend(1, helicase), spend(1, ligase), form(1, core)],
                   publish_extent=True)


fam, cgi, pair, ddx1 = (cell.stock(nucleus, name, U) for name in (
    "free_fam98b", "free_cgi99", "fam98b_cgi99", "free_ddx1",
))
parts: tuple[Component, ...] = (
    LigaseCore(fam=fam, cgi=cgi, pair=pair, helicase=ddx1, ligase=rtcb, core=apo),
    Access(pool=rtcb).named("unassembled_rtcb_access"),
    Access(pool=pair).named("fam98b_cgi99_access"),
    *(rule for s, name in ((fam, "fam98b"), (cgi, "cgi99"), (ddx1, "ddx1")) for rule in (
        Access(pool=s).named(name + "_access"),
        synthesis(s, 0 * U / T, source="Optional free nuclear partner delivery."),
        degradation(s, 0.1 / T, source="Assume 10 T free lifetime with protection on binding."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (fam, cgi, pair, ddx1)}
