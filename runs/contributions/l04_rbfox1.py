"""PMID 22044765. Fox-1/2 reporter evidence and human SCN8A RNA
support 18A selection. Use the reported HEK-cell NMD sensitivity of
18N as an assumption in an optional neuronal cohort. Track only the
choice between these two forms. Export implicit. At fixed precursor
vary nuclear RBFOX1 for 18N surveillance and ER alpha supply. Include
each committed precursor in both its factor and RNA totals. Each
completed 18A chain yields one ER subunit before COPII recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l04_rbfox2 as fox, l10_upf3b as nmd, l12_nav16 as channel, translation as tr
from runs.nuclear_inventory import cell, nucleus
from runs.expression_inventory import cytosol


class AlternativeEnd(Component):
    source = (
        "Assume a 1 T unassisted 18N choice competing with matched "
        "RBFOX1/2 commitments on the FGFR2 scale. Pool export and "
        "first premature termination in candidate delivery."
    )
    pre: Stock = reads_amount(U)
    candidate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    choose = flow(source=pre, target=candidate, rate=turnover * pre)


factor, pre, first, second = (
    cell.stock(nucleus, key, U) for key in ("free_rbfox1", "scn8a_pre", "rbfox1_scn8a", "rbfox2_scn8a")
)
message = cell.stock(cytosol, "scn8a_18a", U)
busy = cell.stock(cytosol, "scn8a_ribosomes", U)
parts: tuple[Component, ...] = (
    fox.Access(pool=pre).named("scn8a_pre_access"),
    AlternativeEnd(pre=pre, candidate=nmd.message),
    *(fox.FoxChoice(free=reader, pending=pre, bound=held, ready=message,
                    capture=1 / (U * T), release=1 / T).named(name)
      for reader, held, name in ((factor, first, "rbfox1_scn8a"), (fox.free, second, "rbfox2_scn8a"))),
    # Assume five ACTB elongation intervals for the longer pore subunit.
    tr.Translation(message=message, free=tr.free, engaged=busy, product=channel.alpha,
                   turnover=0.2 / T).named("scn8a_translation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, pre, first, second, message, busy)}
