"""PMID 25467444, HeLa scaRNA localization and TCAB1 folding.
TCP1 and CCT4 contribute through l01_cct5 and l01_cct4 assembled
slots. A folded nuclear TCAB1 captures one mature U93 RNP for
Cajal body residence. Model the alternative nucleolar localization
as reversible partition. Do not assign specific coilin binding
or compete directly with SMN for an unverified common site.

Compare nucleolar U93 and ACTB folding as late TCP1 supply varies.
Count one occupied ring during folding, one TCAB1 on localized
U93 and one conserved guide across three nuclear states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_folding import cct
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class GuideTargeting(Component):
    source = (
        "Assume 1 T capture at unit partners and 2 T folding at unit ATP. "
        "Use four exchanged ATP per productive cycle as for GNB1, "
        "with unchanged resident ADP. Assume 1 T import, 2 T retention "
        "in either destination and equal access hazards at unit TCAB1."
    )
    chain: Stock = reads_amount(U)
    cage: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    nucleolar: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    folding = parameter(0.5 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    target = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * chain * cage, per_cycle=[move(1, chain, held), spend(1, cage)])
    mature = cycle(rate=folding * held * atp, per_cycle=[
        move(1, held, folded), form(1, cage), move(4, atp, adp), form(4, pi),
    ], publish_extent=True)
    enter = flow(source=folded, target=factor, rate=transit * folded)
    direct = cycle(rate=target * factor * guide,
                   per_cycle=[move(1, guide, localized), spend(1, factor)], publish_extent=True)
    detach = cycle(rate=escape * localized, per_cycle=[move(1, localized, guide), form(1, factor)])
    divert = flow(source=guide, target=nucleolar, rate=transit * guide)
    recycle = flow(source=nucleolar, target=guide, rate=escape * nucleolar)


chain, held, folded = cyt = tuple(cell.stock(cytosol, "tcab1_" + name, U)
                                  for name in ("nascent", "cct", "folded"))
factor, guide, localized, nucleolar = nuc = tuple(cell.stock(nucleus, name, U) for name in (
    "folded_tcab1", "mobile_u93_rnp", "cajal_tcab1_u93", "nucleolar_u93",
))
parts: tuple[Component, ...] = (
    GuideTargeting(chain=chain, cage=cct, held=held, folded=folded, atp=atp_c, adp=adp_c,
                   pi=phosphate_c, factor=factor, guide=guide, localized=localized, nucleolar=nucleolar),
    Access(pool=guide).named("u93_destinations"),
    Access(pool=chain).named("nascent_tcab1_access"),
    Access(pool=factor).named("nuclear_tcab1_access"),
    synthesis(chain, 0 * U / T, source="Optional new TCAB1 input."),
    degradation(chain, 0.5 / T, source="Assume orphan loss competes on the 2 T folding scale."),
    degradation(factor, 0.05 / T, source="Assume 20 T free folded lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in cyt + nuc}
