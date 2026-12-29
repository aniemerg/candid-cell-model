"""Compare PIGB transfer during a CDH1 pulse at fixed Dol-P-Man supply.
Count one carrier returned per marked site. Sum both CDH1 forms before
first tail phosphorylation and merge them thereafter, retaining cumulative
O-mannose via transfer extent. No requirement for O-Man in ER exit.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_dolichol import dol_p
from runs.contributions import l06_cdh1_ck2 as tail
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_pigb import MannoseTransfer, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CadherinMannose(MannoseTransfer):
    source = (
        "Reactome R-HSA-9816277. PMC7001481 TMTC3 complementation and "
        "mannosidase-sensitive E-cadherin binding. Assume active TMTC3 "
        "machinery acts on one representative luminal site during the "
        "pre-CK2 interval. Borrow PIGB 1/(U^2 T), carrier return and donor "
        "allocation. Use same CK2 kinetics for both glycoforms."
    )


class TailAccess(Component):
    source = "Assume 2/T access during the early ER processing window."
    substrate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)


active = cell.stock(cytosol, "er_active_tmtc3", U)
marked = cell.stock(cytosol, "er_procdh1_oman_0p", U)
parts: tuple[Component, ...] = (
    TailAccess(substrate=tail.bare),
    CadherinMannose(active=active, donor=donor, carrier=dol_p, target_site=tail.bare, product=marked),
    tail.CadherinTailTransfer(kinase=tail.active, before=marked, after=tail.mono,
                              atp=atp_c, adp=adp_c).named("cdh1_oman_tail_transfer"),
    synthesis(active, 0.1 * U / T, source="Assume balanced 1 U ER delivery."),
    degradation(active, 0.1 / T, source="Borrow glucosidase II 10 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, marked: 0 * U}
