"""At fixed loaded eEF1A1 vary cytosolic Ile and follow Trp delivery.
Count each ternary complex in the appropriate tRNA and loaded factor
balances. This pulse stops at ternary binding for the Ile cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l06_pat1 import ProlineCharging
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class IleCharging(ProlineCharging):
    source = (
        "Reactome R-HSA-379893 cytosolic IARS1. Borrow EPRS1 effective "
        "1/(U^3 T) for cognate transfer. Exclude misactivated substrates."
    )


class TernaryRecruitment(Component):
    source = (
        "Reactome R-HSA-156908 one cytosolic aa-tRNA per eEF1A1-GTP. "
        "Borrow 2/(U T) capture and 0.2/T release from l06_trp_ternary "
        "with its common factor allocation. No GTP hydrolysis on binding."
    )
    charged: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    bind = cycle(rate=capture * charged * factor,
                 per_cycle=[move(1, charged, bound), spend(1, factor)], publish_extent=True)
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, charged), form(1, factor)])


active, ile, free, charged, bound = (
    cell.stock(cytosol, n, U) for n in (
        "active_iars1", "isoleucine", "free_trna_ile", "charged_trna_ile", "eef1a1_gtp_ile_trna",
    )
)
parts: tuple[Component, ...] = (
    IleCharging(ligase=active, free=ile, empty=free, charged=charged,
                atp=atp_c, released=amp, phosphate=ppi).named("iars1_ilecharging"),
    TernaryRecruitment(charged=charged, factor=loaded, bound=bound).named("ile_ternary"),
    synthesis(active, 0.025 * U / T, source="Assume 0.5 U steady active sites."),
    degradation(active, 0.05 / T, source="Borrow EPRS1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 0.5 * U, ile: 0 * U, free: 1 * U, charged: 0 * U, bound: 0 * U,
}


# IARS1 (UniProt P41252, RHEA:11060) supplies the cytosol pool read by IleCharging.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "IARS1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
