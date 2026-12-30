"""Compare UCK1 access with equal UPP1 sites during a phosphate
pulse versus a ribose 1-P pulse. PGM2 competes for the reverse donor.
Each direction conserves pyrimidine, pentose and phosphorus separately.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_pnp import ribose
from runs.contributions.l01_upp2 import uracil
from runs.contributions.l06_nt5c import durd
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tymp import sugar as deoxyribose
from runs.contributions.l09_uck1 import uridine
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class OrderedUridineExchange(Component):
    source = (
        "Q16831 RHEA:24388. Human UPP1 PMID 20226755 supports Pi "
        "binding before uridine, uracil leaving before ribose 1-P. "
        "Approximate ordered occupancy by excluding singly bound "
        "nucleoside and base states. Ignore cooperativity. Borrow all "
        "scales including 0.76 U uridine from l01_upp2 so both routes "
        "share the same illustrative unconstrained equilibrium."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    deoxy_p: Stock = reads_amount(U)
    forward = parameter(1 / T, nonnegative=True)
    reverse = parameter(2 / T, nonnegative=True)
    _p = pi / (1 * U)
    _r = sugar / (1 * U)
    _loaded = _p * substrate / (0.76 * U)
    _returning = _r * base / (1 * U)
    # MAR04680 Q16831. Assume the same ordered mechanism,
    # provisional 0.76 U nucleoside and 1 U sugar phosphate scales
    # for dUrd. Compare TK1 and DPYD after a CNT1 pulse. TYMP and
    # PNP compete for the deoxyribose-1-P that restores dUrd.
    _dr = deoxy_p / (1 * U)
    _du = _p * deoxy / (0.76 * U)
    _back = _dr * base / (1 * U)
    _free = enzyme / (1 + _p + _loaded + _returning + _r + _dr + _du + _back)
    cleave_durd = cycle(rate=forward * _free * _du,
                        per_cycle=[move(1, deoxy, base), move(1, pi, deoxy_p)], publish_extent=True)
    restore_durd = cycle(rate=reverse * _free * _back,
                         per_cycle=[move(1, base, deoxy), move(1, deoxy_p, pi)], publish_extent=True)
    split = cycle(rate=forward * _free * _loaded,
                  per_cycle=[move(1, substrate, base), move(1, pi, sugar)], publish_extent=True)
    rebuild = cycle(rate=reverse * _free * _returning,
                    per_cycle=[move(1, base, substrate), move(1, sugar, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_upp1", U)
route = OrderedUridineExchange(enzyme=active, substrate=uridine, pi=phosphate_c,
                                base=uracil, sugar=ribose, deoxy=durd, deoxy_p=deoxyribose)
# UPP1 forms a 2-chain enzyme. Mature UPP1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
upp1_assembly = homomer(
    "UPP1", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q16831 (UPP1), RHEA:24388. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free UPP1 chains for the assembly route.
expression_birth = expression_sources.supply(
    "UPP1", upp1_assembly.chain, 0.05 * U / T,
    source='Assume balanced supply at 1 U.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    Access(pool=durd).named("cytosolic_deoxyuridine_access"),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow UPP2 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
start.update(expression_birth.start)
parts = (*parts, *upp1_assembly.parts)
start.update(upp1_assembly.start)
