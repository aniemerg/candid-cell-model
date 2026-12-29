"""P61224 RHEA:19669. PMID 30988001 supports direct Rap1-talin1
engagement via F1 and membrane lipid cooperation. Transfer this
mechanism to a RAP1B and beta1-tail cohort with permissive lipid.
Assume a single occupied site, rapid release of RAP1B at handoff
and no RIAM requirement. Use the l12_krit1 filament encounter proxy.

At fixed talin vary membrane RAP1B and compare calpain cleavage and
ligand-accessible beta1-talin. One talin and one GTP-RAP1B per docked
state. Each RAP1B retains one nucleotide, including incoming and
retiring GDP-bound protein. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_krit1 import attached, filament, tail, talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RapTalin(Component):
    source = (
        "Assume unit exchange at 1 U GTP with constitutive GEF, "
        "2 T active lifetime like RAP1A, and unit talin encounter "
        "and attachment scales as for basal beta1-tail binding."
    )
    idle: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    talin: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    load = parameter(1 / (U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.5 / T, nonnegative=True)
    exchange = cycle(rate=load * idle * gtp, per_cycle=[move(1, idle, active), move(1, gtp, gdp)])
    recruit = cycle(rate=bind * active * talin, per_cycle=[move(1, active, held), spend(1, talin)])
    attach = cycle(rate=transfer * held * tail * polymer,
                   per_cycle=[move(1, held, active), move(1, tail, engaged)], publish_extent=True)
    reset = cycle(rate=hydrolysis * active, per_cycle=[move(1, active, idle), form(1, pi)])
    abort = cycle(rate=hydrolysis * held, per_cycle=[move(1, held, idle), form(1, pi), form(1, talin)])


idle, active, held = (
    cell.stock(cytosol, name, U) for name in ("membrane_rap1b_gdp", "membrane_rap1b_gtp", "rap1b_gtp_talin1")
)
parts: tuple[Component, ...] = (
    RapTalin(idle=idle, active=active, talin=talin, held=held, tail=tail, polymer=filament,
             engaged=attached, gtp=gtp, gdp=gdp, pi=phosphate_c),
    Access(pool=idle).named("rap1b_gdp_access"),
    Access(pool=active).named("rap1b_gtp_access"),
    Access(pool=held).named("rap1b_talin_access"),
    synthesis(idle, 0 * U / T, source="Optional lipidated GDP-RAP1B input."),
    degradation(idle, 0.1 / T, source="Borrow RAP1A exposed lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (idle, active, held)}
