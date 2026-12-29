"""P49815. Compare Rheb-GTP and cap release after AKT input
with different Rag nucleotide loading. Count one TSC1 pair, two
TSC2 and one TBC1D7 throughout. Retain the one effective phosphate
from l05_4ebp1 until surface hydrolysis. Do not add ATP cost or
new complex delivery. Only reset complex resumes Rheb GAP activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l05_4ebp1 import displaced, gap
from runs.contributions.l06_gator import gdp
from runs.contributions.l09_b56a import core, ScfAssembly
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LysosomalAssembly(ScfAssembly):
    source = (
        "doi:10.26508/lsa.202503206 lysosomal B56gamma and delta "
        "detection. Select B56gamma as candidate without assuming "
        "exclusive recognition. Borrow B56alpha AC exchange 1/(U T), "
        "0.5/T and rapid core transit as for PR70. Localization "
        "absorbed in assembly, independent of Rag nucleotide state."
    )


class TscReturn(Component):
    source = (
        "doi:10.26508/lsa.202503206 HEK293 Rag-dependent localization "
        "and PP2A action on TSC2 Thr1462. Represent the aggregate AKT "
        "mark by this site. Assume rapid Rag contacts with 1 U GDP-RagAB "
        "midpoint, arrival and hydrolysis each 1/T at saturating signal "
        "and unit holoenzyme, matching AKT scale. Assume 2 T escape "
        "before reset, buffered water and permissive RagC/D."
    )
    soluble: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    recruitment = parameter(1 / T, nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    arrive = flow(source=soluble, target=docked, rate=recruitment * soluble * signal / (1 * U + signal))
    leave = flow(source=docked, target=soluble, rate=escape * docked)
    reset = cycle(rate=activity * enzyme * docked,
                  per_cycle=[move(1, docked, restored), form(1, pi)], publish_extent=True)


regulator, holo, docked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_b56gamma", "lysosomal_pp2a_b56gamma", "lysosomal_phospho_tsc",
))
parts: tuple[Component, ...] = (
    LysosomalAssembly(core=core, receptor=regulator, active=holo),
    TscReturn(soluble=displaced, signal=gdp, docked=docked, enzyme=holo, restored=gap, pi=phosphate_c),
    Access(pool=docked).named("lysosome_phospho_tsc_access"),
    Access(pool=holo).named("lysosomal_pp2a_b56gamma_access"),
    synthesis(regulator, 0 * U / T, source="Optional B56gamma delivery."),
    degradation(holo, 0.1 / T, source="Borrow assembled B56alpha lifetime 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
