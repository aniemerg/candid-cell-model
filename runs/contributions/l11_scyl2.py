"""Compare WNT3A occupancy and AP2 pit availability at matched free
FZD5 with varying SCYL2. Paired, selected and internal retain one
adaptor and receptor. Only selected holds a complete AP2-EPN3 pit.
Count one tracer leucine and one residual chain per digested receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_mcc import early
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_cdh1_lysosome import protease, lumen
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l09_fzd5 import free as receptor, FZD5Capture
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dner import DnerSorting
from runs.contributions.l11_dnm1 import active, detached
from runs.contributions.l11_gapvd1 import free as ap2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ScylContact(FZD5Capture):
    source = (
        "Q6P3W7 PMID 19643732 CVAK104 associates with FZD5 and "
        "favors clathrin and Rab5-dependent lysosomal routing. Use "
        "one site on the ligand-free cohort. Borrow WNT encounter "
        "and release scales. No phosphotransfer inferred."
    )


class ScylEntry(DnerSorting):
    source = (
        "Assume AP2 and EPN3-compatible neuronal pits, with DNER "
        "capture kinetics and one effective DNM1 GTP cycle per "
        "FZD5 complex, water buffered. Preserve the SCYL2 association "
        "until endosomal handoff."
    )


class ScylTransfer(Component):
    source = (
        "PMID 19643732. Assume 1 U half-response to accessible Rab5 "
        "membranes and 1 T limiting transit. Borrow TRAK1 lysosomal "
        "proteolysis and one leucine tracer, no tag stoichiometry."
    )
    internal: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    remnants: Stock = reads_amount(U)
    tracer: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    sort = cycle(rate=transit * internal * rab / (1 * U + rab),
                 per_cycle=[move(1, internal, late), form(1, factor)], publish_extent=True)
    digest = cycle(rate=cleavage * late * enzyme,
                   per_cycle=[move(1, late, remnants), form(1, tracer)], publish_extent=True)


free, paired, selected, internal = (
    cell.stock(cytosol, name, U) for name in (
        "mobile_scyl2", "scyl2_fzd5", "ap2_epn3_scyl2_fzd5", "internal_scyl2_fzd5",
    )
)
late = cell.stock(lysosome, "luminal_fzd5", U)
residual = cell.stock(lysosome, "fzd5_residual_equivalents", U)
parts: tuple[Component, ...] = (
    ScylContact(inhibitor=free, partner=receptor, bound=paired),
    ScylEntry(receptor=paired, site=competent, bound=selected, early=internal, adaptor=ap2,
              coat=detached, dynamin=active, donor=gtp, spent=gdp, pi=phosphate_c),
    ScylTransfer(internal=internal, rab=early, factor=free, late=late,
                 enzyme=protease, remnants=residual, tracer=lumen),
    Access(pool=free).named("scyl2_access"),
    Access(pool=paired).named("scyl2_fzd5_access"),
    Access(pool=selected).named("scyl2_pit_access"),
    synthesis(free, 0 * U / T, source="Optional neuronal supply. Hepatocyte 68500 copies/cell "
              "(PMID 35579278 EV2 Tab3 row 6508) cannot set neuronal U."),
    degradation(free, 0.1 / T, source="Assume free lifetime matches FZD5."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, paired, selected, internal, late, residual)}
