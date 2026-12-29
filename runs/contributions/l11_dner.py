"""Vary surface DNER at fixed AP2 and compare EGFR selection and
DNAJC6 engagement. Sum free, selected and internal DNER. Each selected
unit retains AP2, EPN3, PIP2 and clathrin. Only AP2 returns directly.
Follow the rest through the existing detached coat recycling path.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dnm1 import active, detached
from runs.contributions.l11_gapvd1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DnerSorting(Component):
    source = (
        "Q8NFT8 PMID 11950833 early endosomes. PMID 20367751 AP2 "
        "association and clathrin-dependent and independent uptake "
        "in rat hippocampal neurons. Select only the coated fraction "
        "for this human pulse. Assume compatibility with the shared "
        "EPN3 pit and one DNER per AP2, borrowing EGFR capture and "
        "release. Use l11_dnm1 unit-input scission and one effective "
        "GTP cycle with water buffered. Lump rapid AP2 release and "
        "cargo delivery, delaying other coat reuse until uncoating."
    )
    receptor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    dynamin: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    scission = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=association * receptor * site,
                    per_cycle=[move(1, receptor, bound), spend(1, site)])
    escape = cycle(rate=release * bound, per_cycle=[move(1, bound, receptor), form(1, site)])
    deliver = cycle(rate=scission * dynamin * bound * donor,
                    per_cycle=[move(1, bound, early), form(1, adaptor), form(1, coat),
                               move(1, donor, spent), form(1, pi)], publish_extent=True)


surface = cell.stock(cytosol, "neuronal_surface_dner", U)
selected = cell.stock(cytosol, "ap2_epn3_dner", U)
internal = cell.stock(cytosol, "early_endosomal_dner", U)
parts: tuple[Component, ...] = (
    Access(pool=selected).named("dner_pit_access"),
    DnerSorting(receptor=surface, site=competent, bound=selected, early=internal, adaptor=free,
                coat=detached, dynamin=active, donor=gtp, spent=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, selected, internal)}
