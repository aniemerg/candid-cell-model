"""Compare DNAI1 pairing and SHULIN packaging at matched DNAI2 input.

The PIH1D3 complex holds a single DNAI2. Handoff moves that same
chain into the existing occupied focus, which already handles escape
and pairing. Preserve unassisted capture for freely available DNAI2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dnaaf5 import focus
from runs.contributions.l12_dnai1 import two, held
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IntermediateCapture(SkaPairing):
    source = (
        "Q9NQM4 PMID 28176794 human PIH1D3:DNAI2 coimmunoprecipitation. "
        "Borrow 1/(U T) capture and 0.5/T release from HEATR2."
    )


class IntermediatePresentation(Component):
    source = (
        "PMC4168999 HEATR2:DNAI2 association. Test sequential "
        "presentation with twofold unit-input encounter enhancement "
        "over free DNAI2. Order and gain assumed. No stable contact "
        "between assembly factors or chaperone ATPase step inferred."
    )
    loaded: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    rate = parameter(2 / (U * T), nonnegative=True)
    handoff = cycle(rate=rate * loaded * site,
                    per_cycle=[move(1, site, occupied), spend(1, loaded), form(1, helper)],
                    publish_extent=True)


helper = cell.stock(cytosol, "available_dnaaf6", U)
loaded = cell.stock(cytosol, "dnaaf6_dnai2", U)
parts: tuple[Component, ...] = (
    IntermediateCapture(first=helper, second=two, pair=loaded),
    IntermediatePresentation(loaded=loaded, helper=helper, site=focus, occupied=held),
    Access(pool=two).named("dnai2_access"),
    Access(pool=helper).named("dnaaf6_access"),
    Access(pool=loaded).named("dnaaf6_dnai2_access"),
    synthesis(helper, 0 * U / T, source="Optional motile cilia PIH1D3 supply."),
    degradation(helper, 0.05 / T, source="Assume free lifetime 20 T."),
)
start: dict[Stock, Quantity] = {helper: 0 * U, loaded: 0 * U}
