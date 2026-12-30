"""ER HACL2 cleaves an activated C16 hydroxy acid to C15 plus C1.

The same TPP-loaded lyase that cleaves C18 hydroxyacyl-CoA can
bind an activated 2R C16 substrate. Its thioester remains in the
existing formyl-CoA product. Keep pentadecanal separate from the
C17 aldehyde. Free FA2H product would require activation before
entering this pool. Upstream activation and C15 oxidation are open.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_hacl2 import formyl
from runs.contributions.l11_hacl2 import lyase as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion55212(Component):
    source = (
        "RHEA:55212. A1L0T0, PMID 28289220. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    formyl: Stock = reads_amount(U)
    bound_55212: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * chain,
        per_cycle=[move(1, enzyme, bound_55212), spend(1, chain)],
    )
    release = cycle(
        rate=off * bound_55212,
        per_cycle=[move(1, bound_55212, enzyme), form(1, chain)],
    )
    convert = cycle(
        rate=turnover * bound_55212,
        per_cycle=[
            move(1, bound_55212, enzyme),
            form(1, aldehyde),
            form(1, formyl),
        ],
        publish_extent=True,
    )


chain = cell.stock(cytosol, "er_2r_hydroxyhexadecanoyl_coa", U)
aldehyde = cell.stock(cytosol, "pentadecanal", U)
bound_55212 = cell.stock(cytosol, "hacl2_c16_bound_chain_55212", U)
parts: tuple[Component, ...] = (
    Conversion55212(
        enzyme=enzyme, chain=chain, aldehyde=aldehyde,
        formyl=formyl, bound_55212=bound_55212,
    ).named("met_hacl2_c16_55212"),
    Access(pool=bound_55212, ceiling=4 / T).named("met_hacl2_c16_55212_bound_access"),
)
start: dict[Stock, Quantity] = {
    chain: 0 * U,
    aldehyde: 0 * U,
    bound_55212: 0 * U,
}
