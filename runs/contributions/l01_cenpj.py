"""Compare IFT74 loading and SAS6:CEP135 completion at equal CPAP.

Replace an equal wall input by a CPAP-bearing precursor missing
one tracer dimer. Its remaining structural material is preloaded
as in l01_cep135. The tracer retains both guanine nucleotides on
capture. Incorporation releases one phosphate and retains beta GDP
and alpha GTP in the completed wall and subsequent material states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cep135 import wall
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CpapCapture(SkaPairing):
    source = (
        "Q9HC77 PMID 19131341 isolated PN2-3 sequesters one tubulin "
        "heterodimer. Transfer one accessible contact to the last "
        "CPAP site in a wall set. Assume 1/(U T) binding and 0.5/T "
        "escape. No nucleation by sequestered material."
    )


class CpapCompletion(Component):
    source = (
        "PMC3630357 human CPAP and CEP135 association. Assume transfer "
        "out of sequestration into a preexisting wall end at 1/T, "
        "with immediate beta hydrolysis and buffered water. This is "
        "a final tracer addition, not a wall length estimate."
    )
    complexed: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    finish = cycle(rate=rate * complexed,
                   per_cycle=[move(1, complexed, mature), form(1, pi)], publish_extent=True)


precursor = cell.stock(cytosol, "cenpj_wall_missing_dimer", U)
bound = cell.stock(cytosol, "cenpj_wall_captured_dimer", U)
parts: tuple[Component, ...] = (
    CpapCapture(first=precursor, second=soluble, pair=bound),
    Access(pool=bound).named("cenpj_bound_access"),
    # CPAP capture here and the CEP120 contact in l12b_cep120 both claim this
    # precursor, which carried no allocation policy. Add the one policy here,
    # in the owner's file, at the usual two uses per T.
    Access(pool=precursor).named("cenpj_precursor_access"),
    CpapCompletion(complexed=bound, mature=wall, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, bound: 0 * U}
