"""Optional hepatic tyrosine breakdown from a maleylacetoacetate pulse.
Compare FAH availability at fixed GSTZ1 and follow AACS ATP demand.
Eight carbons become two four-carbon products per completed hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_cth import gsh
from runs.contributions.l07_aacs import acetoacetate
from runs.contributions.l12_impdh1 import fumarate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TyrosineCleavage(Component):
    source = (
        "UniProt O43708 human GSTZ1, hepatic maleylacetoacetate "
        "isomerase. Retain catalytic glutathione, assume rapid binding "
        "at a 1 U midpoint. Human-GEM 2.2 MAR06778, P16930 RHEA:10245 "
        "for FAH with buffered water and proton. Use active sites and "
        "dilute coefficients matching l07_aacs at unit substrates. "
        "Approximate forward flux under downstream removal."
    )
    isomerase: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    rearrange = parameter(1 / (U * T), nonnegative=True)
    split = parameter(1 / (U * T), nonnegative=True)
    isomerize = cycle(rate=rearrange * isomerase * cis * thiol / (1 * U + thiol),
                      per_cycle=[move(1, cis, trans)])
    hydrolyze = cycle(rate=split * hydrolase * trans,
                      per_cycle=[move(1, trans, ketone), form(1, acid)], publish_extent=True)


gstz1, fah, maleyl, fumaryl = (cell.stock(cytosol, name, U) for name in (
    "active_gstz1", "active_fah", "maleylacetoacetate", "fumarylacetoacetate",
))
parts: tuple[Component, ...] = (
    TyrosineCleavage(isomerase=gstz1, thiol=gsh, hydrolase=fah, cis=maleyl,
                     trans=fumaryl, ketone=acetoacetate, acid=fumarate),
    *(part for enzyme in (gstz1, fah) for part in (
        synthesis(enzyme, 0 * U/T, source="Optional hepatic expression."),
        degradation(enzyme, 0.05/T, source="Assume 20 T lifetime, slow versus pulse conversion."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gstz1, fah, maleyl, fumaryl)}
