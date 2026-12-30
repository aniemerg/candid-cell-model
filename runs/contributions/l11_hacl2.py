"""Compare C16 aldehyde clearance during a C18 hydroxyacyl-CoA pulse.

Vary active HACL2 and follow palmitate supply from SGPL1 or AGMO.
Retain formyl-CoA as the one-carbon product, conserving the thioester
and splitting 18 carbons into 17 + 1. Each aldehyde oxidation reduces
one NAD. Count heptadecanal and heptadecanoate separately from C16.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l12_sgpl1 import aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChainShortening(Component):
    source = (
        "A1L0T0 RHEA:55196 C18 cleavage. PMID 28289220 mammalian ER "
        "HACL2 and ALDH3A2 pathway with C16 hydroxy acid. Extrapolate "
        "aldehyde oxidation to C17 and existing C16 aldehydes. Assume "
        "cytosol-facing TPP-loaded lyase, equal competing substrates "
        "at 1 U half-saturation and rapid exchange with ER. Unit-input "
        "lyase rate 1/T matches SGPL1. Assume maximal ALDH3A2 rate 1/T "
        "at 1 U NAD, buffered water and protons."
    )
    lyase: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    formyl: Stock = reads_amount(U)
    odd: Stock = reads_amount(U)
    even: Stock = reads_amount(U)
    c17: Stock = reads_amount(U)
    c16: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    oxidation = parameter(1 / (U * T), nonnegative=True)
    _rate = oxidation * oxidase * acceptor / (1 * U + odd + even)
    split = cycle(rate=cleavage * lyase * substrate,
                  per_cycle=[move(1, substrate, formyl), form(1, odd)], publish_extent=True)
    oxidize_odd = cycle(rate=_rate * odd, per_cycle=[move(1, odd, c17), move(1, acceptor, reduced)],
                        publish_extent=True)
    oxidize_even = cycle(rate=_rate * even, per_cycle=[move(1, even, c16), move(1, acceptor, reduced)],
                         publish_extent=True)


lyase = cell.stock(cytosol, "er_hacl2_tpp", U)
dehydrogenase = cell.stock(cytosol, "er_active_aldh3a2", U)
substrate = cell.stock(cytosol, "2_hydroxyoctadecanoyl_coa", U)
formyl = cell.stock(cytosol, "formyl_coa", U)
odd = cell.stock(cytosol, "heptadecanal", U)
acid = cell.stock(cytosol, "heptadecanoate", U)
route = ChainShortening(lyase=lyase, oxidase=dehydrogenase, substrate=substrate, formyl=formyl,
                        odd=odd, even=aldehyde, c17=acid, c16=palmitate, acceptor=nad, reduced=nadh)
parts: tuple[Component, ...] = (route, *(
    process for protein in (lyase, dehydrogenase) for process in (
        synthesis(protein, 0.1 * U / T, source="Balanced delivery at unit abundance."),
        degradation(protein, 0.1 / T, source="Borrow AGMO 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    lyase: 1 * U, dehydrogenase: 1 * U, substrate: 0 * U, formyl: 0 * U, odd: 0 * U, acid: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=lyase).named("bl_l11_hacl2_lyase_access"),
)


from runs.protein_lifetimes import lifetime as measured_lifetime

life_aldh3a2 = measured_lifetime("ALDH3A2", dehydrogenase)
parts = life_aldh3a2.renew(parts)
start.update(life_aldh3a2.start)
