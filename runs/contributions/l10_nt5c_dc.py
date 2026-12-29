"""Compare DCK nucleotide expenditure across dUMP inputs. DCTD
produces dUMP from the dCMP also available to NT5C. A completed
NT5C and DCK cycle retains one deoxycytidine equivalent and converts
one ATP or UTP to diphosphate nucleotide plus free phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_dctd import dcmp
from runs.contributions.l01_mthfr import dump
from runs.contributions.l06_nt5c import active
from runs.contributions.l10_dck import dc
from runs.contributions.l10_nak import phosphate_c


class DeoxycytidylateHydrolysis(Component):
    source = (
        "Human-GEM MAR04510 RHEA:29364. Q8TCD5 weak dCMP activity "
        "by similarity. Assume one tenth of l06_nt5c turnover, 1 U "
        "substrate half scales, buffered water and Mg. In the dilute "
        "dCMP limit omit its effect on dUMP. Keep shared enzyme supply "
        "and loss. Hepatocyte total 41900 copies/cell PMID 35579278 "
        "does not establish active concentration."
    )
    enzyme: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * enzyme * nucleotide / (1 * U + nucleotide + competitor),
        per_cycle=[move(1, nucleotide, nucleoside), form(1, phosphate)], publish_extent=True,
    )


route = DeoxycytidylateHydrolysis(enzyme=active, nucleotide=dcmp, competitor=dump,
                                   nucleoside=dc, phosphate=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
