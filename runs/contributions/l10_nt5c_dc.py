"""Compare DCK nucleotide expenditure across dUMP inputs. DCTD
produces dUMP from the dCMP also available to NT5C. A completed
NT5C and DCK cycle retains one deoxycytidine equivalent and converts
one ATP or UTP to diphosphate nucleotide plus free phosphate.

MAR04602 RHEA:29380. At matched dGMP from DCK compare GUK1
and PNP supply. Count dG plus dGMP, and one Pi per hydrolysis.
Both minor substrates draw from the same remaining NT5C capacity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_dctd import dcmp
from runs.contributions.l01_mthfr import dump, dtmp
from runs.contributions.l06_nt5c import active
from runs.contributions.l10_dck import dc, dgmp
from runs.contributions.l10_pnp_dg import dg
from runs.contributions.l10_nak import phosphate_c


class DeoxycytidylateHydrolysis(Component):
    source = (
        "Human-GEM MAR04510 RHEA:29364. Q8TCD5 weak dCMP activity "
        "by similarity. Assume one tenth of l06_nt5c turnover, 1 U "
        "substrate half scales, buffered water and Mg. In the dilute "
        "dCMP limit omit its effect on dUMP. Keep shared enzyme supply "
        "and loss. Hepatocyte total 41900 copies/cell PMID 35579278 "
        "does not establish active concentration. Q8TCD5 intermediate "
        "dGMP activity by similarity motivates 0.5/T between dCMP and "
        "dUMP. Apply l06_nt5c and l10_nt5c residual fractions in order "
        "before competitive dCMP and dGMP capture, with 1 U scales."
    )
    enzyme: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    thymidylate: Stock = reads_amount(U)
    guanylate: Stock = reads_amount(U)
    guanosine: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    dg_rate = parameter(0.5 / T, nonnegative=True)
    _free = enzyme * (1 * U) / (1 * U + competitor) * (2 * U) / (2 * U + thymidylate)
    _scale = _free / (1 * U + nucleotide + guanylate)
    release_dg = cycle(
        rate=dg_rate * _scale * guanylate,
        per_cycle=[move(1, guanylate, guanosine), form(1, phosphate)], publish_extent=True,
    )
    hydrolyze = cycle(
        rate=turnover * _scale * nucleotide,
        per_cycle=[move(1, nucleotide, nucleoside), form(1, phosphate)], publish_extent=True,
    )


route = DeoxycytidylateHydrolysis(enzyme=active, nucleotide=dcmp, competitor=dump,
                                   thymidylate=dtmp, guanylate=dgmp, guanosine=dg,
                                   nucleoside=dc, phosphate=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
