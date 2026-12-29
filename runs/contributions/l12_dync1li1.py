"""PMID 25272277, human LIC1 prefers GDP and binds heavy chain
through its G domain. Interpret l12_dync1h1.lic as GDP-bound. Restrict
assembly to this form as a modeling assumption, not a demonstrated
nucleotide gate. No GTPase switch. With finite heavy and accessory sets,
reduce new LIC1 to limit completed dynein and subsequent cargo capture.
Count one bound GDP in lic and half and two per assembled motor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cyclase import gdp
from runs.contributions.l12_dync1h1 import lic
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LicLoading(Component):
    source = (
        "Assume 1 T loading at unit GDP and slow dissociation over 10 T. "
        "Apo protein alone is labile. Bound GDP survives assembly."
    )
    apo: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(apo, capacity=limit * apo, grant=proportional)
    use = share(loaded, capacity=limit * loaded, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    load = cycle(rate=bind * apo * nucleotide,
                 per_cycle=[move(1, apo, loaded), spend(1, nucleotide)], publish_extent=True)
    unload = cycle(rate=off * loaded, per_cycle=[move(1, loaded, apo), form(1, nucleotide)])


apo = cell.stock(cytosol, "apo_dync1li1", U)
parts: tuple[Component, ...] = (
    LicLoading(apo=apo, nucleotide=gdp, loaded=lic),
    synthesis(apo, 0 * U / T, source="Enable with the optional de novo dynein cohort."),
    degradation(apo, 0.1 / T, source="Assume 10 T mean apo lifetime."),
)
start: dict[Stock, Quantity] = {apo: 0 * U}
