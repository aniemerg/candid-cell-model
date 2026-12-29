"""Optional late endolysosomal PIP4K2B pulse after MTMR6.

Compare PI4P formation at fixed upstream input with GTP transfer off.
Add both new lipids to the original PI3P backbone balance. One phosphate
moves from either donor to PI5P and OCRL releases the 5-phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_mtmr6 import five
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EndosomalPhosphates(Component):
    source = (
        "P78356 RHEA:12280 and PMID 26774281 support ATP transfer and "
        "GTP preference. UniProt lists 88 micromolar ATP Km and 57 "
        "micromol/min/mg ATP activity. PMC9177683 describes GTP Km "
        "near 100 micromolar. Avoid absolute transfer of either assay. "
        "Assume common 1 U midpoint, twofold GTP rate advantage and "
        "2/T access. Borrow endolysosomal PI5P4K family localization "
        "from doi:10.1126/sciadv.aeb8658 conditionally for beta. "
        "Assume local OCRL hydrolysis as in De Leo et al. 2016 with "
        "1 T residence at unit enzyme. Water and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    adenine = parameter(0.5 / (U * T), nonnegative=True)
    guanine = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(five, capacity=ceiling * five, grant=proportional)
    _available = enzyme * five / (atp + gtp + 1 * U)
    use_atp = cycle(rate=adenine * _available * atp,
                    per_cycle=[move(1, five, bis), move(1, atp, adp)], publish_extent=True)
    use_gtp = cycle(rate=guanine * _available * gtp,
                    per_cycle=[move(1, five, bis), move(1, gtp, gdp)], publish_extent=True)
    clear = cycle(rate=removal * phosphatase * bis,
                  per_cycle=[move(1, bis, four), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "endosomal_active_pip4k2b", U)
ocrl = cell.stock(cytosol, "endosomal_active_ocrl", U)
bis = cell.stock(cytosol, "late_endosomal_pi45p2", U)
four = cell.stock(cytosol, "late_endosomal_pi4p", U)
route = EndosomalPhosphates(enzyme=enzyme, phosphatase=ocrl, five=five, bis=bis, four=four,
                           atp=atp_c, adp=adp_c, gtp=gtp, gdp=gdp, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, synthesis(enzyme, 0 * U / T, source="Optional beta isoform pulse."),
    synthesis(ocrl, 0.05 * U / T, source="Assume steady unit OCRL."),
    *(degradation(s, 0.05 / T, source="Borrow MTMR6 20 T lifetime.") for s in (enzyme, ocrl)),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, ocrl: 1 * U, bis: 0 * U, four: 0 * U}
