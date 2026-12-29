"""A type 1 branch withdraws N-glycan ends before B4GALT1 can act.

Compare ST3GAL4 and GAL3ST3 products with and without B3GALT2. Count
Golgi and secreted type 1 once each in the secretory peptide balance.
Both branches spend the same UDP-Gal and return one UDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_b4galt1 import substrate
from runs.contributions.l12_lactose import gal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeOneGalactosylation(Component):
    source = (
        "O43825 RHEA:53432, PMID 9582303 UDP-Gal apparent Km 90 "
        "micromolar. NCBI Gene 8707 N-linked glycoprotein context. "
        "Assume accessible terminal beta-GlcNAc and 100 micromolar "
        "luminal donor/U. Select dilute peptide dependence matching "
        "B4GALT1 at saturating donor, 1 U enzyme. Buffer H+ and "
        "borrow the shared peptide 2 T exit delay. No type 2-specific "
        "modification of the beta1,3 product."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(0.9 * U, within=(0.001, 1000))
    dispatch = parameter(0.5 / T, nonnegative=True)
    transfer = cycle(rate=activity * enzyme * site * donor / (donor + half),
                     per_cycle=[move(1, donor, released), move(1, site, product)], publish_extent=True)
    secrete = flow(source=product, target=outside, rate=dispatch * product, publish_total=True)


enzyme = golgi_stock("active_b3galt2")
product = golgi_stock("glycopeptide_type1_gal_glcnac")
outside = cell.stock(cytosol, "secreted_type1_gal_glcnac_glycopeptide", U)
route = TypeOneGalactosylation(enzyme=enzyme, donor=gal, released=udp,
                               site=substrate, product=product, outside=outside)
supply = synthesis(enzyme, 0 * U / T, source="Optional Golgi B3GALT2 cohort.")
loss = degradation(enzyme, 0.05 / T, source="Match ST3GAL4 20 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U, product: 0 * U, outside: 0 * U}
