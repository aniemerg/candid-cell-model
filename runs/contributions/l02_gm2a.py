"""Present lysosomal GM2 to HexA, then salvage released GalNAc using ATP.

R03 P17900, TAS 189437 and 189454 support lipid activation and lysosomal
location. PMC4548779, GM2 hydrolysis in negatively charged liposomes,
motivates an acidic, accessible vesicle pool and the HexA heterodimer.
Assume permissive acidity and water. Do not use the existing HexB homodimer
or its GlcNAc-specific salvage route for this GalNAc product.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_asah1 import lipid as ceramide, base as sphingosine
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Presentation(Component):
    source = (
        "PMC4548779. Represent one bound lipid per GM2 activator and "
        "a stable carrier cohort over 4 T. Productive cleavage returns "
        "carrier immediately. Borrow 1 T low-load stage times at unit "
        "reactants from l09_hexb, including hypothetical sugar export."
    )
    lipid: Stock = reads_amount(U)
    # PMID 30988135. Liposome hydrolysis and mobilization support
    # opposite effects of ceramide and sphingosine on GM2A access.
    # Use the shared lysosomal amounts as proxies for one patch at
    # fixed surface area. No conversion of assay mol% to U. Assume
    # GALC-like 1 U half scales, up to twofold stimulation or half
    # inhibition. Neither lipid is consumed by this presentation.
    cer: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    scale = parameter(1 * U, within=(0.001, 1000))
    carrier: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    hexa: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    extraction = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    export = parameter(1 / T, nonnegative=True)
    _mobilization = (1 + cer / (scale + cer)) / (1 + base / (scale + base))
    bind = cycle(
        rate=extraction * lipid * carrier * _mobilization,
        per_cycle=[spend(1, lipid), spend(1, carrier), form(1, bound)],
    )
    cut = cycle(
        rate=cleavage * hexa * bound,
        per_cycle=[spend(1, bound), form(1, carrier), form(1, remainder), form(1, released)],
        publish_extent=True,
    )
    deliver = flow(source=released, target=sugar, rate=export * released)


class GalNAcSalvage(Component):
    source = (
        "PMID 19874134, purified recombinant human GALK2: Km ATP 14 ± 3 µM, "
        "Km GalNAc 40 ± 14 µM, kcat 1.0 ± 0.1 /s. Borrow only the Km ratio "
        "assuming a common cytosolic volume and a synthetic 1 U GalNAc "
        "half-scale. Use separable saturation at modest sugar loads, omitting "
        "substrate inhibition and binding order. Choose 1/T to resolve "
        "salvage over 4 T, with no conversion from seconds."
    )
    kinase: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    sugar_half = parameter(1 * U, within=(0.0001, 10000))
    atp_half = parameter((14 / 40) * U, within=(0.0001, 10000))
    trap = cycle(
        rate=turnover * kinase * atp / (atp + atp_half) * sugar / (sugar + sugar_half),
        per_cycle=[spend(1, sugar), spend(1, atp), form(1, product), form(1, adp)],
        publish_extent=True,
    )


gm2 = cell.stock(lysosome, "membrane_gm2", U)
carrier = cell.stock(lysosome, "free_gm2a", U)
bound = cell.stock(lysosome, "gm2a_with_gm2", U)
hexa = cell.stock(lysosome, "active_hexa_heterodimer", U)
gm3 = cell.stock(lysosome, "gm3", U)
released = cell.stock(lysosome, "released_galnac", U)
sugar = cell.stock(cytosol, "free_galnac", U)
kinase = cell.stock(cytosol, "active_galk2", U)
product = cell.stock(cytosol, "galnac_1p", U)
presentation = Presentation(lipid=gm2, carrier=carrier, bound=bound, hexa=hexa,
                            cer=ceramide, base=sphingosine,
                            remainder=gm3, released=released, sugar=sugar)
salvage = GalNAcSalvage(kinase=kinase, sugar=sugar, product=product, atp=atp_c, adp=adp_c)
# GM2 presentation here and the GM1 removal in l09_gm1 both spend the
# activator, so this pool needs one policy, kept with its declaration.
parts: tuple[Component, ...] = (
    presentation, salvage, Access(pool=carrier).named("free_gm2a_access"),
    *(synthesis(s, 0.1 * U / T, source="Effective delivery balancing loss at 1 U.")
      for s in (hexa, kinase)),
    *(degradation(s, 0.1 / T, source="Borrow l09_hexb 10 T mean lifetime.")
      for s in (hexa, kinase)),
)
# With matched GalCer and GM2 pulses compare GM2A capture and GALK2
# ATP use as ASAH1 converts ceramide into sphingosine. Keep each
# sphingoid base in its original balance until actual hydrolysis.
# Compare a 1 U GM2 pulse with and without carrier. GM2 + bound + GM3
# conserves lipid, and GM3 + SM3 equals released + sugar + product for both lipid pulses. No pulse by default.
start: dict[Stock, Quantity] = {
    gm2: 0 * U, carrier: 0.5 * U, bound: 0 * U, hexa: 1 * U, gm3: 0 * U,
    released: 0 * U, sugar: 0 * U, kinase: 1 * U, product: 0 * U,
}
