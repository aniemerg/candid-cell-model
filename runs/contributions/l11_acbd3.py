"""At low ARF1 compare Golgi PI4P supply to OSBP at equal PI4KB
with and without giantin sites. Pair and ternary each retain one
site and ACBD3. Ternary also sequesters PI4KB from the ARF1 route.
Count one ATP converted to ADP per PI phosphorylated.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_pitpnb import kinase, golgi_pi, pip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiAnchor(Component):
    source = (
        "R-HSA-8874979 PMID 11590181 giantin interaction. Human "
        "ACBD3 and PI4KB membrane reconstitution PMC4806292, SPR Kd "
        "320 +/- 130 nM. Assume sequential binding to one giantin "
        "site, full membrane access without ARF1 once bound, and "
        "unchanged l11_pitpnb catalysis with buffered Mg. No U "
        "conversion. Assume 1 T encounters at unit inputs, 2 T "
        "residences and two pools/T access, as for AS160."
    )
    site: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    sites = share(site, capacity=limit * site, grant=proportional)
    adaptors = share(adaptor, capacity=limit * adaptor, grant=proportional)
    enzymes = share(enzyme, capacity=limit * enzyme, grant=proportional)
    choices = share(pair, capacity=limit * pair, grant=proportional)
    anchor = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=anchor * site * adaptor,
                 per_cycle=[move(1, site, pair), spend(1, adaptor)])
    detach = cycle(rate=release * pair, per_cycle=[move(1, pair, site), form(1, adaptor)])
    bind = cycle(rate=recruit * pair * enzyme,
                 per_cycle=[move(1, pair, ternary), spend(1, enzyme)])
    leave = cycle(rate=release * ternary, per_cycle=[move(1, ternary, pair), form(1, enzyme)])
    mark = cycle(rate=activity * ternary * substrate * atp,
                 per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


site, adaptor, pair, ternary = (
    cell.stock(cytosol, name, U) for name in (
        "golgi_giantin_site", "available_acbd3", "giantin_acbd3", "giantin_acbd3_pi4kb",
    )
)
route = GolgiAnchor(site=site, adaptor=adaptor, pair=pair, enzyme=kinase,
                    ternary=ternary, substrate=golgi_pi, product=pip, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    *(part for protein in (site, adaptor) for part in (
        synthesis(protein, 0 * U / T, source="Optional Golgi site and adaptor pulse."),
        degradation(protein, 0.1 / T, source=(
            "Borrow PI4KB free lifetime 10 T. PMID 29449567 Data 2 row "
            "1850 hepatocyte GOLGB1 half-lives 36.139 and 34.409 h "
            "do not resolve free site loss or T."
        )),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, adaptor, pair, ternary)}
