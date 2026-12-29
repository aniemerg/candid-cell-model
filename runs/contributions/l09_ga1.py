"""Human-GEM MAR12037. Follow Golgi GA1 supplied by B3GALT4
in l02_wscd1. Compare ST3GAL1 access with direct export enabled.
Apply GLB1 terminal beta-galactose chemistry to exposed neutral
lipid. Select a provisional HexB route for GA2 (PMC8186028,
mouse GA2 degradation). Do not infer human GM2 desialylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_gm2a import released
from runs.contributions.l02_wscd1 import ga1
from runs.contributions.l09_gla import TerminalGalactose, glb1, sugar, laccer, lysosome
from runs.contributions.l09_hexb import dimer
from runs.contributions.l10_saposin_b import saposin_b
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AsialoEntry(Component):
    source = (
        "Assume mobile GA1 arrives on a permissive acidic membrane. "
        "Borrow 2 T outward transit and 2 T internalization from GM1."
    )
    golgi: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    export = parameter(0.5 / T, nonnegative=True)
    entry = parameter(0.5 / T, nonnegative=True)
    dispatch = flow(source=golgi, target=surface, rate=export * golgi)
    reclaim = flow(source=surface, target=lumen, rate=entry * surface)


class NeutralGalNAcCut(TerminalGalactose):
    source = (
        "Reuse the one-sugar hydrolysis law for HexB on neutral "
        "GA2. Product sugar is GalNAc, feeding GALK2. Borrow 1 U "
        "midpoint and 1/T turnover, assuming rapid presentation."
    )


surface = cell.stock(cytosol, "surface_ga1", U)
lumen = cell.stock(lysosome, "membrane_ga1", U)
ga2 = cell.stock(lysosome, "membrane_ga2", U)
parts: tuple[Component, ...] = (
    Access(pool=ga1).named("golgi_ga1_access"),
    # One policy for lysosomal GA1, cut directly below and also taken by
    # GM2A presentation (l06_gm2a_ga1).
    Access(pool=lumen).named("lysosomal_ga1_access"),
    AsialoEntry(golgi=ga1, surface=surface, lumen=lumen),
    # l09_gla gates this step on saposin B. Assume the same presentation for
    # both direct cuts; the GM2A route is explicit in l06_gm2a_ga1.
    TerminalGalactose(enzyme=glb1, substrate=lumen, residual=ga2, galactose=sugar,
                      activator=saposin_b).named("glb1_ga1"),
    NeutralGalNAcCut(enzyme=dimer, substrate=ga2, residual=laccer, galactose=released,
                     activator=saposin_b),
)
# Follow one backbone through GA2 into LacCer. One Gal then one GalNAc released.
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, lumen, ga2)}
