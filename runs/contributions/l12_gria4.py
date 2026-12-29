"""R03 P48058 GO:0004971 and GO:0032281. PMC5700247, recombinant
AMPA channel recordings and dimer interface analysis. Isolate a GluA4
homomeric cohort. No inference that homomers dominate in tissue.
Resolve assembly and trafficking, averaging fast opening and desensitization
over a fixed glutamate drive. No electrical model or inferred current.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GluA4Assembly(Component):
    source = (
        "Assume stable dimer pairs proceed to tetramers without losses. "
        "At 4 U subunit or 2 U dimer assume fractional conversion 1/T "
        "comparable to coat transit. Only surface receptors conduct. "
        "One U surface transfers 0.3 U sodium/T at 3 U outside under "
        "inward drive. Other permeant ions omitted from this tracer."
    )
    monomer: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    pairing = parameter(0.125 / (U * T), nonnegative=True)
    assembly = parameter(0.25 / (U * T), nonnegative=True)
    drive = parameter(0.1 / (U * T), nonnegative=True)
    dimerize = cycle(rate=pairing * monomer * monomer,
                     per_cycle=[spend(2, monomer), form(1, pair)])
    assemble = cycle(rate=assembly * pair * pair,
                     per_cycle=[spend(2, pair), form(1, assembled)])
    influx = flow(source=outside, target=inside, rate=drive * exposed * outside, publish_total=True)


def receptor(stage: str) -> Stock:
    return cell.stock(cytosol, "gria4_" + stage, U)


monomer, pair, er, loaded, outbound, golgi, surface = (
    receptor(s) for s in ("monomer", "dimer", "tetramer", "loaded", "outbound", "golgi", "surface")
)
channel = GluA4Assembly(monomer=monomer, pair=pair, assembled=er, exposed=surface,
                        outside=sodium_out, inside=sodium_in)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                      arrived=golgi).named("gria4_export")
dispatch = coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("gria4_dispatch")
# One policy for surface tetramers, which uptake (l12_prrt1) and outside
# partners (l06_nptx1) both draw on.
parts: tuple[Component, ...] = (
    channel, export, dispatch, Access(pool=surface).named("gria4_surface_access"),
)
# Optional 4 U pulse. All stages from ER tetramer onward count four chains.
start: dict[Stock, Quantity] = {s: 0 * U for s in (monomer, pair, er, loaded, outbound, golgi, surface)}
