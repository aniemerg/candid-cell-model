"""A second dense-core Rab can draw on both mobile cargo and rabphilin.

Count each loaded or protected A or B complex as one vesicle. RPH3A
is either free or protected with one of these two isoforms. A Rab3B-GDP
pulse enables the second arm upstream of CADPS2.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cadps2 import docked
from runs.contributions.l11_rab3gap1 import DenseCoreDocking, mobile, gef, gap
from runs.contributions.l11_rab3a import Rab3aResidence, rabphilin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GranuleAccess(Component):
    source = (
        "P20337 RHEA:19669. Distinct Functional Properties of Rab3A and "
        "Rab3B in PC12 Neuroendocrine Cells (JBC 1996), dense-core localization "
        "and GTP-dependent binding to recombinant rabphilin. Assume both "
        "isoforms share the same 2/T access ceiling per free partner. "
        "Borrow A docking, hydrolysis and protection parameters for B, "
        "assuming dilute substrates for shared GAP and GEF. Do not infer "
        "equal secretory efficiency after docking."
    )
    available: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    cargo_access = share(available, capacity=limit * available, grant=proportional)
    binding_access = share(effector, capacity=limit * effector, grant=proportional)


inactive, recruited, held = (
    cell.stock(cytosol, name, U) for name in
    ("rab3b_gdp", "dense_core_rab3b_gtp", "dense_core_rab3b_gtp_rph3a")
)
access = GranuleAccess(available=mobile, effector=rabphilin).named("rab3b_granuleaccess")
route = DenseCoreDocking(mobile=mobile, inactive=inactive, donor=gtp, displaced=gdp,
                         gef=gef, gap=gap, recruited=recruited, pi=phosphate_c, target=docked).named("rab3b_densecoredocking")
protection = Rab3aResidence(loaded=recruited, rabphilin=rabphilin, held=held,
                            free=inactive, vesicle=mobile, pi=phosphate_c).named("rab3b_rab3aresidence")
parts: tuple[Component, ...] = (access, route, protection)
start: dict[Stock, Quantity] = {inactive: 0 * U, recruited: 0 * U, held: 0 * U}
