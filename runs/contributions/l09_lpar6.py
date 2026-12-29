"""Optional external LPA pulse reaches the DIAPH1 branch through G13.

P43657 GO:0070915 (IBA). PMC2719412 reports LPA binding and G13/Rho
signaling with heterologous receptor expression. Omit other G proteins.
The external ligand is separate from ER lipid. Supply surface receptor,
G13-GDP and beta-gamma or assembled trimer, membrane RhoA and GEF.
Vary LPA at fixed LPI. Both inputs share trimer and active alpha13.
The occupied state counts once toward each of receptor and bath ligand.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_gpr55 as g13
from runs.contributions.l02_arhgap18 import gef, signal
from runs.contributions.l05_ggtase import membrane
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LpaResponse(Component):
    source = (
        "Borrow GPR55 effective one-site binding and exchange scales. "
        "GPR55 module owns reassembly and hydrolysis. PMID 9641916 "
        "supports stimulation of p115 RhoGEF by active alpha13. Assume "
        "the existing GEF cohort behaves like p115 with one additional "
        "basal exchange rate at saturation, half gain at 1 U alpha13. "
        "Ignore GAP feedback and alpha13 sequestration during exchange."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    bg: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    gain = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * ligand * receptor,
                 per_cycle=[spend(1, ligand), spend(1, receptor), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, ligand), form(1, receptor)])
    exchange = cycle(rate=activation * bound * trimer * donor,
                     per_cycle=[move(1, trimer, alpha), form(1, bg), move(1, donor, released)],
                     publish_extent=True)
    stimulate = cycle(
        rate=gain * enzyme * resting * donor * alpha / (1 * U + alpha),
        per_cycle=[move(1, resting, active), move(1, donor, released)],
        publish_extent=True,
    )


lpa = cell.stock(cytosol, "external_lpa", U)
surface = cell.stock(cytosol, "surface_lpar6", U)
occupied = cell.stock(cytosol, "lpa_lpar6", U)
response = LpaResponse(
    ligand=lpa, receptor=surface, bound=occupied, trimer=g13.trimer, alpha=g13.active,
    bg=partner, donor=gtp, released=gdp, enzyme=gef, resting=membrane, active=signal,
)
parts: tuple[Component, ...] = (response, Access(pool=g13.trimer).named("g13_trimer_access"))
start: dict[Stock, Quantity] = {lpa: 0 * U, surface: 0 * U, occupied: 0 * U}
