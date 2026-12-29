"""Conditional surface FSHR-1 occupancy draws on the shared Gs cycle.

R03 CPX-26649 Identifiers (ECO:0000353) list one CPX-665 and three
P23945-1 chains. Test just that preassembled trimeric receptor cohort.
Exclude soluble isoforms. The 2.82 Å active full-length structure with
FSH and an allosteric ligand (doi:10.1038/s41467-023-36170-3) supports
Gs coupling despite the packet's Gi description. It does not establish
this receptor stoichiometry or any rate. PMID 20403589 supports predominantly
constitutive FSH release. Use the same extracellular accounting unit
for output in gonadotropes and input in receptor-positive cells. Keep
FSHR absent in the producer and CGA absent in the recipient. No
autocrine loop or endocrine transport time is assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l12_adrb2 as gs
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l09_cga import fsh_states
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FshDispatch(Component):
    source = (
        "P01225. Export one intact CGA:FSHB pair, borrowing 2 T Golgi "
        "transit from SurfaceDelivery. Assume completed glycosylation, "
        "no differential clearance or LH-like storage."
    )
    golgi: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    rate_constant = parameter(0.5 / T, nonnegative=True)
    secrete = flow(source=golgi, target=outside, rate=rate_constant * golgi, publish_total=True)


class SurfaceEngagement(Component):
    source = (
        "CPX-26649 GO:0004963. Assume reversible binding with 1 T waiting "
        "at unit ligand and 2 T residence. Treat receptor and ligand as "
        "stable within this pulse. Borrow the ADRB1 exchange coefficient "
        "per occupied unit and use its Gs allocation and downstream cyclase."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    engage = cycle(
        rate=binding * ligand * receptor,
        per_cycle=[spend(1, receptor), spend(1, ligand), form(1, occupied)],
    )
    detach = cycle(
        rate=dissociation * occupied,
        per_cycle=[spend(1, occupied), form(1, receptor), form(1, ligand)],
    )
    exchange = cycle(
        rate=activation * occupied * trimer * donor,
        per_cycle=[move(1, trimer, active), form(1, partners), move(1, donor, released)],
        publish_extent=True,
    )


receptor = cell.stock(cytosol, "surface_fshr1_trimers", U)
ligand = cell.stock(cytosol, "external_fsh", U)
occupied = cell.stock(cytosol, "bound_cpx26649", U)
route = SurfaceEngagement(receptor=receptor, ligand=ligand, occupied=occupied, trimer=gs.trimer,
                          active=gs.active, partners=partner, donor=gtp, released=gdp)
parts: tuple[Component, ...] = (route, FshDispatch(golgi=fsh_states[-1], outside=ligand))
# Include ligand and occupied in both CGA and FSHB totals.
# At fixed Gs and beta-gamma inputs compare cyclase extent with or without
# ligand. Three times receptor plus three times occupied counts chains.
start: dict[Stock, Quantity] = {receptor: 0 * U, ligand: 0 * U, occupied: 0 * U}
