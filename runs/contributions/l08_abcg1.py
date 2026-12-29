"""MAR01911. Compare SCARB1 cholesterol return as SMPD3 depletes
accessible membrane sphingomyelin. Count surface and both exposed
sterol cohorts plus HDL cargo. One modeled ATP charge per exposure
even if HDL fails to capture the sterol. HDL particles are reused.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_abcg4 import surface, hdl, cargo, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_smpd3 import inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AbcgOne(Component):
    source = (
        "PMID 15210959 HDL acceptors in transfected cells. PMID 23172659 "
        "reconstituted human ABCG1 ATPase stimulated by sphingomyelin. "
        "Assume inner leaflet availability proxies stimulation of "
        "coupled transport, twofold limit at saturation and 1 U midpoint. "
        "Borrow ABCG4 dilute transfer, capture and relaxation rates, "
        "with 1 T assembly at unit free monomer and buffered hydrolysis."
    )
    subunit: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    source_pool: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    relaxation = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=pairing * subunit * subunit, per_cycle=[spend(2, subunit), form(1, pump)])
    expose = cycle(
        rate=activity * pump * source_pool * atp * (1 + lipid / (1 * U + lipid)),
        per_cycle=[move(1, source_pool, exposed), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    transfer = flow(source=exposed, target=product, rate=capture * exposed * acceptor, publish_total=True)
    relax = flow(source=exposed, target=source_pool, rate=relaxation * exposed)


single = cell.stock(cytosol, "available_abcg1", U)
pump = cell.stock(cytosol, "surface_abcg1_dimer", U)
exposed = cell.stock(cytosol, "abcg1_exposed_cholesterol", U)
parts: tuple[Component, ...] = (
    AbcgOne(subunit=single, pump=pump, lipid=inside, source_pool=surface, exposed=exposed,
            acceptor=hdl, product=cargo, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=exposed).named("abcg1_exposed_access"),
    # The monomer now pairs two ways: homodimer here and the ABCG1:ABCG4
    # heterodimer in l08_abcg4_abcg1_dimer (PMID 27228027). The owner
    # publishes the one allocation both draw on.
    Access(pool=single).named("available_abcg1_access"),
    synthesis(single, 0 * U / T, source="Optional membrane-competent monomer pulse."),
    degradation(pump, 0.05 / T, source="Assume ABCG4 20 T residence for the assembled dimer."),
)
start: dict[Stock, Quantity] = {single: 0 * U, pump: 0 * U, exposed: 0 * U}
