"""Delivery from a pulse of K48-tagged subunits in cytosolic complexes.

CPX-8096 Description and Complex properties (ECO:0005547, inferred) support
extraction and threading. Count active VCP hexamer assemblies with UFD1 and
NPL4. The Q9UNN5(0) field leaves FAF1 stoichiometry unresolved. Treat its
association as a kinetic condition. Exclude ER and ribosome clients already
handled by other components. Assume retained tags and immediate motor reuse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_erad as er, l09_turnover as p
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


# PMC13356908 Fig. 1C, reconstituted human p97-UN in enzyme excess:
# K48-tagged mEos unfolding times 902 ± 76 s with FAF1, 4727 ± 688 s
# without. Borrow only the inverse-time ratio for effective extraction.
# Neither the substrate nor the experimental seconds define the cell clock.
without_faf1 = 902 / 4727


class Extraction(Component):
    source = (
        "CPX-8096 GO:0016887. Low-load approximation linear in active motor, "
        "tagged client and ATP. Assume one T characteristic time at 1 U each "
        "of ATP and active motor with FAF1. Charge one ATP budget unit per "
        "client equivalent, pooling repeated hydrolysis and omitting idle "
        "demand, water and phosphate. True cost per client is unresolved."
    )
    motor: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    relative = parameter(1, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    extract = cycle(
        rate=relative * activity * motor * attached * atp,
        per_cycle=[spend(1, attached), spend(1, atp), form(1, released), form(1, adp)],
        publish_extent=True,
    )


motor = cell.stock(cytosol, "active_vcp_ufd1_npl4", U)
attached = cell.stock(cytosol, "vcp_complex_clients", U)
released = cell.stock(cytosol, "vcp_extracted_clients", U)
occupied = cell.stock(cytosol, "proteasome_vcp_clients", U)
products = cell.stock(cytosol, "vcp_client_peptide_equivalents", U)

hexamer = cell.stock(cytosol, "unloaded_vcp_hexamer", U)
supply = synthesis(hexamer, 0.1 * U / T, source="Supply VCP hexamers before adaptor recruitment.")
loss = degradation(motor, 0.1 / T, source="Assume motor lifetime 10 T, slow relative to extraction.")
extraction = Extraction(motor=motor, attached=attached, released=released, atp=atp_c, adp=adp_c)
delivery = er.Delivery(extracted=released, available=p.free, occupied=occupied).named("vcp_delivery")
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_vcp_clients")
# The unloaded hexamer is spent by SVIP retention in l09_svip and by the
# ATXN3 contact of l06b_atxn3_vcp, R-HSA-5688834, so the reserve adaptor
# recruitment draws on now has more than one claimant and needs one shared
# ceiling, declared with the stock. No import of either module is added.
parts: tuple[Component, ...] = (supply, loss, extraction, delivery, processing,
                                p.Access(pool=hexamer).named("unloaded_vcp_hexamer_access"))
# Synthetic initial motor abundance. No added pulse in the reference cell.
start: dict[Stock, Quantity] = {
    hexamer: 0.5 * U, motor: 1 * U, attached: 0 * U, released: 0 * U, occupied: 0 * U, products: 0 * U,
}
